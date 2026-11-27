/* ----------------------------------------------------------------------- *
 * This file is part of GEL, http://www.imm.dtu.dk/GEL
 * Copyright (C) the authors and DTU Informatics
 * For license and list of authors, see ../../doc/intro.pdf
 * ----------------------------------------------------------------------- */

#include <GEL/HMesh/GGSR.h>

#include <GEL/Geometry/Delaunay3D.h>
#include <GEL/Geometry/NeighborUtil.h>
#include <GEL/Geometry/graph_util.h>
#include <GEL/HMesh/RSRExperimental.h>
#include <GEL/HMesh/cleanup.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

namespace HMesh::GGSR {
namespace {

using Vec3 = CGLA::Vec3d;
using NodeID = Geometry::AMGraph::NodeID;

constexpr double kDirEps = 1e-24;
/// A polygon this close to the plane of an edge and its normal is on neither side.
constexpr double kSideEpsilon = 1e-8;
/// One corner belongs to one cycle when this is set. Temporarily off so a
/// later walk can still cross a corner that an earlier face already used.
constexpr bool kExclusiveCorners = false;
/// Which edges may propose a traced polygon. 1 mixes the forest with newly
/// opened edges, 2 grows from the single best polygon, 3 exhausts the forest
/// before opening anything else.
constexpr int kGrowthMode = 2;

struct EdgeKey {
    NodeID lo = 0;
    NodeID hi = 0;
    bool operator==(const EdgeKey& other) const
    {
        return lo == other.lo && hi == other.hi;
    }
};

struct EdgeKeyHash {
    size_t operator()(const EdgeKey& edge) const noexcept
    {
        size_t h = edge.lo;
        h ^= edge.hi + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

double median_neighbor_spacing(const std::vector<Vec3>& points)
{
    if (points.size() < 2)
        return 1.0;
    Geometry::Tree tree;
    for (size_t i = 0; i < points.size(); ++i) {
        const Vec3& point = points[i];
        if (std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]))
            tree.insert(point, i);
    }
    tree.build();

    std::vector<double> nearest;
    nearest.reserve(points.size());
    std::vector<Geometry::Tree::IdRecord> hits;
    for (size_t i = 0; i < points.size(); ++i) {
        hits.clear();
        tree.m_closest_ids(2, points[i], std::numeric_limits<double>::infinity(), hits);
        double best = 0.0;
        for (const Geometry::Tree::IdRecord& hit : hits) {
            if (hit.v == i || !(hit.d > 1e-24) || !std::isfinite(hit.d))
                continue;
            const double distance = std::sqrt(hit.d);
            if (best == 0.0 || distance < best)
                best = distance;
        }
        if (best > 0.0)
            nearest.push_back(best);
    }
    if (nearest.empty())
        return 1.0;
    const size_t mid = nearest.size() / 2;
    std::nth_element(nearest.begin(), nearest.begin() + static_cast<std::ptrdiff_t>(mid), nearest.end());
    if (nearest.size() % 2 == 1)
        return nearest[mid];
    const double upper = nearest[mid];
    const double lower = *std::max_element(nearest.begin(), nearest.begin() + static_cast<std::ptrdiff_t>(mid));
    return 0.5 * (lower + upper);
}

bool walks(const std::vector<NodeID>& cycle, NodeID from, NodeID to)
{
    const size_t n = cycle.size();
    for (size_t i = 0; i < n; ++i)
        if (cycle[i] == from && cycle[(i + 1) % n] == to)
            return true;
    return false;
}

EdgeKey edge_key(NodeID a, NodeID b)
{
    if (a > b)
        std::swap(a, b);
    return {a, b};
}

/// The two neighbors that form a corner. Stored with `a < b`.
struct Corner {
    NodeID a = 0;
    NodeID b = 0;
};

/// Angle between `edge` and the plane whose unit normal is `normal`.
double angle_with_plane(const Vec3& normal, const Vec3& edge)
{
    const double len2 = CGLA::sqr_length(edge);
    double sine = std::abs(CGLA::dot(normal, edge)) / std::sqrt(len2);
    if (sine > 1.0)
        sine = 1.0;
    return std::asin(sine);
}

/// True when another incident edge lies in the wedge of `a` and `b` and is
/// closer to their plane than the angle between `a` and `b`.
bool corner_rejected(const std::vector<Vec3>& dirs, size_t ia, size_t ib)
{
    const Vec3& arm_a = dirs[ia];
    const Vec3& arm_b = dirs[ib];
    const Vec3 raw_normal = CGLA::cross(arm_a, arm_b);
    const double normal_len2 = CGLA::sqr_length(raw_normal);
    if (!(normal_len2 > kDirEps) || !std::isfinite(normal_len2))
        return false;
    const Vec3 normal = raw_normal / std::sqrt(normal_len2);
    double cosine = CGLA::dot(arm_a, arm_b) /
                    std::sqrt(CGLA::sqr_length(arm_a) * CGLA::sqr_length(arm_b));
    if (cosine > 1.0)
        cosine = 1.0;
    if (cosine < -1.0)
        cosine = -1.0;
    const double opening = std::acos(cosine);
    for (size_t k = 0; k < dirs.size(); ++k) {
        if (k == ia || k == ib)
            continue;
        const Vec3& edge = dirs[k];
        const Vec3 projected = edge - normal * CGLA::dot(edge, normal);
        const double projected_len2 = CGLA::sqr_length(projected);
        if (!(projected_len2 > kDirEps) || !std::isfinite(projected_len2))
            continue;
        const double from_a = std::atan2(CGLA::dot(normal, CGLA::cross(arm_a, projected)),
                                          CGLA::dot(arm_a, projected));
        if (!(from_a > 0.0 && from_a < opening))
            continue;
        if (angle_with_plane(normal, edge) < opening)
            return true;
    }
    return false;
}

/// Every unordered pair of incident edges with a defined direction, except
/// a pair rejected because another edge falls inside it. A pair is stored
/// with `a < b`.
std::vector<std::vector<Corner>> corners_at(const Geometry::AMGraph3D& graph)
{
    const size_t n = graph.no_nodes();
    std::vector<std::vector<Corner>> corners(n);
    std::vector<NodeID> ids;
    std::vector<Vec3> dirs;
    for (NodeID vertex = 0; vertex < n; ++vertex) {
        ids.clear();
        dirs.clear();
        for (const NodeID neighbor : graph.neighbors_lazy(vertex)) {
            const Vec3 dir = graph.pos[neighbor] - graph.pos[vertex];
            const double len2 = CGLA::sqr_length(dir);
            if (!(len2 > kDirEps) || !std::isfinite(len2))
                continue;
            ids.push_back(neighbor);
            dirs.push_back(dir);
        }
        if (ids.size() < 2)
            continue;
        auto& local = corners[vertex];
        local.reserve(ids.size() * (ids.size() - 1) / 2);
        for (size_t i = 0; i < ids.size(); ++i) {
            for (size_t j = i + 1; j < ids.size(); ++j) {
                if (corner_rejected(dirs, i, j))
                    continue;
                local.push_back(Corner{ids[i], ids[j]});
            }
        }
    }
    return corners;
}

bool on_path(const std::vector<NodeID>& path, NodeID id)
{
    for (const NodeID have : path)
        if (have == id)
            return true;
    return false;
}

bool corner_taken(const std::vector<std::vector<Corner>>& used, NodeID vertex, NodeID a, NodeID b)
{
    if (!kExclusiveCorners)
        return false;
    if (a > b)
        std::swap(a, b);
    for (const Corner& corner : used[vertex])
        if (corner.a == a && corner.b == b)
            return true;
    return false;
}

void claim_corner(std::vector<std::vector<Corner>>& used, NodeID vertex, NodeID a, NodeID b)
{
    if (!kExclusiveCorners)
        return;
    if (corner_taken(used, vertex, a, b))
        return;
    if (a > b)
        std::swap(a, b);
    used[vertex].push_back(Corner{a, b});
}

void claim_cycle(std::vector<std::vector<Corner>>& used, const std::vector<NodeID>& cycle)
{
    const size_t n = cycle.size();
    for (size_t i = 0; i < n; ++i)
        claim_corner(used, cycle[i], cycle[(i + n - 1) % n], cycle[(i + 1) % n]);
}

/// One face from the corner at `start` whose edges run to `depart` and
/// `other`. Both edges are searched, each for at most `max_steps` steps,
/// counting the edge that leaves `start`. The walks alternate and are
/// depth first. `depart` is the lower id, and it moves first. An outgoing
/// edge is tried in order of its length times its angle with the plane of
/// this corner. The smallest product is first, and an equal product keeps
/// the smaller neighbor id. The angle is 0 in the plane and a right angle
/// along the normal. The search stops at the first vertex the two walks
/// share. The face is the two paths traced from that vertex back to `start`.
std::vector<NodeID> trace_corner(const Geometry::AMGraph3D& graph,
                                 const std::vector<std::vector<Corner>>& used,
                                 NodeID start,
                                 NodeID depart,
                                 NodeID other,
                                 int max_steps)
{
    const Vec3 depart_dir = graph.pos[depart] - graph.pos[start];
    const Vec3 other_dir = graph.pos[other] - graph.pos[start];
    const double depart_len2 = CGLA::sqr_length(depart_dir);
    const double other_len2 = CGLA::sqr_length(other_dir);
    if (!(depart_len2 > kDirEps) || !std::isfinite(depart_len2) ||
        !(other_len2 > kDirEps) || !std::isfinite(other_len2))
        return {};
    Vec3 normal = CGLA::cross(depart_dir, other_dir);
    const double normal_len2 = CGLA::sqr_length(normal);
    if (!(normal_len2 > kDirEps) || !std::isfinite(normal_len2))
        return {};
    normal /= std::sqrt(normal_len2);

    std::vector<NodeID> path[2];
    path[0].reserve(static_cast<size_t>(max_steps) + 1);
    path[1].reserve(static_cast<size_t>(max_steps) + 1);
    path[0].push_back(start);
    path[0].push_back(depart);
    path[1].push_back(start);
    path[1].push_back(other);

    int meet_side = -1;
    size_t meet_at = 0;
    NodeID meet_id = 0;

    struct Choice {
        double cost = 0.0;
        NodeID next = 0;
    };
    const auto steps_of = [&](int side) {
        return static_cast<int>(path[side].size()) - 1;
    };
    const auto grow = [&](auto&& self, int side) -> bool {
        if (steps_of(side) >= max_steps)
            return false;
        const NodeID cur = path[side].back();
        const NodeID prev = path[side][path[side].size() - 2];
        const int other_side = 1 - side;

        std::vector<Choice> choices;
        for (const NodeID next : graph.neighbors_lazy(cur)) {
            const Vec3 edge = graph.pos[next] - graph.pos[cur];
            const double len2 = CGLA::sqr_length(edge);
            if (!(len2 > kDirEps) || !std::isfinite(len2))
                continue;
            if (on_path(path[side], next))
                continue;
            if (corner_taken(used, cur, prev, next))
                continue;
            const double len = std::sqrt(len2);
            const double cost = len * angle_with_plane(normal, edge);
            if (!std::isfinite(cost))
                continue;
            choices.push_back(Choice{cost, next});
        }
        std::sort(choices.begin(), choices.end(), [](const Choice& a, const Choice& b) {
            if (a.cost < b.cost)
                return true;
            if (b.cost < a.cost)
                return false;
            return a.next < b.next;
        });

        for (const Choice& choice : choices) {
            const auto on_other = std::find(path[other_side].begin(), path[other_side].end(), choice.next);
            if (on_other != path[other_side].end()) {
                const size_t at = static_cast<size_t>(on_other - path[other_side].begin());
                if (at == 0)
                    continue;
                meet_side = side;
                meet_at = at;
                meet_id = choice.next;
                return true;
            }
            path[side].push_back(choice.next);
            const int turn = steps_of(other_side) < max_steps ? other_side : side;
            if (self(self, turn))
                return true;
            path[side].pop_back();
        }
        return false;
    };

    if (!grow(grow, 0))
        return {};

    std::vector<NodeID> cycle = path[meet_side];
    cycle.push_back(meet_id);
    const std::vector<NodeID>& kept = path[1 - meet_side];
    for (size_t index = meet_at; index > 1; --index)
        cycle.push_back(kept[index - 1]);
    return cycle;
}

void canonicalize(std::vector<NodeID>& cycle)
{
    const auto least = std::min_element(cycle.begin(), cycle.end());
    std::rotate(cycle.begin(), least, cycle.end());
    if (cycle.size() >= 2 && cycle[1] > cycle.back())
        std::reverse(cycle.begin() + 1, cycle.end());
}

std::vector<std::vector<NodeID>> trace_faces(const Geometry::AMGraph3D& graph, int max_edges)
{
    std::vector<std::vector<NodeID>> faces;
    if (max_edges < 2 || graph.no_nodes() == 0) {
        std::cout << "GGSR corners: 0" << std::endl;
        return faces;
    }
    int limit = max_edges;
    if (graph.no_nodes() < static_cast<size_t>(std::numeric_limits<int>::max()))
        limit = std::min(limit, static_cast<int>(graph.no_nodes()));
    const std::vector<std::vector<Corner>> corners = corners_at(graph);
    size_t corner_count = 0;
    for (const std::vector<Corner>& local : corners)
        corner_count += local.size();
    std::cout << "GGSR corners: " << corner_count << std::endl;
    const size_t n = graph.no_nodes();
    std::vector<std::vector<Corner>> used(n);
    for (NodeID vertex = 0; vertex < n; ++vertex) {
        for (const Corner& corner : corners[vertex]) {
            if (corner_taken(used, vertex, corner.a, corner.b))
                continue;
            std::vector<NodeID> cycle = trace_corner(graph, used, vertex, corner.a, corner.b, limit);
            if (cycle.size() < 3)
                continue;
            claim_cycle(used, cycle);
            canonicalize(cycle);
            faces.push_back(std::move(cycle));
        }
    }
    std::sort(faces.begin(), faces.end());
    faces.erase(std::unique(faces.begin(), faces.end()), faces.end());
    return faces;
}

void orient_shared_edges(std::vector<std::vector<NodeID>>& faces)
{
    std::unordered_map<EdgeKey, std::vector<size_t>, EdgeKeyHash> incident;
    for (size_t face = 0; face < faces.size(); ++face) {
        const std::vector<NodeID>& cycle = faces[face];
        const size_t n = cycle.size();
        for (size_t i = 0; i < n; ++i)
            incident[edge_key(cycle[i], cycle[(i + 1) % n])].push_back(face);
    }

    std::vector<char> seen(faces.size(), 0);
    std::queue<size_t> pending;
    for (size_t start = 0; start < faces.size(); ++start) {
        if (seen[start])
            continue;
        seen[start] = 1;
        pending.push(start);
        while (!pending.empty()) {
            const size_t face = pending.front();
            pending.pop();
            const std::vector<NodeID>& cycle = faces[face];
            const size_t n = cycle.size();
            for (size_t i = 0; i < n; ++i) {
                const NodeID from = cycle[i];
                const NodeID to = cycle[(i + 1) % n];
                const auto found = incident.find(edge_key(from, to));
                if (found == incident.end())
                    continue;
                for (const size_t other : found->second) {
                    if (seen[other])
                        continue;
                    if (walks(faces[other], from, to))
                        std::reverse(faces[other].begin(), faces[other].end());
                    seen[other] = 1;
                    pending.push(other);
                }
            }
        }
    }
}

Vec3 newell_vector(const std::vector<Vec3>& points, const std::vector<NodeID>& cycle, double& perimeter)
{
    Vec3 sum(0);
    perimeter = 0.0;
    const size_t n = cycle.size();
    for (size_t i = 0; i < n; ++i) {
        const Vec3& p = points[cycle[i]];
        const Vec3& q = points[cycle[(i + 1) % n]];
        sum[0] += (p[1] - q[1]) * (p[2] + q[2]);
        sum[1] += (p[2] - q[2]) * (p[0] + q[0]);
        sum[2] += (p[0] - q[0]) * (p[1] + q[1]);
        const double length = CGLA::length(q - p);
        if (std::isfinite(length))
            perimeter += length;
    }
    return sum;
}

bool finite_vector(const Vec3& value)
{
    return std::isfinite(value[0]) && std::isfinite(value[1]) && std::isfinite(value[2]);
}

/// The other cycle neighbor of `vertex`. `along` is the neighbor that is the
/// edge under test.
NodeID other_spoke(const std::vector<NodeID>& cycle, NodeID vertex, NodeID along)
{
    const size_t n = cycle.size();
    for (size_t i = 0; i < n; ++i) {
        if (cycle[i] != vertex)
            continue;
        const NodeID previous = cycle[(i + n - 1) % n];
        const NodeID next = cycle[(i + 1) % n];
        return previous == along ? next : previous;
    }
    return vertex;
}

// Keep a subset of the traced polygons. The queue and the three growth modes
// follow LRsR, with a polygon in place of a triangle. `kGrowthMode` selects
// which edges may propose. Returns the polygons that were accepted, each in
// the winding stored for it.
std::vector<std::vector<NodeID>> select_faces(const std::vector<Vec3>& points,
                                               const std::vector<Vec3>& normals,
                                               const Geometry::AMGraph3D& graph,
                                               const Geometry::AMGraph3D& forest,
                                               const std::vector<std::vector<NodeID>>& candidates)
{
    struct Measured {
        Vec3 newell = Vec3(0);
        double perimeter = 0.0;
    };
    struct Proposal {
        double score = 0.0;
        size_t polygon = 0;
        NodeID a = 0;
        NodeID b = 0;
        int side = 0;
        double base = 0.0;
        unsigned stamp = 0;
        // +1 traverses a→b. -1 traverses b→a.
        int wind = 1;
    };
    struct LaterProposal {
        bool operator()(const Proposal& left, const Proposal& right) const
        {
            if (left.score != right.score)
                return left.score > right.score;
            if (left.polygon != right.polygon)
                return left.polygon > right.polygon;
            if (left.a != right.a)
                return left.a > right.a;
            if (left.b != right.b)
                return left.b > right.b;
            return left.side > right.side;
        }
    };
    struct SideState {
        std::vector<std::pair<double, size_t>> ranked;
        size_t cursor = 0;
        unsigned stamp = 0;
        bool closed = false;
        bool queued = false;
    };
    struct EdgeState {
        NodeID a = 0;
        NodeID b = 0;
        std::array<SideState, 2> side;
    };

    std::vector<Measured> measured(candidates.size());
    std::unordered_map<EdgeKey, std::vector<size_t>, EdgeKeyHash> users;
    for (size_t index = 0; index < candidates.size(); ++index) {
        const std::vector<NodeID>& cycle = candidates[index];
        if (cycle.size() < 3)
            continue;
        measured[index].newell = newell_vector(points, cycle, measured[index].perimeter);
        const size_t n = cycle.size();
        for (size_t i = 0; i < n; ++i)
            users[edge_key(cycle[i], cycle[(i + 1) % n])].push_back(index);
    }

    struct Front {
        const std::vector<Vec3>& points;
        const std::vector<Vec3>& normals;
        const std::vector<std::vector<NodeID>>& candidates;
        const std::vector<Measured>& measured;
        const std::unordered_map<EdgeKey, std::vector<size_t>, EdgeKeyHash>& users;

        std::vector<char> emitted;
        std::vector<std::vector<NodeID>> faces;
        std::unordered_map<EdgeKey, std::vector<size_t>, EdgeKeyHash> faces_on;
        std::unordered_map<EdgeKey, unsigned char, EdgeKeyHash> side_taken;
        std::vector<std::vector<std::pair<NodeID, NodeID>>> vertex_fans;
        std::unordered_map<EdgeKey, EdgeState, EdgeKeyHash> edges;
        std::priority_queue<Proposal, std::vector<Proposal>, LaterProposal> pending;
        bool inherit_winding = false;

        Front(const std::vector<Vec3>& points_in,
              const std::vector<Vec3>& normals_in,
              const std::vector<std::vector<NodeID>>& candidates_in,
              const std::vector<Measured>& measured_in,
              const std::unordered_map<EdgeKey, std::vector<size_t>, EdgeKeyHash>& users_in)
            : points(points_in)
            , normals(normals_in)
            , candidates(candidates_in)
            , measured(measured_in)
            , users(users_in)
            , emitted(candidates_in.size(), 0)
            , vertex_fans(points_in.size())
        {
        }

        static int side_slot(int side)
        {
            return side > 0 ? 0 : 1;
        }

        bool edge_frame(NodeID a, NodeID b, Vec3& edge_normal, double& normal_length) const
        {
            Vec3 normal_a = normals[a];
            Vec3 normal_b = normals[b];
            if (!finite_vector(normal_a) || !finite_vector(normal_b))
                return false;
            if (CGLA::dot(normal_a, normal_b) < 0.0)
                normal_b = -normal_b;
            edge_normal = normal_a + normal_b;
            normal_length = CGLA::length(edge_normal);
            return normal_length > 1e-12 && std::isfinite(normal_length);
        }

        // +1 when the face at the lower endpoint lies on the edge-normal side.
        int face_side(const std::vector<NodeID>& cycle, NodeID a, NodeID b) const
        {
            if (a > b)
                std::swap(a, b);
            const NodeID corner = other_spoke(cycle, a, b);
            if (corner == a || corner == b)
                return 0;
            Vec3 edge_normal;
            double normal_length = 0.0;
            if (!edge_frame(a, b, edge_normal, normal_length))
                return 0;
            const Vec3 cross = CGLA::cross(points[b] - points[a], points[corner] - points[a]);
            const double cross_length = CGLA::length(cross);
            if (!(cross_length > 0.0) || !std::isfinite(cross_length))
                return 0;
            const double cosine = CGLA::dot(cross, edge_normal) / (cross_length * normal_length);
            if (!std::isfinite(cosine))
                return 0;
            if (cosine > kSideEpsilon)
                return 1;
            if (cosine < -kSideEpsilon)
                return -1;
            return 0;
        }

        void mark_side(NodeID u, NodeID v, int side)
        {
            if (side == 0)
                return;
            side_taken[edge_key(u, v)] |= side > 0 ? 1 : 2;
        }

        bool side_occupied(NodeID u, NodeID v, int side) const
        {
            if (side == 0)
                return false;
            const auto found = side_taken.find(edge_key(u, v));
            if (found == side_taken.end())
                return false;
            const unsigned char bit = side > 0 ? 1 : 2;
            return (found->second & bit) != 0;
        }

        int incident_faces(NodeID u, NodeID v) const
        {
            const auto found = faces_on.find(edge_key(u, v));
            if (found == faces_on.end())
                return 0;
            return static_cast<int>(found->second.size());
        }

        bool lies_between(NodeID vertex, NodeID end_a, NodeID end_b, NodeID spoke) const
        {
            const Vec3& normal = normals[vertex];
            if (!finite_vector(normal))
                return false;
            const double normal_length2 = CGLA::dot(normal, normal);
            if (!(normal_length2 > 1e-24) || !std::isfinite(normal_length2))
                return false;
            const Vec3 origin = points[vertex];
            auto tangent = [&](NodeID end) {
                const Vec3 edge = points[end] - origin;
                return edge - normal * (CGLA::dot(edge, normal) / normal_length2);
            };
            const Vec3 edge_a = tangent(end_a);
            const Vec3 edge_b = tangent(end_b);
            const Vec3 edge_s = tangent(spoke);
            const double denom = CGLA::dot(CGLA::cross(edge_a, edge_b), normal);
            const double span = CGLA::length(edge_a) * CGLA::length(edge_b) * std::sqrt(normal_length2);
            if (!(span > 0.0) || !std::isfinite(span) || !std::isfinite(denom)
                || !(std::abs(denom) > kSideEpsilon * span))
                return false;
            const double alpha = CGLA::dot(CGLA::cross(edge_s, edge_b), normal) / denom;
            const double beta = CGLA::dot(CGLA::cross(edge_a, edge_s), normal) / denom;
            if (!std::isfinite(alpha) || !std::isfinite(beta))
                return false;
            return alpha > kSideEpsilon && beta > kSideEpsilon;
        }

        bool vertex_blocked(NodeID vertex, NodeID spoke_u, NodeID spoke_v) const
        {
            for (const auto& fan : vertex_fans[vertex]) {
                const NodeID end_a = fan.first;
                const NodeID end_b = fan.second;
                if (spoke_u != end_a && spoke_u != end_b && lies_between(vertex, end_a, end_b, spoke_u))
                    return true;
                if (spoke_v != end_a && spoke_v != end_b && lies_between(vertex, end_a, end_b, spoke_v))
                    return true;
                if (end_a != spoke_u && end_a != spoke_v && lies_between(vertex, spoke_u, spoke_v, end_a))
                    return true;
                if (end_b != spoke_u && end_b != spoke_v && lies_between(vertex, spoke_u, spoke_v, end_b))
                    return true;
            }
            return false;
        }

        std::vector<NodeID> oriented_cycle(size_t polygon, NodeID a, NodeID b, int wind) const
        {
            std::vector<NodeID> cycle = candidates[polygon];
            const bool forward = walks(cycle, a, b);
            if ((wind > 0 && !forward) || (wind < 0 && forward))
                std::reverse(cycle.begin(), cycle.end());
            return cycle;
        }

        bool admissible(size_t polygon) const
        {
            const std::vector<NodeID>& cycle = candidates[polygon];
            const size_t n = cycle.size();
            for (size_t i = 0; i < n; ++i) {
                const NodeID u = cycle[i];
                const NodeID v = cycle[(i + 1) % n];
                if (incident_faces(u, v) >= 2)
                    return false;
                if (side_occupied(u, v, face_side(cycle, u, v)))
                    return false;
            }
            for (size_t i = 0; i < n; ++i) {
                const NodeID vertex = cycle[i];
                const NodeID previous = cycle[(i + n - 1) % n];
                const NodeID next = cycle[(i + 1) % n];
                if (vertex_blocked(vertex, previous, next))
                    return false;
            }
            return true;
        }

        bool emit(size_t polygon, NodeID a, NodeID b, int wind)
        {
            if (polygon >= emitted.size() || emitted[polygon])
                return false;
            std::vector<NodeID> cycle = oriented_cycle(polygon, a, b, wind);
            if (cycle.size() < 3)
                return false;
            emitted[polygon] = 1;
            const size_t index = faces.size();
            const size_t n = cycle.size();
            for (size_t i = 0; i < n; ++i) {
                const NodeID u = cycle[i];
                const NodeID v = cycle[(i + 1) % n];
                faces_on[edge_key(u, v)].push_back(index);
                mark_side(u, v, face_side(cycle, u, v));
            }
            for (size_t i = 0; i < n; ++i) {
                const NodeID vertex = cycle[i];
                vertex_fans[vertex].emplace_back(cycle[(i + n - 1) % n], cycle[(i + 1) % n]);
            }
            faces.push_back(std::move(cycle));
            return true;
        }

        double base_score(size_t polygon, const Vec3& edge_normal) const
        {
            const Measured& face = measured[polygon];
            const double normal_length = CGLA::length(edge_normal);
            const double area_vector = CGLA::length(face.newell);
            if (!(normal_length > 0.0) || !(area_vector > 0.0) || !(face.perimeter > 0.0)
                || !std::isfinite(normal_length) || !std::isfinite(area_vector)
                || !std::isfinite(face.perimeter))
                return std::numeric_limits<double>::infinity();
            const double projected = 0.5 * std::abs(CGLA::dot(face.newell, edge_normal)) / normal_length;
            if (!(projected > 0.0) || !std::isfinite(projected))
                return std::numeric_limits<double>::infinity();
            const double area = 0.5 * area_vector;
            return face.perimeter * area / projected;
        }

        void rank_side(EdgeState& edge, int side_sign, const Vec3& edge_normal)
        {
            SideState& side = edge.side[side_slot(side_sign)];
            const auto found = users.find(edge_key(edge.a, edge.b));
            if (found == users.end())
                return;
            for (const size_t polygon : found->second) {
                const int sitting = face_side(candidates[polygon], edge.a, edge.b);
                const bool on_side = side_sign > 0 ? sitting > 0 : sitting < 0;
                if (!on_side)
                    continue;
                const double score = base_score(polygon, edge_normal);
                if (!std::isfinite(score))
                    continue;
                side.ranked.emplace_back(score, polygon);
            }
            std::sort(side.ranked.begin(), side.ranked.end());
        }

        // Newell normal of `cycle` oriented to oppose `existing` across `u`--`v`.
        Vec3 opposed_newell(const std::vector<NodeID>& existing, size_t polygon, NodeID u, NodeID v) const
        {
            const bool exist_forward = walks(existing, u, v);
            const bool candidate_forward = walks(candidates[polygon], u, v);
            const Vec3 stored = measured[polygon].newell;
            return exist_forward == candidate_forward ? -stored : stored;
        }

        // Normals after the two cycles are given opposite directions on `u`--`v`.
        // The proposal winding is not used. Coplanar agreeing normals give 1.
        // Coplanar opposing normals give 3. A degenerate normal gives 1.
        double dihedral_factor(const std::vector<NodeID>& existing, size_t polygon, NodeID u, NodeID v) const
        {
            if (!walks(existing, u, v) && !walks(existing, v, u))
                return 1.0;
            double unused = 0.0;
            const Vec3 face_normal = newell_vector(points, existing, unused);
            const Vec3 candidate_normal = opposed_newell(existing, polygon, u, v);
            const double face_length = CGLA::length(face_normal);
            const double candidate_length = CGLA::length(candidate_normal);
            if (!(face_length > 0.0) || !(candidate_length > 0.0)
                || !std::isfinite(face_length) || !std::isfinite(candidate_length))
                return 1.0;
            double cosine = CGLA::dot(face_normal, candidate_normal) / (face_length * candidate_length);
            if (!std::isfinite(cosine))
                return 1.0;
            cosine = std::clamp(cosine, -1.0, 1.0);
            return 2.0 - cosine;
        }

        // One factor for each polygon already stored across an edge of this one.
        double queue_score(double base, size_t polygon) const
        {
            double factor = 1.0;
            const std::vector<NodeID>& cycle = candidates[polygon];
            const size_t n = cycle.size();
            for (size_t i = 0; i < n; ++i) {
                const NodeID u = cycle[i];
                const NodeID v = cycle[(i + 1) % n];
                const auto found = faces_on.find(edge_key(u, v));
                if (found == faces_on.end())
                    continue;
                for (const size_t index : found->second)
                    factor *= dihedral_factor(faces[index], polygon, u, v);
            }
            const double score = base * factor;
            if (!std::isfinite(score))
                return std::numeric_limits<double>::infinity();
            return score;
        }

        static bool score_rose(double current, double queued)
        {
            return std::isfinite(current) && current > queued
                && current - queued > 1e-9 * std::max(1.0, std::abs(queued));
        }

        // +1 if the new polygon should traverse a→b, opposite the polygon
        // already across that edge. Zero when no polygon is there yet.
        int winding_from_parent(NodeID a, NodeID b) const
        {
            const auto found = faces_on.find(edge_key(a, b));
            if (found == faces_on.end())
                return 0;
            for (const size_t index : found->second) {
                if (walks(faces[index], a, b))
                    return -1;
                if (walks(faces[index], b, a))
                    return 1;
            }
            return 0;
        }

        // True when the stored winding traverses a shared edge the same way
        // as a polygon already in the mesh.
        bool orientation_conflict(const Proposal& proposal) const
        {
            const std::vector<NodeID> cycle = oriented_cycle(
                proposal.polygon, proposal.a, proposal.b, proposal.wind);
            const size_t n = cycle.size();
            for (size_t i = 0; i < n; ++i) {
                const NodeID u = cycle[i];
                const NodeID v = cycle[(i + 1) % n];
                const auto found = faces_on.find(edge_key(u, v));
                if (found == faces_on.end())
                    continue;
                for (const size_t index : found->second) {
                    if (walks(faces[index], u, v))
                        return true;
                }
            }
            return false;
        }

        // Push the best polygon of this side that the mesh still allows.
        // One entry stays live until it is popped.
        void enqueue_next(EdgeKey id, int side_sign)
        {
            const auto found = edges.find(id);
            if (found == edges.end())
                return;
            EdgeState& edge = found->second;
            SideState& side = edge.side[side_slot(side_sign)];
            if (side.closed || side.queued)
                return;
            if (side_occupied(edge.a, edge.b, side_sign)) {
                side.closed = true;
                return;
            }
            while (side.cursor < side.ranked.size()) {
                const size_t polygon = side.ranked[side.cursor].second;
                if (polygon < emitted.size() && emitted[polygon]) {
                    mark_side(edge.a, edge.b, side_sign);
                    side.closed = true;
                    return;
                }
                if (admissible(polygon)) {
                    const double base = side.ranked[side.cursor].first;
                    const double score = queue_score(base, polygon);
                    if (!std::isfinite(score)) {
                        ++side.cursor;
                        continue;
                    }
                    ++side.stamp;
                    int wind = side_sign > 0 ? 1 : -1;
                    if (inherit_winding) {
                        const int inherited = winding_from_parent(edge.a, edge.b);
                        if (inherited != 0)
                            wind = inherited;
                    }
                    pending.push(Proposal{
                        score, polygon, edge.a, edge.b, side_sign, base, side.stamp, wind});
                    side.queued = true;
                    return;
                }
                ++side.cursor;
            }
            side.closed = true;
        }

        // Both sides of one forest edge. The edge is in the front, so a later
        // polygon does not seed it again.
        void open_tree_edge(NodeID u, NodeID v)
        {
            if (u == v)
                return;
            if (u > v)
                std::swap(u, v);
            const EdgeKey id = edge_key(u, v);
            if (edges.find(id) != edges.end())
                return;
            EdgeState created;
            created.a = u;
            created.b = v;
            Vec3 edge_normal;
            double normal_length = 0.0;
            if (!edge_frame(u, v, edge_normal, normal_length)) {
                created.side[0].closed = true;
                created.side[1].closed = true;
                edges.emplace(id, std::move(created));
                return;
            }
            rank_side(created, 1, edge_normal);
            rank_side(created, -1, edge_normal);
            edges.emplace(id, std::move(created));
            enqueue_next(id, 1);
            enqueue_next(id, -1);
        }

        void seed_tree(const Geometry::AMGraph3D& tree)
        {
            for (NodeID node : tree.node_ids()) {
                const NodeID a = node;
                for (const auto& entry : tree.edges(node)) {
                    const NodeID b = entry.first;
                    if (a < b)
                        open_tree_edge(a, b);
                }
            }
        }

        // Queue the side this polygon does not occupy. An edge already in
        // the front is left alone: its open side was queued when it entered.
        void open_polygon_edge(NodeID u, NodeID v)
        {
            if (u == v)
                return;
            if (u > v)
                std::swap(u, v);
            const EdgeKey id = edge_key(u, v);
            if (edges.find(id) != edges.end())
                return;
            EdgeState created;
            created.a = u;
            created.b = v;
            Vec3 edge_normal;
            double normal_length = 0.0;
            const bool framed = edge_frame(u, v, edge_normal, normal_length);
            int occupied = 0;
            if (framed) {
                const auto found = faces_on.find(id);
                if (found != faces_on.end()) {
                    for (const size_t index : found->second) {
                        occupied = face_side(faces[index], u, v);
                        if (occupied != 0)
                            break;
                    }
                }
            }
            if (!framed || occupied == 0) {
                created.side[0].closed = true;
                created.side[1].closed = true;
                edges.emplace(id, std::move(created));
                return;
            }
            created.side[side_slot(occupied)].closed = true;
            rank_side(created, -occupied, edge_normal);
            edges.emplace(id, std::move(created));
            enqueue_next(id, -occupied);
        }

        void open_edges_of(const std::vector<NodeID>& cycle)
        {
            const size_t n = cycle.size();
            for (size_t i = 0; i < n; ++i)
                open_polygon_edge(cycle[i], cycle[(i + 1) % n]);
        }

        // The traced polygon with the lowest projected-perimeter score, on
        // any Gabriel edge. The score is the one its proposing edge would
        // have used. Ties follow the queue: smaller polygon, then the edge,
        // then the side. The seed keeps the edge-normal winding.
        bool seed_best(const Geometry::AMGraph3D& graph)
        {
            Proposal best;
            bool have = false;
            const LaterProposal worse;
            for (NodeID node : graph.node_ids()) {
                const NodeID a = node;
                for (const auto& entry : graph.edges(node)) {
                    const NodeID b = entry.first;
                    if (a >= b)
                        continue;
                    Vec3 edge_normal;
                    double normal_length = 0.0;
                    if (!edge_frame(a, b, edge_normal, normal_length))
                        continue;
                    EdgeState ranked;
                    ranked.a = a;
                    ranked.b = b;
                    rank_side(ranked, 1, edge_normal);
                    rank_side(ranked, -1, edge_normal);
                    for (const int side_sign : {1, -1}) {
                        const SideState& side = ranked.side[side_slot(side_sign)];
                        if (side.ranked.empty())
                            continue;
                        const Proposal candidate{
                            side.ranked.front().first, side.ranked.front().second, a, b, side_sign};
                        if (!have || worse(best, candidate)) {
                            best = candidate;
                            have = true;
                        }
                    }
                }
            }
            if (!have)
                return false;
            const int wind = best.side > 0 ? 1 : -1;
            if (!emit(best.polygon, best.a, best.b, wind))
                return false;
            open_edges_of(faces.back());
            return true;
        }

        // `open_free` queues the free side of each new edge of an accepted
        // polygon. The first pass of mode 3 leaves it false so only forest
        // edges propose.
        void drain(bool open_free)
        {
            while (!pending.empty()) {
                const Proposal proposal = pending.top();
                pending.pop();
                const EdgeKey id = edge_key(proposal.a, proposal.b);
                const auto found = edges.find(id);
                if (found == edges.end())
                    continue;
                SideState& side = found->second.side[side_slot(proposal.side)];
                if (proposal.stamp != side.stamp)
                    continue;
                side.queued = false;
                const bool have_polygon = proposal.polygon < emitted.size() && emitted[proposal.polygon];
                if (side.closed || side_occupied(proposal.a, proposal.b, proposal.side) || have_polygon) {
                    if (have_polygon || side_occupied(proposal.a, proposal.b, proposal.side))
                        mark_side(proposal.a, proposal.b, proposal.side);
                    side.closed = true;
                    continue;
                }
                if (inherit_winding && orientation_conflict(proposal)) {
                    ++side.cursor;
                    enqueue_next(id, proposal.side);
                    continue;
                }
                const double current = queue_score(proposal.base, proposal.polygon);
                if (score_rose(current, proposal.score)) {
                    ++side.stamp;
                    pending.push(Proposal{
                        current, proposal.polygon, proposal.a, proposal.b, proposal.side,
                        proposal.base, side.stamp, proposal.wind});
                    side.queued = true;
                    continue;
                }
                if (!admissible(proposal.polygon)) {
                    ++side.cursor;
                    enqueue_next(id, proposal.side);
                    continue;
                }
                const bool added = emit(proposal.polygon, proposal.a, proposal.b, proposal.wind);
                mark_side(proposal.a, proposal.b, proposal.side);
                side.closed = true;
                if (!added || !open_free)
                    continue;
                open_edges_of(faces.back());
            }
        }

        void open_edges_of_accepted()
        {
            const size_t count = faces.size();
            for (size_t index = 0; index < count; ++index)
                open_edges_of(faces[index]);
        }

        // Mode 2 grows from one seed and does not offer forest edges on
        // their own. Mode 1 mixes those edges with edges the accepted
        // polygons open. Mode 3 drains the forest with edge-normal winding,
        // then opens free sides and keeps the parent's winding.
        void grow(const Geometry::AMGraph3D& graph, const Geometry::AMGraph3D& forest)
        {
            if (kGrowthMode == 2) {
                inherit_winding = true;
                seed_best(graph);
                drain(true);
                return;
            }
            inherit_winding = false;
            seed_tree(forest);
            if (kGrowthMode == 1) {
                drain(true);
                return;
            }
            drain(false);
            inherit_winding = true;
            open_edges_of_accepted();
            drain(true);
        }
    };

    Front front(points, normals, candidates, measured, users);
    front.grow(graph, forest);
    return std::move(front.faces);
}

} // namespace

int reconstruct(const std::vector<Vec3>& points, const GGSROpts& opts, Manifold& result)
{
    result.clear();
    std::cout << "GGSR mode: " << kGrowthMode << std::endl;
    if (points.empty() || points.size() > static_cast<size_t>(std::numeric_limits<int>::max())) {
        std::cout << "GGSR corners: 0" << std::endl;
        std::cout << "GGSR candidates: 0" << std::endl;
        std::cout << "GGSR mst edges: 0" << std::endl;
        std::cout << "GGSR faces: 0" << std::endl;
        return 0;
    }

    const double spacing = median_neighbor_spacing(points);
    const double radius = (opts.radius_factor > 0.0) ? opts.radius_factor * spacing : 0.0;
    const Geometry::AMGraph3D graph = Geometry::gabriel_edges(points, radius);

    RSR::RSROpts normal_opts;
    normal_opts.dist = RSR::Distance::Euclidean;
    std::vector<Vec3> normals;
    RSR::point_cloud_normals(points, normal_opts, normals, RSR::NormalOrientation::None);
    if (normals.size() != points.size())
        normals.assign(points.size(), Vec3(0));

    const Geometry::GraphEdgeWeights weights = Geometry::tunnel_weight_graph(graph, normals);
    const Geometry::AMGraph3D forest = Geometry::minimum_spanning_forest(graph, weights.length);

    const std::vector<std::vector<NodeID>> candidates = trace_faces(graph, opts.max_edges);
    std::cout << "GGSR candidates: " << candidates.size() << std::endl;
    std::vector<std::vector<NodeID>> faces =
        select_faces(points, normals, graph, forest, candidates);
    orient_shared_edges(faces);

    for (const std::vector<NodeID>& face : faces) {
        std::vector<Vec3> corners;
        corners.reserve(face.size());
        for (const NodeID id : face)
            corners.push_back(points[id]);
        result.add_face(corners);
    }
    stitch_mesh(result, 1e-8);
    result.cleanup();

    const int count = static_cast<int>(faces.size());
    std::cout << "GGSR mst edges: " << forest.no_edges() << std::endl;
    std::cout << "GGSR faces: " << count << std::endl;
    return count;
}

} // namespace HMesh::GGSR
