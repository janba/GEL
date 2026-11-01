"""Trace principal curvature lines and asymptotic curves on a triangle mesh.

The mesh is loaded like the other demos in this directory. Curvature comes from
Manifold.principal_curvatures. A curve takes steps in the current triangle,
uses barycentric coordinates to see which edge it crossed, and projects into
the triangle that contains the new point. Directions inside a triangle are the
barycentric combination of the vertex directions. A curvature line keeps the
principal direction it started with when that direction changes from the
minimum to the maximum, or the reverse.

The program traces both principal directions and both asymptotic directions.
Each family has its own seeds and its own curve network, so either network can
be shown or hidden in the viewer. The first seed triangle of a family is
random. Each later triangle is the farthest from the triangles already chosen,
by Dijkstra on the dual graph; chosen triangles are sources at distance 0. A
curve that does not stop early has length equal to the bounding-box diagonal
times --length (default 1). Every curve has its own hue; saturation and value
stay fixed.
"""

import argparse
import colorsys
import heapq
import math
from sys import argv

import numpy as np
import polyscope as ps
from pygel3d import hmesh

EPS = 1e-12
MAX_CROSSES = 16


def normalize(v):
    length = np.linalg.norm(v)
    if length == 0.0:
        return v
    return v / length


def barycentric(p0, p1, p2, point):
    """Barycentric coordinates of point in the plane of triangle p0, p1, p2.

    A negative coordinate means the point is outside the edge opposite that
    vertex. The formula uses only the in-plane part of the vector from p0.
    """
    v0 = p1 - p0
    v1 = p2 - p0
    v2 = point - p0
    d00 = np.dot(v0, v0)
    d01 = np.dot(v0, v1)
    d11 = np.dot(v1, v1)
    d20 = np.dot(v2, v0)
    d21 = np.dot(v2, v1)
    denom = d00 * d11 - d01 * d01
    if abs(denom) < 1e-20:
        return None
    b1 = (d11 * d20 - d01 * d21) / denom
    b2 = (d00 * d21 - d01 * d20) / denom
    return np.array([1.0 - b1 - b2, b1, b2])


def inside(bary):
    return bary is not None and np.all(bary >= -EPS)


def sanitize(bary):
    clipped = np.maximum(bary, 0.0)
    total = clipped.sum()
    if total <= 0.0:
        return np.full(3, 1.0 / 3.0)
    return clipped / total


def first_exit(b_start, b_end):
    """Edge where the segment from b_start to b_end first leaves the triangle.

    Coordinates vary linearly, so coordinate i is zero at
    t = b_start[i] / (b_start[i] - b_end[i]). The smallest t in [0, 1] whose
    end coordinate is negative is the exit, and that edge is opposite vertex i.
    """
    best_t = 2.0
    best_i = -1
    for i in range(3):
        if b_end[i] >= -EPS:
            continue
        denom = b_start[i] - b_end[i]
        t = 0.0 if denom <= 1e-18 else b_start[i] / denom
        if t < -EPS or t > 1.0 + 1e-9:
            continue
        if t < best_t:
            best_t = t
            best_i = i
    if best_i < 0:
        return -1, 1.0
    return best_i, max(0.0, best_t)


def project_to_plane(origin, normal, point):
    return point - normal * np.dot(point - origin, normal)


def plane_of(mesh, face):
    """Unit normal and a point of face. Returns None when the face is degenerate."""
    verts = mesh["verts"][face]
    p0, p1, p2 = mesh["positions"][verts]
    normal = np.cross(p1 - p0, p2 - p0)
    length = np.linalg.norm(normal)
    if length < 1e-18:
        return None
    return p0, normal / length


def shortest_edge(mesh, face):
    verts = mesh["verts"][face]
    p = mesh["positions"][verts]
    edges = (
        np.linalg.norm(p[1] - p[0]),
        np.linalg.norm(p[2] - p[1]),
        np.linalg.norm(p[0] - p[2]),
    )
    return min(edges)


def point_at(mesh, face, bary):
    verts = mesh["verts"][face]
    p = mesh["positions"][verts]
    return bary[0] * p[0] + bary[1] * p[1] + bary[2] * p[2]


def build_mesh(manifold):
    """Positions, per-face vertices, and the face across each opposite edge."""
    positions = np.array(manifold.positions(), dtype=np.float64, copy=True)
    nfaces = manifold.no_allocated_faces()
    verts = np.full((nfaces, 3), -1, dtype=np.int64)
    neighbors = np.full((nfaces, 3), -1, dtype=np.int64)
    face_ids = []
    for face in manifold.faces():
        face = int(face)
        face_ids.append(face)
        incident = [int(v) for v in manifold.circulate_face(face, "v")]
        adjacent = [int(f) for f in manifold.circulate_face(face, "f")]
        if len(incident) != 3 or len(adjacent) != 3:
            continue
        verts[face] = incident
        # Halfedge i ends at vertex i and leaves vertex i-1. The neighbor
        # across that halfedge is opposite vertex (i + 1) mod 3.
        for i in range(3):
            other = adjacent[i]
            if manifold.face_in_use(other):
                neighbors[face, (i + 1) % 3] = other
    low = positions.min(axis=0)
    high = positions.max(axis=0)
    diagonal = float(np.linalg.norm(high - low))
    return {
        "positions": positions,
        "verts": verts,
        "neighbors": neighbors,
        "faces": face_ids,
        "diagonal": diagonal,
    }


def curvature_fields(manifold):
    """Principal curvatures and directions, plus asymptotic directions.

    An asymptotic direction satisfies k_max cos^2 θ + k_min sin^2 θ = 0 in the
    principal frame, so tan θ = ±sqrt(-k_max / k_min). Real directions exist
    where the principal curvatures have opposite signs.
    """
    count = manifold.no_allocated_vertices()
    kmin = np.zeros(count)
    kmax = np.zeros(count)
    dmin = np.zeros((count, 3))
    dmax = np.zeros((count, 3))
    asym_pos = np.zeros((count, 3))
    asym_neg = np.zeros((count, 3))
    hyperbolic = np.zeros(count, dtype=bool)
    for vertex in manifold.vertices():
        vertex = int(vertex)
        lo, hi, dir_lo, dir_hi = manifold.principal_curvatures(vertex, use_opposite_vertices=True)
        kmin[vertex] = lo
        kmax[vertex] = hi
        dmin[vertex] = normalize(np.asarray(dir_lo, dtype=np.float64))
        dmax[vertex] = normalize(np.asarray(dir_hi, dtype=np.float64))
        if lo * hi < 0.0:
            slope = np.sqrt(-hi / lo)
            asym_pos[vertex] = normalize(dmax[vertex] + slope * dmin[vertex])
            asym_neg[vertex] = normalize(dmax[vertex] - slope * dmin[vertex])
            hyperbolic[vertex] = True
    return {
        "kmin": kmin,
        "kmax": kmax,
        "dmin": dmin,
        "dmax": dmax,
        "asym_pos": asym_pos,
        "asym_neg": asym_neg,
        "hyperbolic": hyperbolic,
    }


def project_tangent(vector, normal):
    return vector - normal * np.dot(vector, normal)


def best_continuation(candidates, reference):
    """Candidate whose direction best continues reference.

    The score is the cosine with reference, so a shorter projected vector does
    not lose to a longer one pointing the wrong way.
    """
    best = None
    best_cosine = -np.inf
    for direction in candidates:
        length = np.linalg.norm(direction)
        if length < 1e-10:
            continue
        cosine = np.dot(direction, reference) / length
        if cosine > best_cosine:
            best_cosine = cosine
            best = direction
    return best


def vertex_sample(fields, kind, vertex, normal, reference):
    """Direction at one vertex that continues reference.

    The minimum and maximum labels swap where the two curvatures cross. A
    curvature line keeps the principal direction it arrived with, whichever
    label that direction has at this vertex.
    """
    if kind == "asymptotic":
        if not fields["hyperbolic"][vertex]:
            return None
        first = project_tangent(fields["asym_pos"][vertex], normal)
        second = project_tangent(fields["asym_neg"][vertex], normal)
    else:
        first = project_tangent(fields["dmin"][vertex], normal)
        second = project_tangent(fields["dmax"][vertex], normal)
    return best_continuation((first, -first, second, -second), reference)


def interpolate_direction(mesh, fields, kind, face, bary, reference):
    plane = plane_of(mesh, face)
    if plane is None:
        return None
    _, normal = plane
    reference = project_tangent(reference, normal)
    if np.linalg.norm(reference) < 1e-10:
        return None
    reference = normalize(reference)
    combined = np.zeros(3)
    for weight, vertex in zip(bary, mesh["verts"][face]):
        sample = vertex_sample(fields, kind, int(vertex), normal, reference)
        if sample is None:
            return None
        combined += weight * sample
    combined = project_tangent(combined, normal)
    if np.linalg.norm(combined) < 1e-10:
        return None
    return normalize(combined)


def seed_directions(mesh, fields, kind, face):
    """Both directions to trace from a seed, projected into the face.

    Principal lines use the minimum and maximum directions. Asymptotic lines
    use both directions in which the normal curvature is zero.
    """
    plane = plane_of(mesh, face)
    if plane is None:
        return []
    _, normal = plane
    vertex = int(mesh["verts"][face, 0])
    if kind == "principal":
        stored = (fields["dmin"][vertex], fields["dmax"][vertex])
    else:
        if not fields["hyperbolic"][vertex]:
            return []
        stored = (fields["asym_pos"][vertex], fields["asym_neg"][vertex])
    directions = []
    for vector in stored:
        direction = project_tangent(vector, normal)
        if np.linalg.norm(direction) < 1e-10:
            continue
        directions.append(normalize(direction))
    return directions


def face_is_usable(mesh, fields, kind, face):
    if plane_of(mesh, face) is None or shortest_edge(mesh, face) < 1e-12:
        return False
    if kind != "asymptotic":
        return True
    return bool(np.all(fields["hyperbolic"][mesh["verts"][face]]))


def random_barycentric(rng):
    """Uniform random point in a triangle."""
    r1, r2 = rng.random(2)
    if r1 + r2 > 1.0:
        r1, r2 = 1.0 - r1, 1.0 - r2
    return np.array([1.0 - r1 - r2, r1, r2])


def dual_graph(mesh):
    """Triangles adjacent across an edge, weighted by centroid distance.

    The weight is the length of the path from one centroid to the other through
    the midpoint of the shared edge, so the Dijkstra distance stays on the mesh.
    """
    positions = mesh["positions"]
    centroids = {}
    for face in mesh["faces"]:
        face = int(face)
        verts = mesh["verts"][face]
        if verts[0] < 0:
            continue
        centroids[face] = positions[verts].mean(axis=0)
    adjacency = {face: [] for face in centroids}
    seen = set()
    for face, center in centroids.items():
        verts = mesh["verts"][face]
        for slot, other in enumerate(mesh["neighbors"][face]):
            other = int(other)
            if other < 0 or other == face or other not in centroids:
                continue
            key = (face, other) if face < other else (other, face)
            if key in seen:
                continue
            seen.add(key)
            endpoint_a = positions[verts[(slot + 1) % 3]]
            endpoint_b = positions[verts[(slot + 2) % 3]]
            midpoint = 0.5 * (endpoint_a + endpoint_b)
            weight = float(
                np.linalg.norm(center - midpoint)
                + np.linalg.norm(centroids[other] - midpoint)
            )
            adjacency[face].append((other, weight))
            adjacency[other].append((face, weight))
    return adjacency


def farthest_seeds(mesh, fields, kind, count, rng):
    """Seed triangles by farthest-point sampling on the dual graph.

    The first usable triangle is random. Each triangle chosen after that is a
    source at distance 0, together with the ones already chosen, and the next
    seed is the usable triangle farthest from that set. The point on the
    triangle is random.
    """
    if count <= 0:
        return []
    adjacency = dual_graph(mesh)
    eligible = [face for face in adjacency if face_is_usable(mesh, fields, kind, face)]
    if not eligible:
        return []
    remaining = set(eligible)
    distance = {face: math.inf for face in adjacency}
    heap = []

    def add_source(source):
        """Continue Dijkstra with source as another distance-0 triangle."""
        distance[source] = 0.0
        heapq.heappush(heap, (0.0, source))
        while heap:
            current, face = heapq.heappop(heap)
            if current > distance[face]:
                continue
            for other, weight in adjacency[face]:
                updated = current + weight
                if updated < distance[other]:
                    distance[other] = updated
                    heapq.heappush(heap, (updated, other))

    first = eligible[int(rng.integers(0, len(eligible)))]
    remaining.remove(first)
    add_source(first)
    seeds = [(first, random_barycentric(rng))]
    while len(seeds) < count and remaining:
        farthest = max(remaining, key=lambda face: (distance[face], -face))
        remaining.remove(farthest)
        add_source(farthest)
        seeds.append((farthest, random_barycentric(rng)))
    return seeds


def walk_to_containing_face(mesh, face, start, target):
    """Project target into the triangle that contains the step.

    Returns the landed point, its face, barycentric coordinates, the polyline
    length of the walk, and whether the walk stopped on a boundary or a loop.
    """
    traveled = 0.0
    came_from = -1
    point = start
    for _ in range(MAX_CROSSES):
        plane = plane_of(mesh, face)
        if plane is None:
            return point, face, None, traveled, True
        origin, normal = plane
        projected = project_to_plane(origin, normal, target)
        verts = mesh["verts"][face]
        corners = mesh["positions"][verts]
        b_start = barycentric(*corners, point)
        b_end = barycentric(*corners, projected)
        if b_start is None or b_end is None:
            return point, face, None, traveled, True
        if inside(b_end):
            traveled += float(np.linalg.norm(projected - point))
            return projected, face, sanitize(b_end), traveled, False
        edge, t = first_exit(b_start, b_end)
        if edge < 0:
            return point, face, sanitize(b_start), traveled, True
        edge_point = point + t * (projected - point)
        traveled += float(np.linalg.norm(edge_point - point))
        nxt = int(mesh["neighbors"][face, edge])
        if nxt < 0 or nxt == came_from:
            return edge_point, face, sanitize(barycentric(*corners, edge_point)), traveled, True
        came_from = face
        face = nxt
        plane = plane_of(mesh, face)
        if plane is None:
            return edge_point, face, None, traveled, True
        origin, normal = plane
        point = project_to_plane(origin, normal, edge_point)
    return point, face, None, traveled, True


def trace_ray(mesh, fields, kind, face, bary, reference, budget):
    points = [point_at(mesh, face, bary)]
    length = 0.0
    while length < budget:
        direction = interpolate_direction(mesh, fields, kind, face, bary, reference)
        if direction is None:
            break
        room = budget - length
        step = min(0.25 * shortest_edge(mesh, face), room)
        if step < 1e-8 * mesh["diagonal"]:
            break
        target = points[-1] + step * direction
        landed, face, bary, traveled, stopped = walk_to_containing_face(
            mesh, face, points[-1], target
        )
        if traveled > 0.0 and np.linalg.norm(landed - points[-1]) > 0.0:
            points.append(landed)
            length += traveled
        if stopped or bary is None:
            break
        reference = direction
    return points, length


def trace_line(mesh, fields, kind, face, bary, reference, budget):
    """One curve through the seed, running both ways along reference."""
    forward, forward_length = trace_ray(mesh, fields, kind, face, bary, reference, budget)
    backward, backward_length = trace_ray(
        mesh, fields, kind, face, bary, -reference, budget
    )
    if len(backward) > 1:
        curve = list(reversed(backward[1:])) + forward
    else:
        curve = forward
    if len(curve) < 2:
        return None, 0.0
    return curve, forward_length + backward_length


def trace_family(mesh, fields, kind, count, rng, length_factor):
    """Up to two curves per seed, one for each direction of this family.

    Seed triangles are farthest-point samples on the dual graph.
    """
    curves = []
    lengths = []
    budget = 0.5 * mesh["diagonal"] * length_factor
    for face, bary in farthest_seeds(mesh, fields, kind, count, rng):
        for reference in seed_directions(mesh, fields, kind, face):
            curve, length = trace_line(mesh, fields, kind, face, bary, reference, budget)
            if curve is not None:
                curves.append(curve)
                lengths.append(length)
    return curves, lengths


def curve_hues(count):
    """One RGB color per curve. Saturation and value stay fixed while hue varies."""
    saturation = 0.75
    value = 0.95
    if count <= 0:
        return []
    return [
        colorsys.hsv_to_rgb(index / count, saturation, value)
        for index in range(count)
    ]


def register_curves(name, curves):
    if not curves:
        return
    nodes = []
    edges = []
    edge_colors = []
    for curve, color in zip(curves, curve_hues(len(curves))):
        base = len(nodes)
        nodes.extend(curve)
        for index in range(len(curve) - 1):
            edges.append((base + index, base + index + 1))
            edge_colors.append(color)
    network = ps.register_curve_network(name, np.asarray(nodes), np.asarray(edges, dtype=np.int32))
    network.add_color_quantity(
        "color", np.asarray(edge_colors, dtype=np.float64), defined_on="edges", enabled=True
    )
    network.set_radius(0.0015)


def report(kind, lengths, diagonal, length_factor):
    if not lengths:
        print(f"{kind}: 0 curves")
        return
    target = diagonal * length_factor
    print(
        f"{kind}: {len(lengths)} curves, length {min(lengths):.4g} .. {max(lengths):.4g}"
        f" (target {target:.4g})"
    )


def check_barycentric_exit():
    """A segment from inside a triangle must name the edge it crosses."""
    p0 = np.array([0.0, 0.0, 0.0])
    p1 = np.array([1.0, 0.0, 0.0])
    p2 = np.array([0.0, 1.0, 0.0])
    start = np.array([0.2, 0.2, 0.0])
    end = np.array([0.2, -0.2, 0.0])
    b_start = barycentric(p0, p1, p2, start)
    b_end = barycentric(p0, p1, p2, end)
    edge, t = first_exit(b_start, b_end)
    if edge != 2 or not (0.0 < t < 1.0):
        raise RuntimeError(f"barycentric exit check failed: edge {edge}, t {t}")
    print("barycentric exit check passed")


def parse_args(arguments):
    parser = argparse.ArgumentParser(description="Trace curvature lines on a triangle mesh.")
    parser.add_argument("mesh", nargs="?", default="../../../data/Solids/torus.obj")
    parser.add_argument(
        "-n", type=int, default=50,
        help="number of seeds for each family; each seed traces both directions of that family",
    )
    parser.add_argument(
        "--length", type=float, default=1.0,
        help="factor on the curve length; 1 is the bounding-box diagonal",
    )
    parsed = parser.parse_args(arguments)
    return parsed.mesh, max(parsed.n, 0), max(parsed.length, 0.0)


def main():
    filename, count, length_factor = parse_args(argv[1:])
    check_barycentric_exit()

    ps.init()
    ps.set_ground_plane_mode("shadow_only")

    manifold = hmesh.load(filename)
    hmesh.triangulate(manifold)
    mesh = build_mesh(manifold)
    fields = curvature_fields(manifold)
    corners = [list(mesh["verts"][face]) for face in mesh["faces"]]
    ps.register_surface_mesh(filename, mesh["positions"], corners)

    families = (
        ("principal", "principal curvature lines"),
        ("asymptotic", "asymptotic curves"),
    )
    rng = np.random.default_rng()
    for kind, name in families:
        traced, lengths = trace_family(mesh, fields, kind, count, rng, length_factor)
        report(kind, lengths, mesh["diagonal"], length_factor)
        register_curves(name, traced)
    ps.show()


if __name__ == "__main__":
    main()
