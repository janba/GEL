/* ----------------------------------------------------------------------- *
 * This file is part of GEL, http://www.imm.dtu.dk/GEL
 * Copyright (C) the authors and DTU Informatics
 * For license and list of authors, see ../../doc/intro.pdf
 * ----------------------------------------------------------------------- */

/**
 * @file GGSR.h
 * @brief Gabriel graph surface reconstruction.
 */

#ifndef HMESH_GGSR_H
#define HMESH_GGSR_H

#include <vector>
#include <GEL/CGLA/Vec.h>
#include <GEL/HMesh/Manifold.h>

namespace HMesh::GGSR {

/// Gabriel search radius is `radius_factor` times the median nearest-neighbor
/// distance. That absolute radius is passed to `Geometry::gabriel_edges`.
/// `max_edges` is the maximum number of steps in each of the two walks
/// grown from a corner, counting the edge that leaves the corner. The
/// default is 5, so a face has at most 10 edges.
struct GGSROpts {
    double radius_factor = 4.0;
    int max_edges = 5;
};

/** Find Gabriel-graph faces and write them into `result`.
 The point cloud is connected by the radius-limited Gabriel graph. Vertex
 normals are the unoriented adaptive covariance estimate. The
 tunnel-weighted minimum spanning forest of that graph is then built, one
 tree per connected component. An edge of length `l` costs
 `l * (1 + |ê·n| + |ê·m|)`. The number of forest edges is printed as
 `GGSR mst edges: M`. Face finding walks the full Gabriel graph.
 At each vertex, every pair of incident edges is a corner, and that corner
 produces at most one face. A corner is dropped before the search when
 another incident edge projects between its two edges and the angle
 between that edge and the corner plane is smaller than the angle between
 the two edges. Two walks leave along the edges that remain. Each walk
 takes at most `max_edges` steps, counting its first edge. The walks
 alternate, depth first, and the lower-id edge moves first. At each vertex
 the unused incident edges are tried in increasing order of length times
 the angle with the corner plane. An edge in the plane has angle 0. An
 equal product keeps the smaller neighbor id.
 The first vertex shared by the two walks closes the face. The polygon is
 the two paths traced from that vertex back to the corner. A branch dies
 when it repeats a vertex or would pass `max_edges`. A finished cycle is
 simple, contains both edges of the corner, and has at least three edges.
 The tracer can claim each corner of that cycle and refuse to start from
 or step onto a claimed corner. That single-use check is currently
 switched off (`kExclusiveCorners` in `GGSR.cpp`), so one corner may
 belong to several cycles. The same undirected cycle is kept once,
 starting at its least vertex id and leaving toward the smaller cycle
 neighbor. Not every cycle of the graph is found. These cycles are
 candidates. `kGrowthMode` in `GGSR.cpp` chooses which of them enter the
 mesh. The default is 2.
 A candidate carries a Newell normal. On an undirected edge, the side is
 the one where the other cycle neighbor of the lower endpoint lies
 relative to the edge normal, the same test as for a triangle. The
 polygon is ranked there by its perimeter divided by the absolute cosine
 between its normal and the edge normal. The queue multiplies that score
 by `2 - cos(alpha)` for every polygon already stored across one of its
 edges, after the two cycles have been given opposite directions on the
 shared edge. Accepting a polygon occupies one side of each of its edges.
 An edge holds at most one polygon per side and never a third. At each
 vertex the polygon's two edges form a wedge, and a non-shared edge of
 either polygon lying in the other's wedge rejects the new polygon.
 Mode 1 queues both sides of every forest edge and the free side of each
 edge an accepted polygon opens. Mode 2 emits the single lowest-scoring
 polygon on any Gabriel edge and then queues only free sides, with the
 winding fixed so the polygon crosses the parent edge opposite the
 parent. Mode 3 drains the forest before opening any other edge, then
 grows like mode 2. After the queue, each connected set of kept polygons
 is oriented so a shared edge is traversed in opposite directions. The
 kept polygons are added to `result`. `stitch_mesh` joins vertices within
 `1e-8`, then `cleanup` runs. The raw candidate set is not written out.
 The run prints `GGSR mode: M`, `GGSR corners: K`, `GGSR candidates: C`,
 `GGSR mst edges`, and `GGSR faces: N`. The return value is `N`, the
 number of polygons kept in the mesh. */
int reconstruct(const std::vector<CGLA::Vec3d>& points,
                const GGSROpts& opts,
                Manifold& result);

}

#endif
