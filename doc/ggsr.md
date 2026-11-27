# Gabriel graph surface reconstruction
_written by Grok based on an algorithm by Andreas_

GGSR builds a polygon mesh from a point cloud. Candidates are cycles traced on the radius-limited Gabriel graph. Every pair of edges at a vertex is a corner, and each corner produces at most one cycle. Two walks leave along the two edges of the corner. They alternate, depth first, and stop at the first vertex they both reach. Before the walks start, a corner is dropped when another incident edge projects into the wedge between its two edges and makes a smaller angle with the corner plane than those two edges make with each other. An outgoing edge is then tried in order of its length times its angle with that plane. The smallest product is tried first. A queue then keeps a subset of those cycles. Each connected set of kept polygons is given one consistent orientation.

The C++ entry point is `HMesh::GGSR::reconstruct` in `src/GEL/HMesh/GGSR.h`. It clears `result`, writes the mesh, prints `GGSR mode: M`, `GGSR corners: K`, `GGSR candidates: C`, `GGSR mst edges`, and `GGSR faces: N`, and returns `N`. `C` is the number of traced cycles. `N` is the number of polygons kept in the mesh. An empty cloud, or one with more points than `int` can hold, prints mode `M` and the four counts as 0 and returns 0.

In Python the function is `hmesh.ggsr_recon(vertices, radius_factor=4.0, max_edges=5)`. It returns only the `Manifold`. Those lines are the C++ print. `src/demo/GGSR/ggsr.py` reconstructs an OBJ point cloud, or 400 points on the unit sphere, and draws the mesh together with the forest. `--radius` sets the factor and `--edges` sets `max_edges`. The growth mode is the C++ constant `kGrowthMode`, not a Python argument.

`GGSROpts::radius_factor` defaults to 4. `GGSROpts::max_edges` defaults to 5. It is the maximum number of steps in each of the two walks, counting the edge that leaves the corner. A face therefore has at most twice that many edges.

## Graph, normals, and the forest

The Gabriel radius is `radius_factor` times the median nearest-neighbor distance. A non-positive factor sets the radius to 0. With fewer than two points, or with no finite positive neighbor distance, the spacing used in that product is 1. An even count of nearest distances takes the average of the two central values. `Geometry::gabriel_edges` supplies the graph, one node per input point, in input order.

Normals are the unoriented adaptive estimate: `RSR::point_cloud_normals` with Euclidean distance and `NormalOrientation::None`. That is the same estimate as `hmesh.rsr_normals(..., use_Euclid_dist=True, orientation="none")`. The run prints `adaptive normal median k`. A missing or short normal array is replaced by zeros.

The forest is `Geometry::minimum_spanning_forest` on `Geometry::tunnel_weight_graph`. An edge of Euclidean length `L` costs `L * (1 + |ê·n_a| + |ê·n_b|)`. An edge that runs along the normals costs more than one that stays in the tangent plane. The count printed as `GGSR mst edges` is the number of forest edges. The tracer does not use the forest. Modes 1 and 3 offer forest edges to the queue. Mode 2, the default, grows from one seed polygon and does not. The demo draws the forest beside the mesh.

## Corners

A corner is an unordered pair of Gabriel edges that meet at a vertex. Every pair whose two directions are defined is a corner. A direction whose squared length is at most `1e-24`, or is not finite, is skipped. A vertex of degree less than 2 has no corner. Neighbors come out of the adjacency map in increasing id order, and each pair is stored in that order.

One search uses both edges. The walk along the lower id moves first, then the walks alternate. The corner produces at most one face.

A corner is rejected before any walk is traced. Take another incident edge whose direction is defined. Project that edge onto the plane of the corner. The plane normal is the cross product of the two corner edges, lower id first, so the wedge is the smaller angle between them. The projection lies in the wedge when the turn from the lower-id edge to the projection is strictly inside that angle. A projection shorter than `1e-24` in squared length has no direction in the plane and does not reject the corner. If the projection does lie in the wedge, and the angle between the edge and the plane is strictly smaller than the angle between the two corner edges, the corner is dropped. One such edge is enough. The angle with the plane is 0 for an edge in the plane and a right angle for an edge along the normal. `K`, printed as `GGSR corners: K`, counts the corners that remain.

## The search

Each edge of a remaining corner is the first step of one walk. A direction whose squared length is at most `1e-24`, or is not finite, skips that corner. The same test skips a later edge. A corner whose two edges have no reliable plane, because their cross product is too short or not finite, is not traced.

The search is depth first. The lower-id walk takes the first extra edge, then the other walk takes one, and the turns continue to alternate. A walk that has used `max_edges` steps takes no more edges; the other walk continues. The edge that leaves the corner counts as a step. The default limit is 5.

At the current vertex every other incident edge is a candidate. The edge just used is not a candidate, and neither is any vertex already on this walk. Candidates are tried in increasing order of Euclidean length times the angle between the edge and the corner plane. That angle is the same line-to-plane angle used when a corner is rejected. It is 0 for an edge in the plane and a right angle for an edge along the normal, and it is measured in radians. An equal product keeps the smaller neighbor id.

A candidate that already lies on the other walk, anywhere except the corner vertex itself, closes the face. The polygon is assembled by tracing both walks from that shared vertex back to the corner. The part of a walk beyond the shared vertex is left out. The remaining candidates at this vertex are not tried, and the other corner searches do not continue this corner. A branch that reaches the step limit without a meeting is abandoned, and the next edge in order is tried.

When `kExclusiveCorners` is set, a corner already claimed by an earlier face is not entered. The search tries another outgoing edge instead.

When the graph has fewer nodes than `int` can hold, the step limit is also capped by the number of nodes. `max_edges` below 2 yields no faces. A kept cycle is simple, uses both edges of its corner, and has at least three edges. A shorter meeting is kept only when each edge taken on the way has a smaller length-angle product, at the vertex where it is chosen, than the edges tried after it.

## One corner, one cycle

`kExclusiveCorners` in `src/GEL/HMesh/GGSR.cpp` is currently `false`. While it is false, a corner may belong to several cycles. The checks and the claim are still in the tracer and return immediately.

When the flag is set, a finished cycle claims the corner at each of its vertices: the unordered pair of its two cycle neighbors there. A later walk does not start from a claimed corner. A claimed corner is skipped at a vertex, and the search tries the next outgoing edge. The first completed search keeps the corner.

## Keeping a cycle once

Each kept cycle is rotated so its least vertex id is first. If the second vertex is greater than the last, the rest of the cycle is reversed. The cycle then leaves its least vertex toward the smaller of its two cycle neighbors.

The cycles are sorted and identical sequences are dropped. `C`, printed as `GGSR candidates: C`, is the number of cycles left after that. The mesh keeps a subset. `N`, printed as `GGSR faces: N` and returned by `reconstruct`, is the number of polygons in that subset. Stitching does not change the printed number.

## Which polygons enter the mesh

`kGrowthMode` in `src/GEL/HMesh/GGSR.cpp` selects the queue. The default is 2. The run prints `GGSR mode: M`. Only a traced cycle can be accepted. LRsR is not used.

A polygon has a Newell normal. Reversing its vertex list flips that normal. For an undirected edge `a--b` with `a < b`, the edge normal is the same average used by LRsR: the two endpoint normals are flipped into one hemisphere and added. The polygon sits on the side where `(b - a) × (c - a)` agrees with that normal. `c` is the other cycle neighbor of `a`, so a triangle uses its third vertex and the side does not depend on winding. The absolute cosine must exceed `1e-8`. A polygon that does not sit clearly on the side being offered is not a candidate for that side.

The base score on the proposing edge is the perimeter divided by the absolute cosine between the Newell normal and the edge normal. A zero or non-finite projection is not queued. The same polygon can score differently on each of its edges. The queued score multiplies the base by `2 - cos(alpha)` for every polygon already stored across one of its edges. Alpha is the angle between the two Newell normals after the cycles are given opposite directions on the shared edge. That comparison does not use the winding stored for the new polygon. Coplanar normals that agree give 1. Coplanar normals that oppose give 3. The factors multiply. A popped score that has risen by more than `1e-9` times the larger of 1 and the absolute queued score is pushed again with a new stamp. An older stamp is ignored. Ties break by the smaller polygon id, then the smaller edge endpoints, then the side.

Accepting a polygon occupies one side of every edge it uses. The side is the geometric side under that edge's normal. An edge holds one polygon per side and no third polygon. At each vertex the two incident edges form a wedge. The wedge test is LRsR's, in the plane perpendicular to the vertex normal: a non-shared edge of either polygon lying in the other's wedge rejects the new polygon, in both directions. A shared edge is allowed. A side keeps its polygons in base-score order and has one live queue entry. A popped polygon that is already in the mesh, or whose side is already occupied, closes the side. A polygon that fails the side, third-face, or wedge test is replaced by the next polygon on that side.

Mode 1 queues both sides of every forest edge, and the free side of each newly used edge of an accepted polygon, in one score queue. The winding is the edge-normal winding: left of `a → b` traverses `a` then `b`.

Mode 2 emits the single lowest-scoring polygon directly, on any Gabriel edge. Its winding is the edge-normal winding of the winning proposal. Each of its edges then queues only the side it does not occupy. Later polygons are queued only on the free side of an edge that is not already in the front. A sheet the seed does not reach stays empty. The winding is fixed when the polygon is queued so that it crosses the parent edge opposite the parent. On pop, before the score is checked again, a polygon whose winding meets any stored polygon in the same direction on a shared edge is discarded and the next polygon on that side is tried.

Mode 3 drains both sides of the forest edges first and does not open other edges during that drain. That pass uses the edge-normal winding and does not test orientation. It then queues the free side of each edge of the polygons already kept, and from there grows like mode 2, including the orientation test.

## Orientation

After the queue is empty, each connected set of kept polygons is oriented. Two polygons are neighbors when they share an edge. The earliest kept polygon keeps its order. The walk is a breadth-first flood fill.

A neighbor is reversed when its cyclic order traverses the shared edge in the same direction as the polygon already accepted. Reversal reverses the whole vertex list. The walk then continues from that neighbor. A polygon already visited is not reversed again. The test uses only the cyclic order of the vertex indices. Normals are not consulted.

Consistent neighbors run in opposite directions along a shared edge. A set that cannot be oriented, because some later edge disagrees with a polygon already fixed, keeps the orientation assigned on the first visit.

## Mesh output

Each oriented polygon is added with `Manifold::add_face`, using the input point positions. `stitch_mesh` then joins boundary vertices within `1e-8`, and `cleanup` runs. Vertices that do not meet within that distance stay separate. The raw candidate set is not written out. The queue already refuses a third polygon on an edge. Not every cycle of the Gabriel graph is found, and not every traced cycle is kept. A through-sheet edge, one that runs along the vertex normals, is an ordinary Gabriel edge. A corner that includes one can still produce a candidate.
