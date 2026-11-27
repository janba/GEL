//
//  hmesh_functions.hpp
//  PyGEL
//
//  Created by Jakob Andreas Bærentzen on 04/11/2017.
//  Copyright © 2017 Jakob Andreas Bærentzen. All rights reserved.
//

#ifndef hmesh_functions_hpp
#define hmesh_functions_hpp

#if defined(__APPLE__) || defined(__linux__)
#define DLLEXPORT __attribute__ ((visibility ("default")))
#else
#define DLLEXPORT __declspec(dllexport)
#endif

#include <stdbool.h>

#include "Vec3dVector.h"

typedef char* Manifold_ptr;
typedef char* IntVector_ptr;
typedef char* Graph_ptr;
typedef char* MeshVec_ptr;


#ifdef __cplusplus
extern "C" {
#endif
    DLLEXPORT int stitch_mesh(Manifold_ptr m_ptr, double rad);

    DLLEXPORT bool valid(const Manifold_ptr m_ptr);
    DLLEXPORT bool closed(const Manifold_ptr m_ptr);

    DLLEXPORT void bbox(const Manifold_ptr m_ptr, double* pmin, double* pmax);
    DLLEXPORT void bsphere(const Manifold_ptr m_ptr, double* c, double* r);

    DLLEXPORT bool load(const char*, Manifold_ptr m_ptr);
    DLLEXPORT bool obj_load(const char*, Manifold_ptr m_ptr);
    DLLEXPORT bool off_load(const char*, Manifold_ptr m_ptr);
    DLLEXPORT bool ply_load(const char*, Manifold_ptr m_ptr);
    DLLEXPORT bool x3d_load(const char*, Manifold_ptr m_ptr);

    DLLEXPORT bool obj_save(const char*, Manifold_ptr m_ptr);
    DLLEXPORT bool off_save(const char*, Manifold_ptr m_ptr);
    DLLEXPORT bool x3d_save(const char*, Manifold_ptr m_ptr);


    DLLEXPORT void remove_caps(Manifold_ptr m_ptr, float thresh);

    DLLEXPORT void remove_needles(Manifold_ptr m_ptr, float thresh, bool averagePositions);

    DLLEXPORT void close_holes(Manifold_ptr m_ptr, int max_size);

    DLLEXPORT void flip_orientation(Manifold_ptr m_ptr);

    DLLEXPORT void merge_coincident_boundary_vertices(Manifold_ptr m_ptr, double rad);

    DLLEXPORT void minimize_curvature(Manifold_ptr m_ptr, bool anneal);

    DLLEXPORT void minimize_dihedral_angle(Manifold_ptr m_ptr, int max_iter, bool anneal, bool alpha, double gamma);

    DLLEXPORT void maximize_min_angle(Manifold_ptr m_ptr, float thresh, bool anneal);

    DLLEXPORT void optimize_valency(Manifold_ptr m_ptr, bool anneal);

    DLLEXPORT void randomize_mesh(Manifold_ptr m_ptr, int max_iter);

    DLLEXPORT void quadric_simplify(Manifold_ptr m_ptr, double keep_fraction, double singular_thresh, double error_thresh);

    DLLEXPORT float average_edge_length(const Manifold_ptr m_ptr);

    DLLEXPORT float median_edge_length(const Manifold_ptr m_ptr);

    DLLEXPORT int refine_edges(Manifold_ptr m_ptr, float t);

    DLLEXPORT void cc_split(Manifold_ptr m_ptr);

    DLLEXPORT void loop_split(Manifold_ptr m_ptr);

    DLLEXPORT void root3_subdivide(Manifold_ptr m_ptr);

    DLLEXPORT void rootCC_subdivide(Manifold_ptr m_ptr);

    DLLEXPORT void butterfly_subdivide(Manifold_ptr m_ptr);

    DLLEXPORT void cc_smooth(Manifold_ptr m_ptr);
    
    DLLEXPORT void volume_preserving_cc_smooth(Manifold_ptr m_ptr, int iter);

    DLLEXPORT void regularize_quads(Manifold_ptr m_ptr, float weight, float shrink, int iter);

    DLLEXPORT void loop_smooth(Manifold_ptr m_ptr);

    DLLEXPORT void taubin_smooth(Manifold_ptr m_ptr, int iter);

    DLLEXPORT void laplacian_smooth(Manifold_ptr m_ptr, float weight, int iter);

    DLLEXPORT void anisotropic_smooth(Manifold_ptr m_ptr, float sharpness, int iter); 

    DLLEXPORT void volumetric_isocontour(Manifold_ptr m_ptr, int x_dim, int y_dim, int z_dim, float* data,
                                         double* pmin, double* pmax, 
                                         float tau,
                                         bool make_triangles, 
                                         bool high_is_inside,
                                         bool dual_connectivity);

    DLLEXPORT void shortest_edge_triangulate(Manifold_ptr m_ptr);

    DLLEXPORT void ear_clip_triangulate(Manifold_ptr m_ptr);

    DLLEXPORT void graph_to_feq(Graph_ptr _g_ptr, Manifold_ptr _m_ptr, double* node_radii, bool symmetrize, bool use_graph_radii);

    DLLEXPORT void non_rigid_registration(Manifold_ptr _m_ptr, Manifold_ptr _m_ref_ptr);

    /// Oriented normals for a point array, using the same estimate as rsr_recon
    /// when no normals are supplied. `normals` is a Fortran (N,3) buffer.
    /// `orientation` is 1 for the minimum spanning tree, which reconstruction
    /// uses, 2 for the shortest-path tree, 0 for clustering, and 3 to keep the
    /// covariance sign. `cone_check`
    /// gives a new normal the opposite sign from its parent when a tough tree
    /// edge sees another sheet. Clustering ignores it.
    DLLEXPORT void rsr_normals(double* vertices, int vertex_count, double* normals,
        bool use_Euclid_dist = false, int num_neighbors = 70, int orientation = 1,
        bool cone_check = false);

    /// Same estimate as `rsr_normals` for a propagation tree.
    /// `orientation` is 1 for the minimum spanning tree and 2 for the
    /// shortest-path tree. Any other value is the minimum spanning tree.
    /// `edges` holds `edge_count` pairs (parent, child). `cone[i]` is 1 when
    /// that edge ran the sheet cone check. Buffers hold at least `vertex_count` slots.
    DLLEXPORT void rsr_orientation_mst(double* vertices, int vertex_count, double* normals,
        int* edges, unsigned char* cone, int* edge_count,
        bool use_Euclid_dist = false, int num_neighbors = 70, bool cone_check = false,
        int orientation = 1);

    /// Local rotation system reconstruction. `vertices` is a Fortran (N, 3)
    /// array. `radius_factor` multiplies the median nearest-neighbor distance
    /// to set the Delaunay radius. `kGrowthMode` in LRsR.cpp selects the queue
    /// and is 2. Mode 1 queues both sides of every tunnel-weighted
    /// spanning-tree edge and, in the same queue, the free side of each new
    /// edge of an accepted triangle. Mode 2 starts from the single
    /// lowest-score triangle and then queues only those free sides. Mode 3
    /// exhausts the tree edges before opening any other edge, then continues
    /// like mode 2. The queued score multiplies the projected-perimeter score
    /// by `2 - cos(alpha)` for each face already across one of the triangle's
    /// edges, with the two faces oriented consistently along that edge.
    /// Coplanar agreeing normals use factor 1 and opposite normals use factor 3.
    /// A popped entry whose score has risen is pushed back at the current
    /// score. Mode 2 orients a queued triangle against the face across the
    /// edge that queued it, and drops a popped triangle that disagrees with
    /// any neighbor. A rejected triangle is replaced by the next score on the side
    /// that proposed it. Each component is then
    /// oriented from its first triangle by reversing a neighbor that
    /// traverses a shared edge in the same direction. Only the cyclic order
    /// is used.
    /// Prints `LRsR mode: M` and `LRsR iterations: N`. N is how many triangles
    /// the queue accepted. Mode 2 does not count its first triangle.
    /// A candidate on an occupied side of any of its edges is skipped. So is a
    /// third triangle on any edge, and a triangle whose wedge at a vertex
    /// overlaps a triangle already there. Projected onto the plane
    /// perpendicular to the vertex normal, the wedges overlap when a
    /// non-shared edge of either lies in the other's angle.
    DLLEXPORT void lrsr_recon(Manifold_ptr m_ptr, double* vertices, int vertex_count,
        double radius_factor);

    /// Gabriel graph surface reconstruction. `vertices` is a Fortran (N, 3)
    /// array. The Gabriel radius is `radius_factor` times the median
    /// nearest-neighbor distance. `max_edges` is the maximum number of steps
    /// in each of the two walks grown from a corner. The default is 5.
    /// Prints `GGSR mode: M`, `GGSR corners: K`, `GGSR candidates: C`,
    /// `GGSR mst edges`, and `GGSR faces: N`. `N` is the number of polygons
    /// kept in the mesh. `C` is the number of traced cycles.
    DLLEXPORT void ggsr_recon(Manifold_ptr m_ptr, double* vertices, int vertex_count,
        double radius_factor, int max_edges);

    DLLEXPORT void rsr_recon(Manifold_ptr m_ptr, double* vertices,
        double* normals, int vertex_count, int normal_count, bool use_Euclid_dist = false, int genus = -1,
        int num_neighbors = 70, double max_neighbor_dist = 20, double max_normal_ang = 60, int max_handle_dist = 50,
        int max_hole_edges = 100, bool cone_check = false);

    DLLEXPORT void hrsr_recon(Manifold_ptr m_ptr, double* vertices,
        double* normals, size_t vertex_count, size_t normal_count,
        int collapse_iters = 1, bool use_Euclid_dist = false,
        int genus = -1, int num_neighbors = 70, double max_neighbor_dist = 20, double max_normal_ang = 60, int max_handle_dist = 50,
        bool skip_reexpansion = false, int max_hole_edges = 100, bool cone_check = false);

    /// Same arguments as hrsr_recon. Collapses the RsR neighborhood, but only
    /// contracts edges inside the one-ring. The remaining edges are triangulated.
    DLLEXPORT void hrsr_recon_graph(Manifold_ptr m_ptr, double* vertices,
        double* normals, size_t vertex_count, size_t normal_count,
        int collapse_iters = 1, bool use_Euclid_dist = false,
        int genus = -1, int num_neighbors = 70, double max_neighbor_dist = 20, double max_normal_ang = 60, int max_handle_dist = 50,
        bool skip_reexpansion = false, int max_hole_edges = 100, bool cone_check = false);

    DLLEXPORT void extrude_faces(Manifold_ptr _m_ptr, int* faces, int no_faces, IntVector_ptr _fidx_ptr);

    DLLEXPORT void kill_face_loop(Manifold_ptr _m_ptr);

    DLLEXPORT void kill_degenerate_face_loops(Manifold_ptr _m_ptr, double thresh);

    DLLEXPORT void stable_marriage_registration(Manifold_ptr _m_ptr, Manifold_ptr _m_ref_ptr);
    
    DLLEXPORT MeshVec_ptr connected_components(Manifold_ptr _m_ptr);

    DLLEXPORT size_t mesh_vec_size(MeshVec_ptr _mv_ptr);

    DLLEXPORT Manifold_ptr mesh_vec_get(MeshVec_ptr _mv_ptr, size_t i);

    DLLEXPORT void mesh_vec_del(MeshVec_ptr _mv_ptr);

    DLLEXPORT int count_boundary_curves(Manifold_ptr _m_ptr);

    DLLEXPORT void sphere_delaunay(Manifold_ptr m_ptr, double* points, int num_points);

#ifdef __cplusplus
}
#endif

#endif /* hmesh_functions_hpp */
