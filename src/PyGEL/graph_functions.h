//
//  graph_functions.hpp
//  PyGEL
//
//  Created by Andreas Bærentzen on 16/11/2020.
//  Copyright © 2020 Jakob Andreas Bærentzen. All rights reserved.
//

#ifndef graph_functions_hpp
#define graph_functions_hpp

#include "IntVector.h"

#if defined(__APPLE__) || defined(__linux__)
#define DLLEXPORT __attribute__ ((visibility ("default")))
#else
#define DLLEXPORT __declspec(dllexport)
#endif

typedef char* Graph_ptr;
typedef char* Manifold_ptr;

#ifdef __cplusplus
extern "C" {
#endif

DLLEXPORT void graph_from_mesh(Manifold_ptr m_ptr, Graph_ptr g_ptr);

DLLEXPORT bool graph_load(Graph_ptr g_ptr, const char* file_name);
DLLEXPORT bool graph_save(Graph_ptr g_ptr, const char* file_name);

/// `n_radii == 0` (or a null `radii`) keeps the legacy green-channel radii.
/// `sides` is the number of quads around each edge; values below 3 yield an empty mesh.
DLLEXPORT void graph_to_mesh_cyl(Graph_ptr g_ptr, Manifold_ptr m_ptr, float fudge, const double* radii, size_t n_radii, int sides);
/// `n_radii == 0` (or a null `radii`) keeps the legacy green-channel radii.
DLLEXPORT void graph_to_mesh_iso(Graph_ptr _g_ptr, Manifold_ptr _m_ptr, float fudge, size_t grid_res, const double* radii, size_t n_radii);

DLLEXPORT void graph_smooth(Graph_ptr g_ptr, const int iter, const float alpha);
DLLEXPORT int graph_edge_contract(Graph_ptr g_ptr, double dist_thresh);
DLLEXPORT void graph_prune(Graph_ptr g_ptr);
DLLEXPORT void graph_saturate(Graph_ptr _g_ptr, int hops, double dist_frac, double rad);

DLLEXPORT void graph_LS_skeleton(Graph_ptr g_ptr, Graph_ptr skel_ptr, IntVector_ptr map_ptr, bool sampling=false);
DLLEXPORT void graph_MSLS_skeleton(Graph_ptr g_ptr, Graph_ptr skel_ptr, IntVector_ptr map_ptr, int grow_thresh=64);
DLLEXPORT void graph_front_skeleton(Graph_ptr g_ptr, Graph_ptr skel_ptr, IntVector_ptr map_ptr, int N_col, double* colors, int intervals);
DLLEXPORT void graph_combined_skeleton(Graph_ptr g_ptr, Graph_ptr skel_ptr, IntVector_ptr map_ptr, int N_col, double* colors, int intervals);

DLLEXPORT void graph_minimum_spanning_tree(Graph_ptr g_ptr, Graph_ptr mst_ptr, int root);
/// Forest of every component. `tunnel` selects tunnel-weighted length.
/// `stats`, when not null, receives five values: minimum, median, and maximum
/// unit-edge alignment, then the seconds spent estimating normals and the
/// seconds spent weighting edges and building the forest. The alignments are
/// 0 when `tunnel` is 0. The normal time is negative when normals were not estimated.
DLLEXPORT void graph_minimum_spanning_forest(Graph_ptr g_ptr, Graph_ptr forest_ptr, int tunnel, double* stats);
DLLEXPORT void graph_close_chordless_cycles(Graph_ptr g_ptr, int root, int hops, double rad);
DLLEXPORT void graph_delaunay_edges(Graph_ptr g_ptr, const double* points, int count, double radius);
DLLEXPORT void graph_gabriel_edges(Graph_ptr g_ptr, const double* points, int count, double radius);



#ifdef __cplusplus
}
#endif

#endif /* graph_functions_hpp */
