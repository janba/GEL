//
//  graph_io.hpp
//  MeshEditE
//
//  Created by Andreas Bærentzen on 25/01/2020.
//  Copyright © 2020 J. Andreas Bærentzen. All rights reserved.
//

#ifndef graph_io_hpp
#define graph_io_hpp

#include <string>
#include <GEL/Geometry/Graph.h>

namespace  Geometry {

    /**
     @brief Load a graph from a file.
     @param file_name
     
     Graphs are assumed to be stored in a simple format where:
     - each vertex (aka node) is stored on a single line starting with the character 'n' followed
     by three decimal numbers that together give the 3D spatial coordinates of the node.
     - each edge (aka connection) is stored on a line starting with the character 'c' followed by
     two numbers which are interpreted as the indices of the nodes connected by the edge.
     node numbers are assumed to start from 0.
     */
    AMGraph3D graph_load(const std::string& file_name);

    /**
     @brief Save a graph to a file.
     @param file_name
     
     The graphs are saved to the same format as described above for the graph_load function.
     */
    bool graph_save(const std::string& file_name, const AMGraph3D& g);

    /**
     @brief Load a point set from a file and convert to a graph.
     @param file_name
     @param rad the radius within which we connect two points with an edge
     @param N_closest the maximum number of points which we connect to.

     The points are assumed to be stored in a  very simple text format where each
     point is stored as three numbers on a separate line.*/
    AMGraph3D graph_from_points(const std::string& file_name, double rad, int N_closest);

    /** Save a graph in the ply format. This simplistic ply saver actually does not output the mesh connectivity but just
     the point cloud. The raison d'etre is that some codes for skeletonization of point clouds take ply files as input, so we
     need it for comparison. */
    bool graph_save_ply(const std::string& fn, const AMGraph3D& g);

    /** Load the graph from a PLY file - assuming the edges are explcitly encoded!*/
    bool ply_load(const std::string& fn, AMGraph3D& _graph);


}
#endif /* graph_io_hpp */
