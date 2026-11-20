//
//  graph_io.cpp
//  MeshEditE
//
//  Created by Andreas Bærentzen on 25/01/2020.
//  Copyright © 2020 J. Andreas Bærentzen. All rights reserved.
//

#include <sstream>
#include <fstream>
#include <iostream>

#include <GEL/CGLA/CGLA.h>
#include <GEL/Geometry/KDTree.h>
#include <GEL/Geometry/Graph.h>
#include <GEL/Geometry/graph_io.h>
#include <GEL/Geometry/rply.h>

using namespace CGLA;
using namespace std;

namespace Geometry {
    using NodeID = AMGraph::NodeID;
    using NodeSet = AMGraph::NodeSet;

    AMGraph3D graph_load(const string& file_name) {
        ifstream ifs(file_name);
        AMGraph3D g;
        while(ifs) {
            string str;
            getline(ifs, str);
            istringstream istr(str);
            char c;
            if(str[0] == 'n') {
                double x,y,z;
                istr >> c >> x >> y >> z;
                NodeID n = g.add_node(Vec3d(x,y,z));
                if(double r; istr >> r)
                    g.node_color[n][1] = r;
            }
            else if(str[0] == 'c') {
                int n0, n1;
                istr >> c >> n0 >> n1;
                g.connect_nodes(n0, n1);
            }
        }
        return g;
    }

    bool graph_save(const string& file_name, const Geometry::AMGraph3D& g) {
        ofstream ofs(file_name);
        
        if(ofs) {
            for(auto n: g.node_ids())
                ofs << "n " << g.pos[n][0] << " " << g.pos[n][1] << " "<< g.pos[n][2] << " "<< endl;
            
            for(auto n: g.node_ids())
                for(auto m: g.neighbors(n))
                    if (n < m)
                        ofs << "c " << n << " " << m << endl;
            return true;
        }
        return false;
    }

    AMGraph3D graph_from_points(const string& file_name, double rad, int N_closest)
    {
        AMGraph3D g;
        srand(0);
        ifstream f(file_name.c_str());
        string str;
        getline(f, str);
        getline(f, str);

    //    ofstream ptsout("/Users/andreas/3DModels/TreeScan/wto.txt");
        while(f) {
            string str;
            getline(f, str);
            istringstream istr(str);
            double x,y,z;
            istr >> x >> y >> z;
            if(1) {
                Vec3d p = Vec3d(x,y,z);
                if(!std::isnan(p[0])) {
                    g.add_node(p);
                }
                else
                    cout << "nan node not inserted in graph: "  << endl;
            }
        }
        
        KDTree<Vec3d, AMGraph3D::NodeID> tree;
        for(auto n : g.node_ids()) {
            Vec3d p = g.pos[n];
            if(std::isnan(p[0]))
                cout << "nan node inserted in tree: " << n << endl;
            tree.insert(g.pos[n], n);
        }
        
        tree.build();
        cout << "Connecting nodes ..." << endl;
        for(auto n : g.node_ids())
        {
            auto nbors = tree.m_closest(N_closest, g.pos[n], rad);
            for(const auto& nn: nbors)
                if(nn.v != n)
                    g.connect_nodes(n, nn.v);
        }
        
//        int cnt = 0;
//        cout << "Disconnecting nodes ..." << endl;
//        for(auto n : g.node_ids())
//        {
//            auto nbors = tree.m_closest(N_closest, g.pos[n], rad);
//            if(nbors.size()<5) {
//                g.remove_node(n);
//                cnt++;
//            }
//    //        else
//    //        {
//    //            Vec3d c = g.pos[n];
//    //            vector<Vec3d> pts;
//    //            for(const auto& nn: nbors)
//    //                if(nn.v != n) {
//    //                    Vec3d p = g.pos[nn.v];
//    //                    if(std::isnan(p[0])) {
//    //                        cout << "--- Nan: " << endl;
//    //                        cout << nn.k << " " << nn.v << " " << nn.d << " " << g.pos[n] << endl;
//    //                    }
//    //                    else
//    //                        pts.push_back(p);
//    //                }
//    //            Mat3x3d Cov, Q, L;
//    //            auto mean = covariance(pts, Cov);
//    //            int no_eig_sols = power_eigensolution(Cov, Q, L);
//    //
//    //            if(no_eig_sols==0) {
//    //                g.remove_node(n);
//    //                continue;
//    //            }
//    //            else if (no_eig_sols==1) {
//    //                orthogonal(Q[0], Q[1], Q[2]);
//    //            }
//    //            else if (no_eig_sols==2) {
//    //                Q[2] = normalize(cross(Q[0], Q[1]));
//    //            }
//    //
//    //            Vec3d l(L[0][0], L[1][1], L[2][2]);
//    //            l += Vec3d(0.1);
//    //            l /= l.max_coord();
//    //            for(const auto& nn: nbors) {
//    //                Vec3d v = (g.pos[nn.v]-mean);
//    //                if (adjust) {
//    //                    v = Q * v;
//    //                    v /= l;
//    //                }
//    //                if(length(v)>rad) {
//    //                    auto N = g.neighbors(n);
//    //                    if(find(begin(N),end(N),nn.v) != end(N)) {
//    //                        g.disconnect_nodes(n, nn.v);
//    //                        ++cnt;
//    //                    }
//    //                }
//    //            }
//    //        }
//        }
//        
//        cout << "disconnected " << cnt << endl;
        
        g = clean_graph(g);
        
        return g;
    }


    bool graph_save_ply(const std::string& fn, const AMGraph3D& g) {
        ofstream ofs(fn.c_str());
        if (ofs) {
            auto N = g.no_nodes();
            ofs << "ply" << endl;
            ofs << "format ascii 1.0" << endl;
            ofs << "comment this is a simple file" << endl;
            ofs << "element vertex " << N << endl;
            ofs << "property float x" << endl;
            ofs << "property float y" << endl;
            ofs << "property float z" << endl;
            ofs << "element face 0" << endl;
            ofs << "property list uchar int vertex_indices" << endl;
            ofs << "end_header" << endl;
            for(auto i: g.node_ids())
                ofs << g.pos[i][0] << " " << g.pos[i][1] << " " << g.pos[i][2] << endl;
            return true;
        }
        return false;
    }


namespace
{
    AMGraph3D *graph;

    int vertex_cb(p_ply_argument argument) {
        static int idx=0;
        static Vec3d p;
        int eol;
        ply_get_argument_user_data(argument, NULL, &eol);
        if(idx<3)
            p[idx] = ply_get_argument_value(argument);
        ++idx;
        if (eol)
        {
            graph->add_node(p);
            idx=0;
        }
        return 1;
    }

    int edge_cb(p_ply_argument argument) {
        static NodeID vertex1;
        int eol;
        ply_get_argument_user_data(argument, NULL, &eol);
        if (eol==0)
            vertex1 = NodeID(ply_get_argument_value(argument));
        else {
            NodeID vertex2 = NodeID(ply_get_argument_value(argument));
            graph->connect_nodes(vertex1, vertex2);
        }
        return 1;
    }
}

bool ply_load(const std::string& fn, AMGraph3D& _graph)
{
    graph = &_graph;
    graph->clear();
    p_ply ply = ply_open(fn.c_str(), NULL);
    if (!ply) return false;
    if (!ply_read_header(ply)) return false;
    ply_set_read_cb(ply, "vertex", "x", vertex_cb, NULL, 0);
    ply_set_read_cb(ply, "vertex", "y", vertex_cb, NULL, 0);
    ply_set_read_cb(ply, "vertex", "z", vertex_cb, NULL, 1);
    ply_set_read_cb(ply, "edge", "vertex1", edge_cb, NULL, 0);
    ply_set_read_cb(ply, "edge", "vertex2", edge_cb, NULL, 1);
    ply_read(ply);
    ply_close(ply);
    return true;
}
}


