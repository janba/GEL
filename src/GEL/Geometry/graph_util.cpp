//
//  graph_abstraction.cpp
//  MeshEditE
//
//  Created by Jakob Andreas Bærentzen on 30/04/2018.
//  Copyright © 2018 J. Andreas Bærentzen. All rights reserved.
//

#include <algorithm>
#include <chrono>
#include <cmath>
#include <future>
#include <thread>
#include <unordered_set>
#include <unordered_map>
#include <map>
#include <queue>
#include <vector>
#include <iostream>
#include <random>
#include <GEL/CGLA/CGLA.h>
#include <GEL/HMesh/RSRExperimental.h>
#include <GEL/HMesh/cleanup.h>
#include <GEL/HMesh/polygonize.h>
#include <GEL/Util/Grid2D.h>
#include <GEL/Util/AttribVec.h>
#include <GEL/Geometry/Graph.h>
#include <GEL/Geometry/build_bbtree.h>
#include <GEL/Geometry/KDTree.h>
#include <GEL/Geometry/GridAlgorithm.h>
#include <GEL/Geometry/bounding_sphere.h>
#include <GEL/Geometry/graph_util.h>

using namespace std;
using namespace CGLA;
using namespace Util;
using namespace HMesh;

namespace Geometry {
    using NodeID = AMGraph::NodeID;

    SkeletonPQElem::SkeletonPQElem(double _pri, AMGraph3D::NodeID _n0, AMGraph3D::NodeID _n1): pri(_pri), n0(_n0), n1(_n1) {}

    int test_intersection(const NodeSet& set1, const NodeSet& set2)
    {
        int matches = 0;
        for (auto& n: set1) {
            if (set2.contains(n)) {
                ++matches;
            }
        }
        return matches;
    }

    NodeSetUnordered neighbors(const AMGraph3D& g, const NodeSetUnordered& s) {
        NodeSetUnordered _nbors;
        for(auto n: s)
            for(auto m: g.neighbors(n))
                _nbors.insert(m);
        
        NodeSetUnordered nbors;
        for(auto n: _nbors)
            if (s.count(n) == 0)
                nbors.insert(n);
        
        return nbors;
    }

    NodeSet order(const NodeSetUnordered& s) {
        return NodeSet(s.begin(), s.end());
    }

    Vec3d node_set_barycenter(const AMGraph3D& g, const NodeSet& ns) {
        Vec3d b(0);
        for(auto n: ns)
            b += g.pos[n];
        return b/ns.size();
    }

    NodeSet nodeset_dilation(const AMGraph3D& g, const NodeSet& s,
                             const NodeSet& excl) {
        
        NodeSet out = s;
        for(auto n : s) {
            for(auto m: g.neighbors(n)) {
                if(excl.count(m)==0 && out.count(m)==0)
                    out.insert(m);
            }
        }
        return out;
    }

    std::vector<NodeSetUnordered> connected_components(const AMGraph& g,
                                                       const NodeSetUnordered& s) {
        NodeSetUnordered s_visited;
        vector<NodeSetUnordered> component_vec;
        for(auto nf0 : s) {
            if(s_visited.count(nf0)==0)
            {
                NodeQueue Q;
                Q.push(nf0);
                s_visited.insert(nf0);
                NodeSetUnordered component;
                while(!Q.empty())
                {
                    NodeID nf = Q.front();
                    Q.pop();
                    
                    bool in_s = s.count(nf)>0;
                    if(in_s)
                        component.insert(nf);
                    for(auto nnf: g.neighbors(nf)) {
                        if (s_visited.count(nnf)==0) {
                            if( s.count(nnf)>0 ) {
                                Q.push(nnf);
                                s_visited.insert(nnf);
                            }
                        }
                    }
                    
                }
                component_vec.push_back(component);
            }
        }
        return component_vec;
    }

    std::vector<NodeSetUnordered> front_components(const AMGraph3D &g, const NodeSetUnordered &s) {
        NodeSetUnordered s_visited;
        vector<NodeSetUnordered> components_front;
        NodeSetUnordered front_set; // Set of nodes that are a neighbour to a node in s.
        for (auto n0 : s) { // This ensures we that visit every component of s.
            if (s_visited.count(n0) == 0) { // n0 is a starting node in the component.
                // Run a BFS.
                NodeQueue Q;
                Q.push(n0);
                s_visited.insert(n0);
                while(!Q.empty()) {
                    NodeID n = Q.front();
                    Q.pop();
                    for (auto neighbour : g.neighbors(n)) {
                        if (s_visited.count(neighbour) == 0) {
                            s_visited.insert(neighbour);
                            if (s.count(neighbour) == 0) {
                                // Node is part of the front since it is not in s.
                                front_set.insert(neighbour);
                            } else {
                                Q.push(neighbour);
                            }
                        }
                    }
                }
            }
        }

        return connected_components(g, front_set);
    }

    void saturate_graph(AMGraph3D& g, int hops, double dist_frac, double rad) {
        using NodeMap = std::unordered_map<NodeID, pair<int, double>>;
        vector<pair<NodeID, NodeID>> node_pairs;
        for(NodeID n0: g.node_ids()) {
            queue<NodeID> Q;
            Q.push(n0);
            NodeMap node_map;
            node_map[n0] = make_pair(0, 0.0);
            
            while(!Q.empty()) {
                auto n = Q.front();
                auto [h_n, d_n] = node_map[n];
                Q.pop();
                for(auto m: g.neighbors(n)) {
                    double d_m = d_n + sqrt(g.sqr_dist(n, m));
                    if(node_map.count(m) == 0 || d_m < node_map[m].second) {
                        double d_n0_m = sqrt(g.sqr_dist(n0, m));
                        if (d_n0_m<dist_frac*d_m && d_n0_m < rad)
                            node_pairs.push_back(make_pair(n0, m));
                        if(h_n+1<hops)
                            Q.push(m);
                        node_map[m] = make_pair(h_n+1, d_m);
                    }
                }
            }
        }
        for (auto [n0, n1]: node_pairs)
            g.connect_nodes(n0, n1);
    }

    Vec3d geometric_median(const vector<Vec3d>& pts) {
        Vec3d y(0.0);
        for(const auto& p: pts)
            y += p;
        y /= pts.size();
        for(int _ = 0;_<100;++_) {
            Vec3d yp(0);
            double wsum = 0;
            for(const auto& p: pts) {
                double w = 1.0/length(p-y);
                yp += p*w;
                wsum += w;
            }
            yp /= wsum;
            double err = sqr_length(y-yp);
            y = yp;
            if(err<1e-10)
                break;
        }
        return y;
    }


    void smooth_graph(AMGraph3D& g, const int iter, const float alpha) {
        auto lsmooth = [](AMGraph3D& g, float _alpha)  {
            AttribVec<AMGraph::NodeID, Vec3d> new_pos(g.no_nodes(), Vec3d(0));
            AttribVec<AMGraph::NodeID, Vec3f> new_col(g.no_nodes(), Vec3f(0));
            for(auto n: g.node_ids()) {
                auto N = g.neighbors(n);
                if (N.size() > 0) {
                    double wsum = 0;
                    for(auto nn: N) {
                        double w = (g.node_color[nn][1]+0.001)/(g.node_color[n][1]+0.001);
                        new_pos[n] += w*g.pos[nn];
                        new_col[n] += w*g.node_color[nn];
                        wsum += w;
                    }
                    double alpha = N.size()==1 ? 0 : _alpha;
                    new_pos[n] = (alpha) * new_pos[n] / wsum + (1.0-alpha) * g.pos[n];
                    new_col[n] = (alpha) * new_col[n] / wsum + (1.0-alpha) * g.node_color[n];
                }
                else {
                    new_pos[n] = g.pos[n];
                    new_col[n] = g.node_color[n];
                }
            }
            return make_pair(new_pos, new_col);
        };
        
        for(int i = 0;i<iter;++i) {
            auto [npos, ncol] = lsmooth(g, alpha);
            g.pos = npos;
            g.node_color = ncol;
        }
    }

    int graph_edge_contract(AMGraph3D& g, double dist_thresh) {
        using NodeID = AMGraph::NodeID;
        auto priority = [&](NodeID a, NodeID b) { return -g.sqr_dist(a,b); };
        priority_queue<SkeletonPQElem> Q;
        
        int cntr, total_work = 0;
        do {
            Util::AttribVec<AMGraph::NodeID, int> touched(g.no_nodes(),0);
            cntr = 0;
            for(auto n0 : g.node_ids()) {
                for(auto n1: g.neighbors(n0)) {
                    double pri = priority(n0,n1);
                    if(pri>-sqr(dist_thresh))
                        Q.push(SkeletonPQElem(pri, n0, n1));
                }
            }
            
            while(!Q.empty()) { 
                auto skel_rec = Q.top();
                Q.pop();
                if(touched[skel_rec.n0]==0 && touched[skel_rec.n1]==0) {
                    auto e = g.find_edge(skel_rec.n0, skel_rec.n1);
                    if( e != AMGraph::InvalidEdgeID) {
                        g.merge_nodes(skel_rec.n0,skel_rec.n1, true);
                        touched[skel_rec.n0] = 1;
                        touched[skel_rec.n1] = 1;
                        ++cntr;
                    }
                }
            }
            total_work += cntr;
        } while(cntr);
        
        g.cleanup();
        return total_work;
    }

    namespace  {
    const Vec3f& get_color(int i)
    {
        static Vec3f ctable[100000];
        static bool was_here;
        gel_srand(0);
        if(!was_here)
        {
            was_here = true;
            ctable[0] = Vec3f(0);
            for(int j=1;j<100000;++j)
                ctable[j] = Vec3f(0.3)+0.7*normalize(Vec3f(gel_rand01(),gel_rand01(),gel_rand01()));
            ctable[3] = Vec3f(1,0,0);
            ctable[4] = Vec3f(0,1,0);
            ctable[5] = Vec3f(0,0,1);
            ctable[6] = Vec3f(1,0,1);
        }
        return ctable[i%100000];
    }
    }

    void color_graph_node_sets(AMGraph3D& g, const NodeSetVec& node_set_vec) {
        double w_max = 0;
        for(const auto& [w,ns]:node_set_vec)
            w_max = max(w,w_max);
        for(auto n : g.node_ids())
            g.node_color[n] = Vec3f(0.8);
        for(auto e : g.edge_ids())
            g.edge_color[e] = Vec3f(0.8);
        int cnt = 0;
        for(const auto& [w,ns]:node_set_vec) {
            Vec3f col  = sqr(get_color(cnt++));
            //        Vec3f col = Vec3f(w,0,1-w);// = GLGraphics::get_color(cnt);
            for(auto n: ns) {
                g.node_color[n] = col;
                for(auto m: ns)
                    if( n!= m) {
                        auto e = g.find_edge(n, m);
                        if (g.valid_edge_id(e))
                            g.edge_color[e] = col;
                    }
            }
        }
    }

    AttribVec<NodeID, double> leaf_distance(const AMGraph3D& g) {
        BreadthFirstSearch bfs(g);
        for(auto n: g.node_ids()) {
            if(g.neighbors(n).size()<=1)
                bfs.add_init_node(n,0);
        }
        while(bfs.Dijkstra_step());
        return bfs.dist;
    }


    AttribVecDouble smooth_dist(const AMGraph3D& g, const AttribVecDouble& _dist, int smooth_iter) {
        AttribVecDouble dist = _dist;
        AttribVecDouble dist_new = dist;
        double wgt = 0.4;
        for(int i=0;i<smooth_iter;++i) {
            for(auto n: g.node_ids()) {
                const auto& N =  g.neighbors(n);
                bool is_max=true;
                bool is_min=true;
                double d_nn_sum=0;
                for (auto nn: N){
                    if(dist[nn]<dist[n])
                        is_min=false;
                    else if(dist[nn]>dist[n])
                        is_max=false;
                    d_nn_sum += dist[nn];
                }
                if(!(is_max || is_min)) {
                    dist_new[n] *= (1.0-wgt);
                    dist_new[n] += d_nn_sum * wgt/N.size();
                }
            }
            dist=dist_new;
        }
        return dist;
    }


    AttribVecDouble projection(const AMGraph3D& g, const Vec3d& dir, int smooth_iter) {
        AttribVecDouble dist;
        for(auto n: g.node_ids()) {
            dist[n] = dot(dir, g.pos[n]);
        }
        return smooth_dist(g,dist,smooth_iter);
    }

    AttribVecDouble negate_dist(const AMGraph3D& g, const AttribVecDouble& dist_in) {
        AttribVecDouble dist_out;
        for(auto n: g.node_ids()) {
            dist_out[n] = -dist_in[n];
        }
        return dist_out;
    }


    void prune(Geometry::AMGraph3D& g) {
        vector<NodeID> garbage;
        for(auto n: g.node_ids()) {
            auto N = g.neighbors(n);
            if (N.size()==1)
            {
                auto m = N[0];
                auto M = g.neighbors(m);
                if(M.size()>2)
                    garbage.push_back(n);
            }
            if(N.size()==0)
                garbage.push_back(n);
        }
        for(auto n: garbage)
            g.remove_node(n);
        
        g = clean_graph(g);
    }

    AMGraph3D voxel_graph_from_mesh(Manifold& m, int res) {
        Vec3d p0,p7;
        bbox(m, p0, p7);
        Vec3d diag = p7-p0;
        double D = diag.min_coord();
        double l = diag.max_coord()/res;
        Vec3i dim = Vec3i(diag/l)+Vec3i(1);
        
        AMGraph3D g;
        OBBTree tree;
        build_OBBTree(m, tree);
        RGrid<NodeID> node_grid(dim,-1);
        for(Vec3i p: Range3D(dim))
        {
            Vec3d x = p0 + Vec3d(p)*l;
            double d = tree.compute_signed_distance(Vec3f(x));
            if(d<=0.0) {
                NodeID n =g.add_node(x);
                node_grid[p] = n;
                g.node_color[n] = Vec3f(-4.0*d/D,0,0);
            }
        }
        
        for(Vec3i p: Range3D(dim))
            if(node_grid[p] != -1)
                for(Vec3i nbor : Range3D(Vec3i(-1), Vec3i(2)))
                    if(nbor != Vec3i(0)) {
                        Vec3i pn = p + nbor;
                        if(node_grid.in_domain(pn) && node_grid[pn] != -1)
                            g.connect_nodes(node_grid[p], node_grid[pn]);
                    }
        return g;
    }


    pair<Vec3d, double> approximate_bounding_sphere(const AMGraph3D& g, const NodeSetUnordered& s) {
        vector<Vec3d> pts;
        if(s.empty())
            for(auto n: g.node_ids())
                pts.push_back(g.pos[n]);
        else
            for(auto n : s)
                pts.push_back(g.pos[n]);
        return approximate_bounding_sphere(pts);
    }



    template<typename IndexType, typename  FuncType>
    auto minimum(IndexType b, IndexType e, FuncType f)  {
        using ValueType = decltype(f(*b));
        IndexType min_idx = b;
        ValueType min_val = f(*b);
        for(IndexType i=++b; i != e; ++i) {
            ValueType val = f(*i);
            if (val < min_val) {
                min_val = val;
                min_idx = i;
            }
        }
        return make_pair(min_idx, min_val);
    }


    NodeSetVec k_means_node_clusters(AMGraph3D& g, int N, int MAX_ITER) {
        vector<NodeID> seeds(begin(g.node_ids()), end(g.node_ids()));
        srand(0);
        shuffle(begin(seeds), end(seeds), default_random_engine(rand()));
        seeds.resize(N);
        vector<Vec3d> seed_pos(N);
        for(int i=0;i<N;++i)
            seed_pos[i] = g.pos[seeds[i]];
        
        NodeSetVec clusters(N);
        for (int iter=0;iter<MAX_ITER;++iter) {
            KDTree<Vec3d, size_t> seed_tree;
            for(int i=0;i<N;++i)
                seed_tree.insert(seed_pos[i], i);
            seed_tree.build();
            clusters.clear();
            clusters.resize(N);
            for(auto n: g.node_ids())
            {
                double dist = DBL_MAX;
                Vec3d k;
                size_t idx;
                if(seed_tree.closest_point(g.pos[n], dist, k, idx))
                    clusters[idx].second.insert(n);
            }
            
            multimap<double, NodeID> raw_seeds;
            map<NodeID, Vec3d> cluster_center;
            for(auto [_, ns]: clusters) {
                auto nsc_vec = connected_components(g, ns);
                for(auto nsc: nsc_vec) {
                    Vec3d avg_pos = accumulate(begin(nsc), end(nsc), Vec3d(0.0), [&](const Vec3d& a, NodeID n){return a+g.pos[n];});
                    avg_pos /= nsc.size();
                    
                    size_t b_cnt = 0;
                    for(auto n: nsc)
                        for(auto m: g.neighbors(n))
                            if (nsc.count(m) == 0)
                                b_cnt += 1;
                    
                    auto [node_iter, min_dist] = minimum(begin(nsc), end(nsc), [&](NodeID n){return length(g.pos[n]-avg_pos);});
                    raw_seeds.insert(make_pair(b_cnt/double(nsc.size()), *node_iter));
                    cluster_center[*node_iter] = avg_pos;
                }
            }
            auto node_iter = raw_seeds.begin();
            for(int i=0;i<N;++i, ++node_iter) {
                NodeID n = node_iter->second;
                seeds[i] = n;
                seed_pos[i] = cluster_center[n];
            }
            
        }
        
        color_graph_node_sets(g, clusters);
        return clusters;
    }

    GraphDist::GraphDist(const AMGraph3D& g) {
        for(auto n : g.node_ids())
            if(g.in_use(n))
                for(auto m : g.neighbors(n))
                    if(n<m) {
                        Vec3d pn = g.pos[n];
                        Vec3d pm = g.pos[m];
                        Vec3d pc = (pn+pm)/2.0;
                        seg_tree.insert(pc, segments.size());
                        segments.push_back(LineSegment(pn,pm));
                        R = max(R, length(pc-pn));
                    }
        seg_tree.build();
    }

    double GraphDist::dist(const Vec3d& p) {
        double dist = 1e32;
        Vec3d k;
        size_t segment_idx;
        if(seg_tree.closest_point(p, dist, k, segment_idx)) {
            dist = sqrt(segments[segment_idx].sqr_distance(p).sqr_dist);
            dist += R;
            vector<Vec3d> keys;
            vector<size_t> vals;
            seg_tree.in_sphere(p, dist, keys, vals);
            for (size_t idx: vals)
                dist = min(dist, sqrt(segments[idx].sqr_distance(p).sqr_dist));
        }
        return dist;
    }

    pair<double,double> graph_H_dist(const Geometry::AMGraph3D& g0, const Geometry::AMGraph3D& g, size_t samples) {
        
        GraphDist gd0(g0);
        
        double total_length = 0;
        for(auto n : g.node_ids())
            for(auto m : g.neighbors(n))
                if(g.valid_node_id(n) && g.valid_node_id(m) && n<m) {
                    total_length += length(g.pos[m]-g.pos[n]);
                }
        int cnt = 0;
        double avg_dist = 0;
        double max_dist = 0.0;
        srand(0);
        for(auto n : g.node_ids())
            for(auto m : g.neighbors(n))
                if(g.valid_node_id(n) && g.valid_node_id(m) && n<m) {
                    double l = length(g.pos[m]-g.pos[n]);
                    int samples_per_edge = samples*(l/total_length) + 0.5;
                    for (int s = 0; s < samples_per_edge; ++s) {
                        double r = rand()/double(RAND_MAX);
                        Vec3d p = r * g.pos[m] + (1.0-r) * g.pos[n];
                        double d = gd0.dist(p);
                        avg_dist += d;
                        max_dist = max(max_dist,d);
                        cnt += 1;
                    }
                }
        avg_dist /= cnt;
        return make_pair(avg_dist, max_dist);
        
    }



using DistAttribVec = Util::AttribVec<AMGraph::NodeID, double>;

vector<Vec3d> subtree_points(const AMGraph3D& g, NodeID _n, NodeID _p, const DistAttribVec& dist) {
    queue<NodeID> Q;
    Q.push(_n);
    vector<Vec3d> pts;
    while(!Q.empty()) {
        auto n = Q.front();
        Q.pop();
        auto nbors = g.neighbors(n);
        int parent_count = 0;
        if (nbors.size() > 1)
            for (auto nn: nbors) {
                if(dist[nn]>dist[n])
                    Q.push(nn);
                else ++parent_count;
            }
        // If a node has more than one parent then we have a loop in the graph,
        // and we return immediately. This is to avoid that the subtrees for two
        // outgoing edges are identical.
        if (parent_count>1)
            return pts;
        pts.push_back(g.pos[n]);
    }
    return pts;
}

double node_symmetry(const AMGraph3D& g,  NodeID n0, int i, int j) {
    Vec3d p0 = g.pos[n0];
    auto N = g.neighbors(n0);

    double sym_score = 1.0;
    vector<Vec3d> pts(N.size());
    for (int k = 0; k < N.size(); ++k)
        pts[k] = normalize(g.pos[N[k]] - p0);

    Vec3d sym_axis = normalize(pts[i] - pts[j]);
    for (int a = 0; a < N.size(); ++a)
        if (a != i && a != j)
        {
            Vec3d a_sym = pts[a] - 2.0 * sym_axis * dot(pts[a], sym_axis);
            double a_sym_score = 0.0;
            for (int b = a; b < N.size(); ++b)
                if (b != i && b != j)
                {
                    double ab_sym_score = max(0.0, dot(a_sym, pts[b]));
                    a_sym_score = max(a_sym_score, ab_sym_score);
                }
            sym_score *= a_sym_score;
        }
    return sqr(sym_score);
}

std::vector<std::pair<int,int>>  symmetry_pairs(const AMGraph3D& g, NodeID n, double threshold, bool local_only) {
    const int N_iter = 10; // Maybe excessive, but this is a relatively cheap step
    double ael = g.average_edge_length();
    auto average_vector = [](const vector<Vec3d> &pt_vec)
    {
        Vec3d avg(0);
        for (const auto &p : pt_vec)
            avg += p;
        return avg / pt_vec.size();
    };

    // We run Dijkstra on the graph to be able to detect loops
    BreadthFirstSearch bfs(g);
    bfs.add_init_node(n);
    while(bfs.Dijkstra_step());
    
    // For every outgoing edge, we create a vector of the vertices
    // in the corresponding subtree.
    vector<vector<Vec3d>> pt_vecs;
    vector<NodeID> nbors = g.neighbors(n);
    for (auto nn: nbors)
        pt_vecs.push_back(subtree_points(g, nn, n, bfs.dist));
   
    // This lambda computes the symmetry score for edge i<->j
    // The score is roughly the registration error between the two.
    auto symmetry_score = [&](int i, int j) {
        Vec3d bary_i = average_vector(pt_vecs[i]);
        Vec3d bary_j = average_vector(pt_vecs[j]);
        auto [c, rad] = approximate_bounding_sphere(pt_vecs[i]);

        KDTree<Vec3d, int> tree_i;
        for (int idx=0; idx<pt_vecs[i].size(); ++idx)
            tree_i.insert(pt_vecs[i][idx], idx);
        tree_i.build();
        
        // Initialize the axis of symmetry to the vector
        // between barycenters.
        Vec3d axis = normalize(bary_j - bary_i);
        double err = 0;
        for(int iter=0;iter<N_iter;++iter) {
            err = 0;
            Vec3d match_vec(0);
            for(const auto& p: pt_vecs[j]) {
                Vec3d v = p-bary_j;
                Vec3d pp = v - 2 * dot(v, axis) * axis + bary_i;
                double dist = DBL_MAX;
                Vec3d k;
                int val;
                if (tree_i.closest_point(pp, dist, k, val)) {
                    err += length(k-pp);
                    match_vec += p-k;
                }
            }
            err /= pt_vecs[j].size();
            // New axis is normalized match vectors
            axis = normalize(match_vec);
        }
        return (1-err/max(ael,rad)) * node_symmetry(g, n, i, j);
    };

    // Finally, we compute the symmetry scores and keep only the best non-conflicting
    // pairs. Two pairs are in conflict if the same edge belongs to both pair.
    vector<tuple<double, int, int>> sym_scores;
    for (int i=0; i<nbors.size(); ++i)
        for (int j=i+1; j<nbors.size(); ++j)
            //if (pt_vecs[i].size()>1 && pt_vecs[j].size()>1)
             {       
                 double sscore = 0;
                 if (local_only)
                     sscore = min(node_symmetry(g,n,i, j), node_symmetry(g,n,j, i));
                 else
                     sscore = min(symmetry_score(i, j), symmetry_score(j, i));
                if (sscore > threshold)
                    sym_scores.push_back(make_tuple(-sscore, i, j));
            }
    std::vector<std::pair<int,int>> npv;
    vector<int> touched(nbors.size(), 0);
    sort(sym_scores.begin(), sym_scores.end());
    for(auto [s,i,j]: sym_scores) {
        //if(touched[i]==0 && touched[j]==0) 
        {
            touched[i] = 1;
            touched[j] = 1;
            npv.push_back(make_pair(i,j));
        }
    }
    return npv;
}

namespace {

double median_value(std::vector<double> values)
{
    if (values.empty())
        return 0.0;
    const size_t mid = values.size() / 2;
    std::nth_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(mid), values.end());
    if (values.size() % 2 == 1)
        return values[mid];
    const double upper = values[mid];
    const double lower = *std::max_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(mid));
    return 0.5 * (lower + upper);
}

}

GraphEdgeWeights tunnel_weight_graph(const AMGraph3D& g, const std::vector<Vec3d>& normals)
{
    GraphEdgeWeights result;
    result.length.assign(g.no_edges(), 0.0);
    std::vector<double> alignments;
    alignments.reserve(g.no_edges());

    for (AMGraph::NodeID a: g.node_ids()) {
        for (const auto& entry: g.edges(a)) {
            const AMGraph::NodeID b = entry.first;
            const AMGraph::EdgeID edge = entry.second;
            if (a >= b || edge >= result.length.size())
                continue;
            const Vec3d segment = g.pos[b] - g.pos[a];
            const double length = CGLA::length(segment);
            double alignment = 0.0;
            if (length > 1e-12) {
                const Vec3d unit = segment / length;
                const Vec3d n0 = a < normals.size() ? normals[a] : Vec3d(0);
                const Vec3d n1 = b < normals.size() ? normals[b] : Vec3d(0);
                alignment = std::abs(dot(unit, n0)) + std::abs(dot(unit, n1));
            }
            result.length[edge] = length * (1.0 + alignment);
            alignments.push_back(alignment);
        }
    }

    if (!alignments.empty()) {
        result.weight_min = *std::min_element(alignments.begin(), alignments.end());
        result.weight_max = *std::max_element(alignments.begin(), alignments.end());
        result.weight_median = median_value(alignments);
    }
    return result;
}

SpanningForest spanning_forest(const AMGraph3D& g, bool tunnel)
{
    using clock = std::chrono::steady_clock;
    const auto seconds_since = [](clock::time_point start) {
        return std::chrono::duration<double>(clock::now() - start).count();
    };

    SpanningForest result;
    if (tunnel && g.no_nodes() > 0) {
        std::vector<Vec3d> points(g.no_nodes());
        bool finite = true;
        for (auto node: g.node_ids()) {
            points[node] = g.pos[node];
            finite = finite && std::isfinite(points[node][0]) && std::isfinite(points[node][1])
                && std::isfinite(points[node][2]);
        }
        if (finite) {
            const auto normal_start = clock::now();
            RSR::RSROpts opts;
            opts.dist = RSR::Distance::Euclidean;
            std::vector<Vec3d> normals;
            RSR::point_cloud_normals(points, opts, normals, RSR::NormalOrientation::None);
            result.normal_seconds = seconds_since(normal_start);

            const auto forest_start = clock::now();
            const GraphEdgeWeights weights = tunnel_weight_graph(g, normals);
            result.graph = minimum_spanning_forest(g, weights.length);
            result.forest_seconds = seconds_since(forest_start);
            result.weight_min = weights.weight_min;
            result.weight_median = weights.weight_median;
            result.weight_max = weights.weight_max;
            return result;
        }
    }
    const auto forest_start = clock::now();
    result.graph = minimum_spanning_forest(g);
    result.forest_seconds = seconds_since(forest_start);
    return result;
}

namespace {

double node_radius(const AMGraph3D& g, const AttribVecDouble& radii, NodeID n)
{
    if (radii.size() == 0)
        return g.node_color[n][1];
    return radii[n];
}

double smooth_step(double tmin, double tmax, double _t) {
    double t = (_t - tmin) / (tmax - tmin);
    t = min(1.0, max(0.0, t));
    return 3 * t * t - 2 * t * t * t;
}

}

void graph_to_mesh_iso(const AMGraph3D& g, Manifold& m, size_t grid_res, float fudge, float tau,
                       const AttribVecDouble& radii) {

    double rad_max = 0.0;
    Vec3d pmin(1e32), pmax(-1e32);
    for(auto n: g.node_ids())
        if(g.valid_node_id(n)) {
            Vec3d p = g.pos[n];
            double r = node_radius(g, radii, n);
            rad_max = max(r, rad_max);
            if(!std::isnan(p[0])) {
                pmin = v_min(p, pmin);
                pmax = v_max(p, pmax);
            }
        }
    rad_max += fudge;
    pmax += Vec3d(rad_max);
    pmin -= Vec3d(rad_max);
    Vec3d ratios = pmax-pmin;
    double long_side = ratios.max_coord();
    ratios /= long_side;
    Vec3i dim = Vec3i(double(grid_res)*ratios);
    RGrid<float> grid(dim,1e32);
    XForm xform(pmin, pmax, dim, 0.05);

    for(auto n : g.node_ids()) if (g.in_use(n)) {
        for(auto nb : g.neighbors(n))
            if(n<nb) {
                LineSegment ls(g.pos[n], g.pos[nb]);
                float rad_n = node_radius(g, radii, n) + fudge;
                float rad_m = node_radius(g, radii, nb) + fudge;
                float rad_upper = 1.5*max(rad_n,rad_m);
                Vec3d bbmin = v_min(g.pos[n],g.pos[nb])-Vec3d(rad_upper);
                Vec3d bbmax = v_max(g.pos[n],g.pos[nb])+Vec3d(rad_upper);
                Vec3i bbmin_i = v_min(dim - Vec3i(1), v_max(Vec3i(0), Vec3i(xform.apply(bbmin))));
                Vec3i bbmax_i = v_min(dim - Vec3i(1), v_max(Vec3i(0), Vec3i(xform.apply(bbmax))));

                for(Vec3i pi: Range3D(bbmin_i,bbmax_i))  {
                    Vec3d p = xform.inverse(Vec3d(pi));
                    auto lp = ls.sqr_distance(p);
                    auto t = smooth_step(0.0, 1.0, lp.t);
                    float rad = rad_n * (1.0 - t) + rad_m * t;
                    grid[pi] = min(grid[pi],float(sqrt(lp.sqr_dist)-rad));
                }
            }
    }

    cout << "Done!" << endl;
    cout << "Meshing ..." << endl;
    cout << grid.get_dims() << endl;
    m = volume_polygonize(xform, grid, tau, true, false, true);
    cout << "Done!" << endl;
}

void graph_to_mesh_cyl(const AMGraph3D& g, HMesh::Manifold& m, float fudge,
                       const AttribVecDouble& radii, int sides) {
    m.clear();
    if (sides < 3)
        return;
    for(auto n: g.node_ids())
        for(auto nn: g.neighbors(n))
            if(n<nn)
            {
                Vec3d p_n = g.pos[n];
                double w0 = node_radius(g, radii, n) + fudge;
                double w1 = node_radius(g, radii, nn) + fudge;
                Vec3d edge_vec = (g.pos[nn] - g.pos[n]);
                Vec3d X,Y;
                orthogonal(normalize(edge_vec), X, Y);
                double len = length(edge_vec);
                Mat3x3d M = transpose(Mat3x3d(X,Y,normalize(edge_vec)));
                const int N = sides;
                double d_alpha = 2.0*M_PI/N;
                for(int i=0;i<N;++i)
                {
                    float alpha = i * d_alpha;
                    Vec3d p0 = M * Vec3d(w0*cos(alpha), w0*sin(alpha), 0) + p_n;
                    Vec3d p1 = M * Vec3d(w1*cos(alpha), w1*sin(alpha), len) + p_n;
                    Vec3d p2 = M * Vec3d(w0*cos(alpha+d_alpha), w0*sin(alpha+d_alpha), 0) + p_n;
                    Vec3d p3 = M * Vec3d(w1*cos(alpha+d_alpha), w1*sin(alpha+d_alpha), len) + p_n;
                    m.add_face({p0,p2,p3,p1});
                }
            }
    stitch_mesh(m, 1e-7);
}

//void all_symmetry_pairs(AMGraph3D& g, double threshold) {
//    for (auto n: g.node_ids()) {
//        auto N = g.neighbors(n);
//        if(N.size()>2) {
//            auto npairs = symmetry_pairs(g, n, threshold);
//            auto [a,b] = npairs[0];
//            auto na = N[a];
//            auto nb = N[b];
//            g.edge_color[g.find_edge(n, na)] = Vec3f(1,0,0);
//            g.edge_color[g.find_edge(n, nb)] = Vec3f(1,0,0);
//        }
//    }
//    
//}


}
