""" The hmesh module provides an halfedge based mesh representation. 
In addition this module contains a variety of functions for mesh manipulation and inspection.
Specifcally, the module contains functions for mesh simplification, smoothing, subdivision, 
and editing of vertices, faces, and edges. The volumetric_isocontour function allows us to 
create a polygonal mesh from volumetric data by isocontouring. The skeleton_to_feq function 
allows us to turn a skeleton graph into a Face Extrusion Quad Mesh.
"""

__all__ = [
    'Manifold', 'MeshDistance', 'valid', 'closed', 'area', 'volume', 'bbox', 'bsphere', 'stitch',
    'obj_save', 'off_save', 'x3d_save', 'obj_load', 'off_load', 'ply_load', 'x3d_load', 'load', 'save',
    'remove_caps', 'remove_needles', 'close_holes', 'flip_orientation', 'merge_coincident_boundary_vertices',
    'minimize_curvature', 'minimize_dihedral_angle', 'maximize_min_angle', 'optimize_valency',
    'randomize_mesh', 'quadric_simplify', 'average_edge_length', 'median_edge_length', 'refine_edges',
    'cc_split', 'loop_split', 'root3_subdivide', 'rootCC_subdivide', 'butterfly_subdivide', 'cc_smooth',
    'cc_subdivide', 'loop_subdivide', 'volume_preserving_cc_smooth', 'regularize_quads', 'loop_smooth',
    'taubin_smooth', 'laplacian_smooth', 'anisotropic_smooth', 'volumetric_isocontour', 'triangulate',
    'extrude_faces', 'kill_face_loop', 'kill_degenerate_face_loops', 'graph_to_feq', 'skeleton_to_feq',
    'graph_to_cylinders', 'graph_to_isosurface', 'fit_mesh_to_ref', 'rsr_normals', 'rsr_orientation_tree', 'rsr_orientation_mst', 'lrsr_recon', 'ggsr_recon', 'rsr_recon', 'hrsr_recon', 'hrsr_recon_graph', 'connected_components',
    'count_boundary_curves', 'analyze_topology', 'sphere_delaunay'
]

import ctypes as ct
import numpy as np
from numpy import ndarray
from numpy.typing import ArrayLike
from typing import List, Dict, Any, Self
from pygel3d import lib_py_gel, IntVector
from pygel3d.graph import Graph
from scipy.sparse import csc_matrix, vstack
from scipy.sparse.linalg import lsqr
from scipy.spatial import KDTree

def _n_vec3(arr: ndarray) -> int:
    """Number of 3D points in a (N,3) or flat 3N array."""
    if arr.ndim >= 2:
        return int(arr.shape[0])
    return int(arr.size // 3)

def _as_vec3_f(arr: ArrayLike | None) -> tuple[ndarray, int]:
    """Fortran (N,3) array of points, or an empty 2D array if arr is missing.

    ctypes requires ndim==2 even when there are no normals, so None and []
    both become a (0, 3) placeholder.
    """
    if arr is None:
        return np.zeros((0, 3), dtype=ct.c_double, order='F'), 0
    a = np.asarray(arr, dtype=ct.c_double)
    if a.size == 0:
        return np.zeros((0, 3), dtype=ct.c_double, order='F'), 0
    n = _n_vec3(a)
    return np.asfortranarray(np.reshape(a, (n, 3)), dtype=ct.c_double), n

class Manifold:
    """ The Manifold class represents a halfedge based mesh. It is maybe a bit grand to call
    a mesh class Manifold, but meshes based on the halfedge representation are manifold (if we
    ignore a few corner cases) unlike some other representations. This class contains a number of
    methods for mesh manipulation and inspection. Note also that numerous further functions are
    available to manipulate meshes stored as Manifolds.

    Many of the functions below accept arguments called hid, fid, or vid. These are simply indices
    of halfedges, faces and vertices, respectively: integer numbers that identify the corresponding
    mesh element. Using a plain integer to identify a mesh entity means that, for instance, a
    vertex index can also be used as an index into, say, a NumPy array without any conversion.
    """
    def __init__(self, orig: Self | ct.c_void_p | None = None):
        """ Construct a Manifold object. If orig is None, a new empty Manifold is created. If
        orig is a Manifold, a copy of it is created. If orig is a c_void_p, it is assumed to be
        a pointer to a Manifold object created in C++. In this case, the object is not copied,
        but the pointer is used directly. If orig is anything else, a TypeError is raised.
        """
        if orig == None:
            self.obj = lib_py_gel.Manifold_new()
        elif isinstance(orig, Manifold):
            self.obj = lib_py_gel.Manifold_copy(orig.obj)
        elif isinstance(orig, ct.c_void_p):
            self.obj = orig
        else:
            raise TypeError(f"Manifold constructor takes either a Manifold or a c_void_p as argument, not {type(orig)}")
        
    @classmethod
    def from_triangles(cls, vertices: ArrayLike, faces: ArrayLike) -> Self:
        """ Given a list of vertices and triangles (faces), this function produces
        a Manifold mesh."""
        m = cls()
        vertices = np.asarray(vertices,dtype=np.float64, order='C')
        faces = np.asarray(faces,dtype=ct.c_int, order='C')
        m.obj = lib_py_gel.Manifold_from_triangles(_n_vec3(vertices), _n_vec3(faces), vertices, faces)
        return m
    @classmethod
    def from_points(cls, pts: ArrayLike, xaxis: ArrayLike = np.array([1,0,0]), yaxis: ArrayLike = np.array([0,1,0])) -> Self:
        """ This function computes the Delaunay triangulation of pts. You need
        to specify xaxis and yaxis if they are not canonical. The function returns
        a Manifold with the resulting triangles. Clearly, this function will
        give surprising results if the surface represented by the points is not
        well represented as a 2.5D surface, aka a height field. """
        m = cls()
        pts = np.asarray(pts,dtype=np.float64, order='C')
        if pts.size % 3 != 0:
            raise ValueError("from_points: pts must be a flat array with length a multiple of 3")
        xaxis = np.asarray(xaxis,dtype=np.float64, order='C')
        if xaxis.size != 3:
            raise ValueError("from_points: xaxis must be a 3D vector")
        yaxis = np.asarray(yaxis,dtype=np.float64, order='C')
        if yaxis.size != 3:
            raise ValueError("from_points: yaxis must be a 3D vector")
        m.obj = lib_py_gel.Manifold_from_points(_n_vec3(pts), pts, xaxis, yaxis)
        return m
    def __del__(self):
        lib_py_gel.Manifold_delete(self.obj)
    def merge_with(self, other: Self):
        """ Merge this Manifold with another one given as the argument. This function
        does not return anything. It simply combines the two meshes in the Manifold on which
        the method is called. """
        lib_py_gel.Manifold_merge(self.obj, other.obj)
    def add_face(self, pts: ArrayLike) -> int:
        """ Add a face to the Manifold.
        This function takes a list of 3D points, pts, as argument and creates a face
        in the mesh with those points as vertices. The function returns the index
        of the created face.
        """
        pts = np.asarray(pts,dtype=np.float64, order='C')
        if pts.size % 3 != 0:
            raise ValueError("add_face: pts must be a flat array with length a multiple of 3")
        return lib_py_gel.Manifold_add_face(self.obj, _n_vec3(pts), pts)
    def positions(self) -> ndarray:
        """ Retrieve an array containing the vertex positions of the Manifold.
        It is not a copy: any changes are made to the actual vertex positions. """
        pos = ct.POINTER(ct.c_double)()
        n = lib_py_gel.Manifold_positions(self.obj, ct.byref(pos))
        return np.ctypeslib.as_array(pos,(n,3))
    def no_allocated_vertices(self) -> int:
        """ Number of vertices.
        This number could be higher than the number of actually
        used vertices, but corresponds to the size of the array allocated
        for vertices."""
        return lib_py_gel.Manifold_no_allocated_vertices(self.obj)
    def no_allocated_faces(self) -> int:
        """ Number of faces.
        This number could be higher than the number of actually
        used faces, but corresponds to the size of the array allocated
        for faces."""
        return lib_py_gel.Manifold_no_allocated_faces(self.obj)
    def no_allocated_halfedges(self) -> int:
        """ Number of halfedges.
        This number could be higher than the number of actually
        used halfedges, but corresponds to the size of the array allocated
        for halfedges."""
        return lib_py_gel.Manifold_no_allocated_halfedges(self.obj)
    def vertices(self) -> IntVector:
        """ Returns an iterable containing all vertex indices"""
        verts = IntVector()
        lib_py_gel.Manifold_vertices(self.obj, verts.obj)
        return verts
    def faces(self) -> IntVector:
        """ Returns an iterable containing all face indices"""
        faces = IntVector()
        lib_py_gel.Manifold_faces(self.obj, faces.obj)
        return faces
    def halfedges(self) -> IntVector:
        """ Returns an iterable containing all halfedge indices"""
        hedges = IntVector()
        lib_py_gel.Manifold_halfedges(self.obj, hedges.obj)
        return hedges
    def circulate_vertex(self, vid: int, mode: str ='v') -> IntVector:
        """ Circulate a vertex. Passed a vertex index, vid, and second argument,
        mode='f', this function will return an iterable with all faces incident
        on vid arranged in counter clockwise order. Similarly, if mode is 'h',
        incident halfedges (outgoing) are returned, and for mode = 'v', all
        neighboring vertices are returned. """
        nbrs = IntVector()
        lib_py_gel.Manifold_circulate_vertex(self.obj, vid, ct.c_char(mode.encode('ascii')), nbrs.obj)
        return nbrs
    def circulate_face(self, fid: int, mode: str ='v') -> IntVector:
        """ Circulate a face. Passed a face index, fid, and second argument,
        mode='f', this function will return an iterable with all faces that
        share an edge with fid (in counter clockwise order). If the argument is
        mode='h', the halfedges themselves are returned. For mode='v', the
        incident vertices of the face are returned. """
        nbrs = IntVector()
        lib_py_gel.Manifold_circulate_face(self.obj, fid, ct.c_char(mode.encode('ascii')), nbrs.obj)
        return nbrs
    def next_halfedge(self, hid: int) -> int:
        """ Returns next halfedge to hid. """
        return lib_py_gel.Walker_next_halfedge(self.obj, hid)
    def prev_halfedge(self, hid: int) -> int:
        """ Returns previous halfedge to hid. """
        return lib_py_gel.Walker_prev_halfedge(self.obj, hid)
    def opposite_halfedge(self, hid: int) -> int:
        """ Returns opposite halfedge to hid. """
        return lib_py_gel.Walker_opposite_halfedge(self.obj, hid)
    def incident_face(self, hid: int) -> int:
        """ Returns face corresponding to hid. """
        return lib_py_gel.Walker_incident_face(self.obj, hid)
    def incident_vertex(self, hid: int) -> int:
        """ Returns vertex corresponding to (or pointed to by) hid. """
        return lib_py_gel.Walker_incident_vertex(self.obj, hid)
    def remove_vertex(self, vid: int) -> bool:
        """ Remove vertex vid from the Manifold. This function merges all faces
        around the vertex into one and then removes this resulting face. """
        return lib_py_gel.Manifold_remove_vertex(self.obj, vid)
    def remove_face(self, fid: int) -> bool:
        """ Removes a face, fid, from the Manifold. If it is an interior face it is
        simply replaced by an invalid index. If the face contains boundary
        edges, these are removed. Situations may arise where the mesh is no
        longer manifold because the situation at a boundary vertex is not
        homeomorphic to a half disk. This, we can probably ignore since from the
        data structure point of view it is not really a problem that a vertex is
        incident on two holes - a hole can be seen as a special type of face.
        The function returns false if the index of the face is not valid,
        otherwise the function must complete. """
        return lib_py_gel.Manifold_remove_face(self.obj, fid)
    def remove_edge(self, hid: int) -> bool:
        """ Remove an edge, hid, from the Manifold. This function will remove the
        faces on either side and the edge itself in the process. Thus, it is a
        simple application of remove_face. """
        return lib_py_gel.Manifold_remove_edge(self.obj, hid)
    def vertex_in_use(self, vid: int) -> bool:
        """ check if vertex, vid, is in use. This function returns true if the id corresponds
        to a vertex that is currently in the mesh and false otherwise. vid could
        be invalid or it could correspond to a vertex which is not active. The function returns 
        false in both cases.  It is important to call this function before using a vertex id (vid)
        which might have been invalidated by a previous operation on the mesh."""
        return lib_py_gel.Manifold_vertex_in_use(self.obj, vid)
    def face_in_use(self, fid: int) -> bool:
        """ check if face, fid, is in use. This function returns true if the id corresponds
        to a face that is currently in the mesh and false otherwise. fid could
        be invalid or it could correspond to a face which is not active. The function returns 
        false in both cases. It is important to call this function before using a face id (fid)
        which might have been invalidated by a previous operation on the mesh.
        """
        return lib_py_gel.Manifold_face_in_use(self.obj, fid)
    def halfedge_in_use(self, hid: int) -> bool:
        """ check if halfedge hid is in use. This function returns true if the id corresponds
        to a halfedge that is currently in the mesh and false otherwise. hid could
        be invalid or it could correspond to a halfedge which is not active. The function returns 
        false in both cases.  It is important to call this function before using a halfedge id (hid)
        which might have been invalidated by a previous operation on the mesh."""
        return lib_py_gel.Manifold_halfedge_in_use(self.obj, hid)
    def flip_edge(self, hid: int) -> bool:
        """ Flip the edge, hid, separating two faces. The function first verifies that
        the edge is flippable. This entails making sure that all of the
        following are true.
        1. adjacent faces are triangles.
        2. neither end point has valency three or less.
        3. the vertices that will be connected are not already.
        If the tests are passed, the flip is performed and the function
        returns True. Otherwise False."""
        return lib_py_gel.Manifold_flip_edge(self.obj,hid)
    def collapse_edge(self, hid: int, avg_vertices: bool = False) -> bool:
        """ Collapse an edge hid.
        The vertex incident_vertex(opposite_halfedge) is the one being removed 
        while incident_vertex(hid) survives. avg_vertices indicates whether the
        positions of the two vertices should be averaged when collapsed.
        Before collapsing hid, a number of tests are made:
        ---
        1.  For the two vertices adjacent to the edge, we generate a list of all their neighbouring vertices.
        We then generate a  list of the vertices that occur in both these lists.
        That is, we find all vertices connected by edges to both endpoints of the edge and store these in a list.
        2.  For both faces incident on the edge, check whether they are triangular.
        If this is the case, the face will be removed, and it is ok that the the third vertex is connected to both endpoints.
        Thus the third vertex in such a face is removed from the list generated in 1.
        3.  If the list is now empty, all is well.
        Otherwise, there would be a vertex in the new mesh with two edges connecting it to the same vertex. Return false.
        4.  TETRAHEDRON TEST:
        If the valency of both vertices is three, and the incident faces are triangles, we also disallow the operation.
        Reason: A vertex valency of two and two triangles incident on the adjacent vertices makes the construction collapse.
        5.  VALENCY 4 TEST:
        If a triangle is adjacent to the edge being collapsed, it disappears.
        This means the valency of the remaining edge vertex is decreased by one.
        A valency two vertex reduced to a valency one vertex is considered illegal.
        6.  PREVENT MERGING HOLES:
        Collapsing an edge with boundary endpoints and valid faces results in the creation where two holes meet.
        A non manifold situation. We could relax this...
        7. New test: if the same face is in the one-ring of both vertices but not adjacent to the common edge,
        then the result of a collapse would be a one ring where the same face occurs twice. This is disallowed as the resulting
        face would be non-simple.
        If the tests are passed, the collapse is performed and the function
        returns True. Otherwise False."""
        return lib_py_gel.Manifold_collapse_edge(self.obj, hid, avg_vertices)
    def split_face_by_edge(self, fid: int, v0: int, v1: int) -> int:
        """   Split a face. The face, fid, is split by creating an edge with
        endpoints v0 and v1 (the next two arguments). The vertices of the old
        face between v0 and v1 (in counter clockwise order) continue to belong
        to fid. The vertices between v1 and v0 belong to the new face. A handle to
        the new face is returned. """
        return lib_py_gel.Manifold_split_face_by_edge(self.obj, fid, v0, v1)
    def split_face_by_vertex(self,fid: int) -> int:
        """   Split a polygon, fid, by inserting a vertex at the barycenter. This
        function is less likely to create flipped triangles than the
        split_face_triangulate function. On the other hand, it introduces more
        vertices and probably makes the triangles more acute. The vertex id of the
        inserted vertex is returned. """
        return lib_py_gel.Manifold_split_face_by_vertex(self.obj,fid)
    def split_edge(self,hid: int) -> int:
        """   Insert a new vertex on halfedge hid. The new halfedge is insterted
        as the previous edge to hid. The vertex id of the inserted vertex is returned. """
        return lib_py_gel.Manifold_split_edge(self.obj,hid)
    def stitch_boundary_edges(self,h0: int, h1: int) -> bool:
        """   Stitch two halfedges. Two boundary halfedges, h0 and h1, can be stitched
        together. This can be used to build a complex mesh from a bunch of
        simple faces. """
        return lib_py_gel.Manifold_stitch_boundary_edges(self.obj, h0, h1)
    def merge_faces(self,hid: int) -> bool:
        """   Merges two faces into a single polygon. The merged faces are those shared
        by the edge for which hid is one of the two corresponding halfedges. This function returns
        true if the merging was possible and false otherwise. Currently merge
        only fails if the mesh is already illegal. Thus it should, in fact,
        never fail. """
        if self.is_halfedge_at_boundary(hid):
            return False
        fid = self.incident_face(hid)
        return lib_py_gel.Manifold_merge_faces(self.obj, fid, hid)
    def close_hole(self,hid: int) -> int:
        """ Close hole given by hid (i.e. the face referenced by hid). Returns
        index of the created face or the face that was already there if, in
        fact, hid was not next to a hole. """
        return lib_py_gel.Manifold_close_hole(self.obj, hid)
    def cleanup(self):
        """ Remove unused items from Mesh. This function remaps all vertices, halfedges
        and faces such that the arrays do not contain any holes left by unused mesh
        entities. It is a good idea to call this function when a mesh has been simplified
        or changed in other ways such that mesh entities have been removed. However, note
        that it invalidates any attributes that you might have stored in auxilliary arrays."""
        lib_py_gel.Manifold_cleanup(self.obj)
    def is_halfedge_at_boundary(self, hid: int) -> bool:
        """ Returns True if hid is a boundary halfedge, i.e. face on either
        side is invalid. """
        return lib_py_gel.is_halfedge_at_boundary(self.obj, hid)
    def is_vertex_at_boundary(self, vid: int) -> bool:
        """ Returns True if vid lies on a boundary. """
        return lib_py_gel.is_vertex_at_boundary(self.obj, vid)
    def edge_length(self, hid: int) -> float:
        """ Returns length of edge given by halfedge hid which is passed as argument. """
        return lib_py_gel.length(self.obj, hid)
    def valency(self,vid: int) -> int:
        """ Returns valency of vid, i.e. number of incident edges."""
        return lib_py_gel.valency(self.obj,vid)
    def face_normal(self, fid: int) -> ndarray:
        """ Compute the normal of a face fid. The normal is the average of the normals
        of the triangles formed from the centroid of face fix and each edge of the face."""
        n = ndarray(3, dtype=np.float64)
        lib_py_gel.face_normal(self.obj, fid, n)
        return n
    def vertex_normal(self, vid: int) -> ndarray:
        """ Returns the vertex normal of vid. The vertex normal is computed as the
        angle weighted average of the normals of the incident faces."""
        n = ndarray(3,dtype=np.float64)
        lib_py_gel.vertex_normal(self.obj, vid, n)
        return n
    def mixed_area(self, vid: int) -> float:
        """ Returns the mixed area of vertex vid. The mixed area is an approximation
        of the Voronoi area of the vertex, i.e. the area of the mesh that is closer
        to vid than to any other vertex. For non-obtuse triangles, we can compute the
        part of the Voronoi area inside the triangle exacxtly, but for obtuse triangles
        the Voronoi area extends outside the triangle, and we approximate it. """
        return lib_py_gel.mixed_area(self.obj, vid)
    def gaussian_curvature(self, vid: int, use_mixed_area: bool = True) -> float:
        """ Returns the Gaussian curvature of vertex vid. The curvature is the angle
        defect divided by an area around vid. The angle defect is 2*pi minus the sum
        of angles at the vertex. use_mixed_area selects the denominator: True uses
        the mixed area, and False uses the barycentric area. """
        return lib_py_gel.gaussian_curvature(self.obj, vid, use_mixed_area)
    def mean_curvature(self, vid: int, use_mixed_area: bool = True) -> float:
        """ Returns the mean curvature of vertex vid. The cotan formula produces the
        mean curvature normal, which is divided by four times an area around vid.
        use_mixed_area selects that area: True uses the mixed area, and False uses
        the barycentric area. The sign is positive if the mean curvature normal
        points in the same direction as the vertex normal and negative otherwise. """
        return lib_py_gel.mean_curvature(self.obj, vid, use_mixed_area)
    def principal_curvatures(self, vid: int, use_opposite_vertices: bool = False,
                             use_weights: bool = True,
                             use_linear_terms: bool = False) -> tuple[float, float, ndarray, ndarray]:
        """ Returns the principal curvatures of vertex vid. The principal curvatures
        are computed by fitting a polynomial surface to the vertex and its
        one-ring. The default fit uses that one-ring, Gaussian weights, and only
        the quadratic terms. If use_opposite_vertices is True, the fit also includes
        the vertex across each link edge when that vertex exists. If use_weights is
        True, each sample has Gaussian weight exp(-d^2 / d2), where d is its distance
        from the vertex and d2 is the mean squared distance of the one-ring. Otherwise
        every sample has weight one. If use_linear_terms is True, the polynomial has
        linear terms as well as the quadratic terms. If it is False, only the quadratic
        terms are fitted. From the coefficients, we obtain the shape operator and
        the principal curvatures are the eigenvalues of the shape operator. The directions
        are the eigenvectors. The function returns a tuple consiting of four values:
        min and max principal curvature followed by the corresponding principal directions
        as 3D vectors"""
        pc_data = ndarray(8, dtype=np.float64)
        lib_py_gel.principal_curvatures(self.obj, vid, pc_data, use_opposite_vertices, use_weights,
                                        use_linear_terms)
        return (
            pc_data[0],  # min curvature
            pc_data[1],  # max curvature
            pc_data[2:5],  # min direction
            pc_data[5:8]   # max direction
        )
    def connected(self, v0: int, v1: int) -> bool:
        """ Returns true if the two argument vertices, v0 and v1, are in each other's one-rings."""
        return lib_py_gel.connected(self.obj,v0,v1)
    def no_edges(self, fid: int) -> int:
        """ Compute the number of edges of a face fid """
        return lib_py_gel.no_edges(self.obj, fid)
    def area(self, fid: int) -> float:
        """ Returns the area of a face fid. """
        return lib_py_gel.area(self.obj, fid)
    def perimeter(self, fid: int) -> float:
        """ Returns the perimeter of a face fid. """
        return lib_py_gel.perimeter(self.obj, fid)
    def centre(self, fid: int) -> ndarray:
        """ Returns the centre of a face. """
        c = ndarray(3, dtype=np.float64)
        lib_py_gel.centre(self.obj, fid, c)
        return c

def valid(m: Manifold) -> bool:
    """This function performs a series of tests to check that this
    is a valid manifold. This function is not rigorously constructed but seems
    to catch all problems so far. The function returns true if the mesh is valid
    and false otherwise. """
    return lib_py_gel.valid(m.obj)

def closed(m: Manifold) -> bool:
    """ Returns true if m is closed, i.e. has no boundary."""
    return lib_py_gel.closed(m.obj)
    
def area(m: Manifold) -> float:
    """ This function computes the sum of all the faces' areas """
    return lib_py_gel.total_area(m.obj)
    
def volume(m: Manifold) -> float:
    """ Computes the volume of a mesh. Presupposes that the mesh is closed. """
    return lib_py_gel.volume(m.obj)
    
def bbox(m: Manifold) -> tuple[ndarray, ndarray]:
    """ Returns the min and max corners of the bounding box of Manifold m. """
    pmin = ndarray(3,dtype=np.float64)
    pmax = ndarray(3,dtype=np.float64)
    lib_py_gel.bbox(m.obj, pmin, pmax)
    return pmin, pmax

def bsphere(m: Manifold) -> tuple[ndarray, float]:
    """ Calculate the bounding sphere of the manifold m.
    Returns centre,radius """
    c = ndarray(3,dtype=np.float64)
    r = ct.c_double()
    lib_py_gel.bsphere(m.obj, c, ct.byref(r))
    return (c,r.value)

def stitch(m: Manifold, rad: float = 1e-30) -> int:
    """ Stitch together edges of m whose endpoints coincide geometrically. This
    function allows you to create a mesh as a bunch of faces and then stitch
    these together to form a coherent whole. What this function adds is a
    spatial data structure to find out which vertices coincide. The return value
    is the number of edges that could not be stitched. Often this is because it
    would introduce a non-manifold situation."""
    return lib_py_gel.stitch_mesh(m.obj,rad)

def obj_save(fn: str, m: Manifold):
    """ Save Manifold m to Wavefront obj file. """
    s = ct.c_char_p(fn.encode('utf-8'))
    lib_py_gel.obj_save(s, m.obj)

def off_save(fn: str, m: Manifold):
    """ Save Manifold m to OFF file. """
    s = ct.c_char_p(fn.encode('utf-8'))
    lib_py_gel.off_save(s, m.obj)

def x3d_save(fn: str, m: Manifold):
    """ Save Manifold m to X3D file. """
    s = ct.c_char_p(fn.encode('utf-8'))
    lib_py_gel.x3d_save(s, m.obj)

def obj_load(fn: str) -> Manifold | None:
    """ Load and return Manifold from Wavefront obj file.
    Returns None if loading failed. """
    m = Manifold()
    s = ct.c_char_p(fn.encode('utf-8'))
    if lib_py_gel.obj_load(s, m.obj):
        return m
    return None

def off_load(fn: str) -> Manifold | None:
    """ Load and return Manifold from OFF file.
    Returns None if loading failed."""
    m = Manifold()
    s = ct.c_char_p(fn.encode('utf-8'))
    if lib_py_gel.off_load(s, m.obj):
        return m
    return None

def ply_load(fn: str) -> Manifold | None:
    """ Load and return Manifold from Stanford PLY file.
    Returns None if loading failed. """
    m = Manifold()
    s = ct.c_char_p(fn.encode('utf-8'))
    if lib_py_gel.ply_load(s, m.obj):
        return m
    return None

def x3d_load(fn: str) -> Manifold | None:
    """ Load and return Manifold from X3D file.
    Returns None if loading failed."""
    m = Manifold()
    s = ct.c_char_p(fn.encode('utf-8'))
    if lib_py_gel.x3d_load(s, m.obj):
        return m
    return None

from os.path import splitext
def load(fn: str) -> Manifold | None:
    """ Load a Manifold from an X3D/OBJ/OFF/PLY file. Return the
    loaded Manifold. Returns None if loading failed."""
    _, extension = splitext(fn)
    if extension.lower() == ".x3d":
        return x3d_load(fn)
    if extension.lower() == ".obj":
        return obj_load(fn)
    if extension.lower() == ".off":
        return off_load(fn)
    if extension.lower() == ".ply":
        return ply_load(fn)
    return None

def save(fn: str, m: Manifold):
    """ Save a Manifold, m, to an X3D/OBJ/OFF file. """
    _, extension = splitext(fn)
    ext = extension.lower()
    if ext == ".x3d":
        x3d_save(fn, m)
    elif ext == ".obj":
        obj_save(fn, m)
    elif ext == ".off":
        off_save(fn, m)
    else:
        raise ValueError(
            f"hmesh.save: unsupported format '{extension}'. "
            "Use .obj, .off, or .x3d"
        )


def remove_caps(m: Manifold, thresh: float = 2.9):
    """ Remove caps from a manifold, m, consisting of only triangles. A cap is a
    triangle with two very small angles and an angle close to pi, however a cap
    does not necessarily have a very short edge. Set the ang_thresh to a value
    close to pi. The closer to pi the _less_ sensitive the cap removal. A cap is
    removed by flipping the (long) edge E opposite to the vertex V with the
    angle close to pi. However, the function is more complex. Read code and
    document more carefully !!! """
    lib_py_gel.remove_caps(m.obj,thresh)

def remove_needles(m: Manifold, thresh: float = 0.05, average_positions: bool = False):
    """  Remove needles from a manifold, m, consisting of only triangles. A needle
    is a triangle with a single very short edge. It is moved by collapsing the
    short edge. The thresh parameter sets the length threshold (in terms of the 
    average edge length in the mesh). If average_positions is true then the 
    collapsed vertex is placed at the average position of the end points."""
    abs_thresh = thresh * average_edge_length(m)
    lib_py_gel.remove_needles(m.obj,abs_thresh, average_positions)

def close_holes(m: Manifold, max_size: int = 100):
    """  This function replaces holes in m by faces. It is really a simple function
    that just finds all loops of edges next to missing faces. """
    lib_py_gel.close_holes(m.obj, max_size)

def flip_orientation(m: Manifold):
    """  Flip the orientation of a mesh, m. After calling this function, normals
    will point the other way and clockwise becomes counter clockwise """
    lib_py_gel.flip_orientation(m.obj)

def merge_coincident_boundary_vertices(m: Manifold, rad: float = 1.0e-30):
    """  Merge vertices of m that are boundary vertices and coincident.
        However, if one belongs to the other's one ring or the one
        rings share a vertex, they will not be merged. """
    lib_py_gel.merge_coincident_boundary_vertices(m.obj, rad)

def minimize_curvature(m: Manifold, anneal: bool = False):
    """ Minimizes mean curvature of m by flipping edges. Hence, no vertices are moved.
    This is really the same as dihedral angle minimization, except that we weight by 
    edge length. """
    lib_py_gel.minimize_curvature(m.obj, anneal)

def minimize_dihedral_angle(m: Manifold, max_iter: int = 10000, anneal: bool = False, alpha: bool = False, gamma: float = 4.0):
    """ Minimizes dihedral angles in m by flipping edges.
        Arguments:
        max_iter is the maximum number of iterations for simulated annealing.
        anneal tells us the code whether to apply simulated annealing
        alpha=False means that we use the cosine of angles rather than true angles (faster)
        gamma is the power to which the angles are raised."""
    lib_py_gel.minimize_dihedral_angle(m.obj, max_iter, anneal,alpha,ct.c_double(gamma))


def maximize_min_angle(m: Manifold, dihedral_thresh: float = 0.95, anneal: bool = False):
    """ Maximizes the minimum angle of triangles by flipping edges of m. Makes the 
    mesh more Delaunay."""
    lib_py_gel.maximize_min_angle(m.obj,dihedral_thresh,anneal)

def optimize_valency(m: Manifold, anneal: bool = False):
    """ Tries to achieve valence 6 internally and 4 along edges by flipping edges 
    of m. """
    lib_py_gel.optimize_valency(m.obj, anneal)

def randomize_mesh(m: Manifold, max_iter: int = 1):
    """  Make random flips in m. Useful for generating synthetic test cases. """
    lib_py_gel.randomize_mesh(m.obj, max_iter)

def quadric_simplify(m: Manifold, keep_fraction: float, singular_thresh: float = 1e-4, error_thresh: float = 1):
    """ Garland Heckbert simplification of mesh m. keep_fraction is the fraction of vertices
    to retain. The singular_thresh determines how subtle features are preserved. For values
    close to 1 the surface is treated as smooth even in the presence of sharp edges of low
    dihedral angle (angle between normals). Close to zero, the method preserves even subtle
    sharp features better. The error_thresh is the value of the QEM error at which
    simplification stops. It is relative to the bounding box size. The default value is 1
    meaning that simplification continues until the model has been simplified to a number of
    vertices approximately equal to keep_fraction times the original number of vertices."""
    lib_py_gel.quadric_simplify(m.obj, keep_fraction, singular_thresh,error_thresh)

def average_edge_length(m: Manifold):
    """ Returns the average edge length of mesh m. """
    return lib_py_gel.average_edge_length(m.obj)

def median_edge_length(m: Manifold):
    """ Returns the median edge length of m"""
    return lib_py_gel.median_edge_length(m.obj)

def refine_edges(m: Manifold, threshold: float):
    """ Split all edges in m which are longer
    than the threshold (second arg) length. A split edge
    results in a new vertex of valence two."""
    return lib_py_gel.refine_edges(m.obj, threshold)

def cc_split(m: Manifold):
    """ Perform a Catmull-Clark split on m, i.e. a split where each face is divided
    into new quadrilateral faces formed by connecting a corner with a point on
    each incident edge and a point at the centre of the face."""
    lib_py_gel.cc_split(m.obj)

def loop_split(m: Manifold):
    """ Perform a loop split on m where each edge is divided into two segments, and
    four new triangles are created for each original triangle. """
    lib_py_gel.loop_split(m.obj)

def root3_subdivide(m: Manifold):
    """ Leif Kobbelt's subdivision scheme applied to m. A vertex is placed in the
    center of each face and all old edges are flipped. """
    lib_py_gel.root3_subdivide(m.obj)

def rootCC_subdivide(m: Manifold):
    """ This subdivision scheme creates a vertex inside each original (quad) face of m,
    producing four triangles. Triangles sharing an old edge are then merged.
    Two steps produce something similar to Catmull-Clark. """
    lib_py_gel.rootCC_subdivide(m.obj)

def butterfly_subdivide(m: Manifold):
    """ Butterfly subidiviosn on m. An interpolatory scheme. Creates the same connectivity as Loop. """
    lib_py_gel.butterfly_subdivide(m.obj)

def cc_smooth(m: Manifold, no_iters: int = 1):
    """ If called after cc_split, this function completes a step of Catmull-Clark
    subdivision of m."""
    for _ in range(no_iters):
        lib_py_gel.cc_smooth(m.obj)

def cc_subdivide(m: Manifold):
    """ Perform a full Catmull-Clark subdivision step on mesh m. """
    lib_py_gel.cc_split(m.obj)
    lib_py_gel.cc_smooth(m.obj)

def loop_subdivide(m: Manifold):
    """ Perform a full Loop subdivision step on mesh m. """
    lib_py_gel.loop_split(m.obj)
    lib_py_gel.loop_smooth(m.obj)   

def volume_preserving_cc_smooth(m: Manifold, no_iters: int = 1):
    """ This function does the same type of smoothing as in Catmull-Clark
    subdivision, but to preserve volume it actually performs two steps, and the
    second step is negative as in Taubin smoothing."""
    lib_py_gel.volume_preserving_cc_smooth(m.obj, no_iters)

def regularize_quads(m: Manifold, w: float = 0.5, shrink: float = 0.0, no_iters: int = 1):
    """ This function smooths a quad mesh by regularizing quads. Essentially,
    regularization just makes them more rectangular. """
    lib_py_gel.regularize_quads(m.obj, w, shrink, no_iters)


def loop_smooth(m: Manifold):
    """ If called after Loop split, this function completes a step of Loop
    subdivision of m. """
    lib_py_gel.loop_smooth(m.obj)
    
def taubin_smooth(m: Manifold, no_iters: int = 1):
    """ This function performs Taubin smoothing on the mesh m for iter number
    of iterations. """
    lib_py_gel.taubin_smooth(m.obj, no_iters)

def laplacian_smooth(m: Manifold, w: float = 0.5, no_iters: int = 1):
    """ This function performs Laplacian smoothing on the mesh m for iter number
    of iterations. w is the weight applied. """
    lib_py_gel.laplacian_smooth(m.obj, w, no_iters)
    
def anisotropic_smooth(m: Manifold, sharpness: float = 0.5, no_iters: int = 1):
    """ This function performs anisotropic smoothing on the mesh m for iter number
    of iterations. A bilateral filtering controlled by sharpness is performed on 
    the face normals followed by a rotation of the faces to match the new normals.
    The updated vertex positions are the average positions of the corners of the 
    rotated faces. For sharpness==0 the new normal is simply the area weighted 
    average of the normals of incident faces. For sharpness>0 the weight of the
    neighbouring face normals is a Gaussian function of the angle between the
    face normals. The greater the sharpness, the more the smoothing is anisotropic."""
    lib_py_gel.anisotropic_smooth(m.obj, sharpness, no_iters)
    
def volumetric_isocontour(data: ArrayLike, 
                          bbox_min: ArrayLike | None = None, 
                          bbox_max: ArrayLike | None = None,
                          tau: float = 0.0,
                          make_triangles: bool = True,
                          high_is_inside: bool = True,
                          dual_connectivity: bool = False) -> Manifold:
    """ Creates a polygonal mesh from volumetric data by isocontouring. The dimensions
    are given by dims, bbox_min (defaults to [0,0,0] ) and bbox_max (defaults to dims) are
    the corners of the bounding box in R^3 that corresponds to the volumetric grid, tau is
    the iso value (defaults to 0). If make_triangles is True (default), we turn the quads
    into triangles. Finally, high_is_inside=True (default) means that values greater than
    tau are interior and smaller values are exterior. If dual_connectivity is False (default)
    the function produces marching cubes connectivity and if True it produces dual contouring
    connectivity. MC connectivity tends to produce less nice triangle shapes but since the
    vertices always lie on edges, the geometry is arguably better defined for MC. """
    m = Manifold()
    dims = data.shape
    if bbox_min is None:
        bbox_min = (0,0,0)
    if bbox_max is None:
        bbox_max = dims
    data_float = np.asarray(data, dtype=ct.c_float, order='F')
    bbox_min_d = np.asarray(bbox_min, dtype=np.float64, order='C')
    bbox_max_d = np.asarray(bbox_max, dtype=np.float64, order='C')
    lib_py_gel.volumetric_isocontour(m.obj, dims[0], dims[1], dims[2],
                                     data_float, bbox_min_d, bbox_max_d, tau,
                                     make_triangles, high_is_inside, dual_connectivity)
    return m

def triangulate(m: Manifold, clip_ear: bool = True):
    """ Turn a general polygonal mesh, m, into a triangle mesh by repeatedly
        splitting a polygon into smaller polygons. """
    if clip_ear:
        lib_py_gel.ear_clip_triangulate(m.obj)
    else:
        lib_py_gel.shortest_edge_triangulate(m.obj)

def extrude_faces(m: Manifold, fset: ArrayLike | set[int]) -> set[int]:
    """ Inserts a new face loop around a set of faces given by fset."""
    fvec = np.asarray(list(fset), dtype=ct.c_int)
    face_loop_out = IntVector()
    lib_py_gel.extrude_faces(m.obj,fvec,len(fvec), face_loop_out.obj)
    fset_out = set(face_loop_out)
    del face_loop_out
    return fset_out

def kill_face_loop(m: Manifold):
    """ Removes the face loop surrounding the patch of smallest area. This function has
    undefined effecto on a mesh that is not a pure quad mesh."""
    lib_py_gel.kill_face_loop(m.obj)
    
def kill_degenerate_face_loops(m: Manifold, thresh: float = 0.01):
    """ Removes face loops which contain very poorly shaped faces. Must be called on a pure
    quad mesh. """
    lib_py_gel.kill_degenerate_face_loops(m.obj, thresh)


class MeshDistance:
    """ This class allows you to compute the distance from any point in space to
    a Manifold (which must be triangulated). The constructor creates an instance
    based on a specific mesh, and the signed_distance function computes the actual distance. """
    def __init__(self,m: Manifold):
        self.obj = lib_py_gel.MeshDistance_new(m.obj)
    def __del__(self):
        lib_py_gel.MeshDistance_delete(self.obj)
    def signed_distance(self, pts: ArrayLike, upper: float = 1e30) -> np.ndarray:
        """ Compute the signed distance from each point in pts to the mesh stored in
        this class instance. pts should be convertible to a length N>=1 array of 3D
        points. The function returns an array of N distance values with a single distance
        for each point. The distance corresponding to a point is positive if the point
        is outside and negative if inside. The upper parameter can be used to threshold
        how far away the distance is of interest. """
        p = np.asarray(pts, dtype=ct.c_float, order='C')
        ndim = len(p.shape)
        if ndim==1:
            n = p.shape[0]//3
        elif ndim==2:
            n = p.shape[0]
        else:
            raise ValueError("you must pass signed_distance pts as a 1D array or a 2D array of dim nx3")
        
        d = np.ndarray(n, dtype=ct.c_float)
        lib_py_gel.MeshDistance_signed_distance(self.obj, n, p, d, upper)
        return d[0] if n==1 else d
    def ray_inside_test(self, pts: ArrayLike, no_rays: int = 3) -> np.ndarray:
        """Check whether each point in pts is inside or outside the stored mesh by
        casting rays. pts should be convertible to a length N>=1 array of 3D points.
        Effectively, this is the sign of the distance. In some cases casting (multiple)
        ray is more robust than using the sign computed locally. Returns an array of
        N integers which are either 1 or 0 depending on whether the corresponding point
        is inside (1) or outside (0). """
        p = np.asarray(pts, dtype=ct.c_float, order='C')
        ndim = len(p.shape)
        if ndim==1:
            n = p.shape[0]//3
        elif ndim==2:
            n = p.shape[0]
        else:
            raise Exception("you must pass signed_distance pts as a 1D array or a 2D array of dim nx3")
        s = np.ndarray(n, dtype=ct.c_int)
        lib_py_gel.MeshDistance_ray_inside_test(self.obj,n,p,s,no_rays)
        return s[0] if n==1 else s
    def intersect(self, p0: ArrayLike, dir: ArrayLike, _t: float = 0) -> tuple[float, np.ndarray, np.ndarray] | None:
        """ Intersect the ray starting in p0 with direction, dir, with the stored mesh. Returns
        the point of intersection if there is one, otherwise None. """
        p0 = np.asarray(p0,dtype=ct.c_float)
        dir = np.asarray(dir,dtype=ct.c_float)
        t = ct.c_float(_t)
        r = lib_py_gel.MeshDistance_ray_intersect(self.obj, p0, dir, ct.byref(t))
        if r:
            return t.value, p0, dir
        return None


def graph_to_feq(g: Graph, node_radii: ArrayLike | float | None = None, symmetrize: bool = True) -> Manifold:
    """ Turn a skeleton graph g into a Face Extrusion Quad Mesh m with given node_radii for each graph node.
    If symmetrize is True (default) the graph is made symmetrical. If node_radii are supplied then they
    are used in the reconstruction. Otherwise, the radii are obtained from the skeleton. They are stored in 
    the green channel of the vertex color during skeletonization, so for a skeletonized shape that is how the
    radius of each node is obtained. This is a questionable design decision and will probably change 
    in the future. """
    m = Manifold()
    if node_radii is None:
        node_radii = [0.0] * len(g.nodes())
        use_graph_radii = True
    else:
        use_graph_radii = False
        if isinstance(node_radii, (int, float)):
            if node_radii <= 0.0:
                node_radii = 0.25 * g.average_edge_length()
            node_radii = [node_radii] * len(g.nodes())

    node_rs_flat = np.asarray(node_radii, dtype=np.float64)
    lib_py_gel.graph_to_feq(g.obj , m.obj, node_rs_flat, symmetrize, use_graph_radii)
    return m

# Creating an alias for backward compatibility
skeleton_to_feq = graph_to_feq

def _node_radii(g: Graph, node_radii: ArrayLike | float | None):
    """ Return (array, count) for the native radius argument.

    A count of 0 asks the native function to read each radius from the green
    channel of that node's color. A scalar is broadcast to every node.
    """
    if node_radii is None:
        return None, 0
    n = len(g.nodes())
    arr = np.asarray(node_radii, dtype=np.float64)
    if arr.ndim == 0:
        if n == 0:
            return None, 0
        return np.full(n, float(arr), dtype=np.float64), n
    arr = np.ascontiguousarray(arr.reshape(-1))
    if arr.size == 0:
        return None, 0
    if arr.size != n:
        raise ValueError(f"node_radii has length {arr.size}; the graph has {n} nodes")
    return arr, n

def _radii_pointer(radii):
    if radii is None:
        return None
    return radii.ctypes.data_as(ct.POINTER(ct.c_double))

def graph_to_cylinders(g: Graph, fudge: float = 0.0, node_radii: ArrayLike | float | None = None, sides: int = 6) -> Manifold:
    """ Creates a Manifold mesh from the graph. The first argument, g, is the
    graph we want converted, and fudge is a constant that is used to increase the radius
    of every node. This is useful if the radii are 0. node_radii is one radius per node,
    or a single radius used for every node. When node_radii is omitted or empty, each
    radius is read from the green channel of that node's color. sides is the number of
    quads around each edge. The default is 6. """
    if sides < 3:
        raise ValueError("sides must be at least 3")
    m = Manifold()
    radii, n_radii = _node_radii(g, node_radii)
    lib_py_gel.graph_to_mesh_cyl(g.obj, m.obj, fudge, _radii_pointer(radii), n_radii, sides)
    return m

def graph_to_isosurface(g: Graph, fudge: float = 0.0, res: int = 256, node_radii: ArrayLike | float | None = None) -> Manifold:
    """ Creates a Manifold mesh from the graph. The first argument, g, is the
    graph we want converted, and fudge is a constant that is used to increase the radius
    of every node. This is useful if the radii are 0. res is the voxel resolution along
    the longest side of the bounding box. node_radii is one radius per node, or a single
    radius used for every node. When node_radii is omitted or empty, each radius is read
    from the green channel of that node's color. """
    m = Manifold()
    radii, n_radii = _node_radii(g, node_radii)
    lib_py_gel.graph_to_mesh_iso(g.obj, m.obj, fudge, res, _radii_pointer(radii), n_radii)
    return m

# def non_rigid_registration(m, ref_mesh):
#     """ Perform non-rigid registration of m to ref_mesh. """
#     lib_py_gel.non_rigid_registration(m.obj, ref_mesh.obj)

def _laplacian_matrix(m: Manifold):
    num_verts = m.no_allocated_vertices()
    laplacian = np.full((num_verts,num_verts), 0.0)
    for i in m.vertices():
        neighbors = m.circulate_vertex(i)
        deg = len(neighbors)
        laplacian[i][i] = 1.0
        for v in neighbors:
            laplacian[i][v] = -1/deg
    return csc_matrix(laplacian)


def _inv_correspondence_leqs(m: Manifold, ref_mesh: Manifold):
    m_pos = m.positions()
    ref_pos = ref_mesh.positions()
    m_tree = KDTree(m_pos)
    m_target_pos = np.zeros(m.positions().shape)
    m_cnt = np.zeros(m.no_allocated_vertices())
    _, m_indices = m_tree.query(ref_pos[ref_mesh.vertices()])
    for r_id, m_id in enumerate(m_indices):
        r_norm = ref_mesh.vertex_normal(r_id)
        m_norm = m.vertex_normal(m_id)
        dot_prod = m_norm @ r_norm
        if (dot_prod > 0.5):
            # v = ref_pos[r_id] - m_pos[m_id]
            wgt = dot_prod-0.5
            m_target_pos[m_id] += wgt*ref_pos[r_id]
            m_cnt[m_id] += wgt

    N = m.no_allocated_vertices()
    A_list = []
    b_list = []
    for vid in m.vertices():
        if (m_cnt[vid] > 0.0):
            row_a = np.zeros(N)
            row_a[vid] = 1.0
            A_list.append(row_a)
            b_list.append(m_target_pos[vid]/m_cnt[vid])
    return csc_matrix(np.array(A_list)), np.array(b_list)
    
def _distance_gradient(mesh_dist: MeshDistance, p, eps=1e-3):
    """Compute the gradient of the distance field given by mesh_dist at point p"""
    grad = np.zeros(3)
    for i in range(3):
        p1 = np.copy(p)
        p2 = np.copy(p)
        p1[i] += eps
        p2[i] -= eps
        d1 = mesh_dist.signed_distance(p1) 
        d2 = mesh_dist.signed_distance(p2)
        grad[i] = (d1-d2) / (2 * eps)
        if grad[i] > 1.0:
            print("diff issue: ", d1, d2, p, i)
    return grad

def _inflate_mesh(m: Manifold, mesh_dist: MeshDistance):
    pos = m.positions()
    ael = average_edge_length(m)
    max_dist = ael
    eps = 0.05*ael
    new_pos = np.array(pos)
    for v in m.vertices():
        p = pos[v]
        g = _distance_gradient(mesh_dist, p, eps)
        n = m.vertex_normal(v)
        k = max(0.0, min(1.0, n@g))
        d = max(-k*max_dist, min(k*max_dist, mesh_dist.signed_distance(p)))
        new_pos[v] = pos[v] - d * n
    pos[:] = new_pos


def _barycentrics(p, p0, p1, p2):
    """ Compute the barycentric coordinates of point p with respect to the triangle p0, p1, p2. """
    v0 = p1 - p0
    v1 = p2 - p1
    v2 = p0 - p2

    # Project p onto the plane of the triangle
    normal = np.cross(v0, -v2)
    normal /= np.linalg.norm(normal)
    p_proj = p - np.dot(p - p0, normal) * normal
    
    # Compute barycentric coordinates
    u = normal@np.cross(v1, p_proj-p1)
    v = normal@np.cross(v2, p_proj-p2)
    w = normal@np.cross(v0, p_proj-p0)
    s = u+v+w
    return np.array([u/s, v/s, w/s])


def _inv_map(m: Manifold, ref, ref_orig):
    """ Finds position of vertices from mesh m in faces of ref. Then maps those
    positions to the corresponding triangles of ref_orig using barycentric coordinates. """
    pos_m = m.positions()
    pos_ref = ref.positions()
    pos_ref_orig = ref_orig.positions()
    
    T = KDTree(pos_ref)
    _, closest_ref_verts = T.query(pos_m)
    for v in m.vertices():
        # p = pos_m[v]
        v_ref = closest_ref_verts[v]
        pos_m[v] = pos_ref_orig[v_ref]
    
def _fit_mesh_mmh(m: Manifold, ref_mesh: Manifold, iterations=10):
    """ Fits a mesh m to ref_mesh by iteratively moving m towards ref_mesh and vice versa."""
    mrc = Manifold(ref_mesh)
    triangulate(mrc, clip_ear=False)
    print("Triangulated. Now fitting")
    taubin_smooth(mrc, no_iters=30)
    obj_save("mrc.obj", mrc)
    mesh_dist = MeshDistance(mrc)
    for _ in range(iterations):
        print("Inflate mc")
        cc_smooth(m,1)
        _inflate_mesh(m, mesh_dist=mesh_dist)
        obj_save("mc.obj", m)
    # print("")
    # print("Doing the MMH map")
    # inv_map(m,mrc,ref_mesh)

def _stable_marriage_registration(m, m_ref):
    """ Register m to m_ref using Gale Shapley """
    lib_py_gel.stable_marriage_registration(m.obj, m_ref.obj)

    
def fit_mesh_to_ref(m: Manifold, ref_mesh: Manifold, dist_wt: float = 0.5, lap_wt: float = 1.0, iter: int = 10):
    """ Fits a skeletal mesh m to a reference mesh ref_mesh. """
    v_pos = m.positions()
    # ref_mesh = Manifold(m)
    # stable_marriage_registration(ref_mesh, _ref_mesh)
    # ref_pos = ref_mesh.positions()
    # A_list = []
    # b_list = []
    # N = len(m.vertices())
    # for vid in m.vertices():
    #     row_a = np.zeros(N)
    #     row_a[vid] = dist_wt
    #     A_list.append(row_a)
    #     b_list.append(ref_pos[vid]*dist_wt)
    # Ai, bi = csc_matrix(np.array(A_list)), np.array(b_list)
    for _ in range(iter):
        Ai, bi = _inv_correspondence_leqs(m, ref_mesh)
        lap_matrix = _laplacian_matrix(m)
        lap_b = lap_matrix @ v_pos
        final_A = vstack([lap_wt*lap_matrix, Ai])
        final_b = np.vstack([0*lap_b, bi])
        opt_x, _, _, _ = lsqr(final_A, final_b[:,0])[:4]
        opt_y, _, _, _ = lsqr(final_A, final_b[:,1])[:4]
        opt_z, _, _, _ = lsqr(final_A, final_b[:,2])[:4]
        v_pos[:,:] = np.stack([opt_x, opt_y, opt_z], axis=1)


def rsr_normals(vertices: ArrayLike,
               use_Euclid_dist: bool=False,
               num_neighbors: int=70,
               orientation: str="mst",
               cone_check: bool=False) -> ndarray:
    """ Oriented normals for a point cloud.

        This is the estimate used by rsr_recon, hrsr_recon, and hrsr_recon_graph
        when normals are omitted: an adaptive covariance normal at each point,
        then a consistent orientation.
        orientation is "mst", "spt", "cluster", or "none". "mst" propagates the
        sign along the tunnel-weighted spanning forest of the radius-limited
        Delaunay graph and is what reconstruction uses. The radius is
        max_neighbor_dist times the median nearest-neighbor distance. This
        function uses the default, 20. "spt" propagates along a
        shortest-path tree of the num_neighbors graph. "cluster" joins tangent
        edges before gap edges on that same graph. "none" keeps the sign from
        the covariance estimate. The three orienting methods keep a new normal
        in agreement with the one it is joined to, except the tree methods when
        cone_check is set. On a tough tree edge, another sheet in the cone
        toward the parent then gives the new normal the opposite sign.
        num_neighbors sizes the shortest-path tree, clustering, and the sheet cone.
        use_Euclid_dist selects the Euclidean or tangent-distance estimate.
        The result has one unit normal per input point, in the same order.
    """
    method = {"cluster": 0, "mst": 1, "spt": 2, "none": 3}.get(orientation)
    if method is None:
        raise ValueError("orientation must be 'cluster', 'mst', 'spt', or 'none'")
    vertices_data, n_vertices = _as_vec3_f(vertices)
    normals = np.zeros((n_vertices, 3), dtype=ct.c_double, order='F')
    if n_vertices == 0:
        return normals
    lib_py_gel.rsr_normals(vertices_data, n_vertices, normals, use_Euclid_dist, num_neighbors, method, cone_check)
    return np.array(normals, order='C', copy=True)

def rsr_orientation_tree(vertices: ArrayLike,
                         use_Euclid_dist: bool=False,
                         num_neighbors: int=70,
                         cone_check: bool=False,
                         orientation: str="mst") -> tuple[ndarray, ndarray, ndarray]:
    """ Oriented normals and the tree that oriented them.

        orientation is "mst" or "spt". "mst" is the tunnel-weighted spanning
        forest of the radius-limited Delaunay graph. Its radius factor is the
        same default 20 as rsr_recon's max_neighbor_dist. "spt" is a shortest-path
        tree of the num_neighbors graph. Returns normals with shape (N, 3),
        edges with shape (E, 2) as endpoint indices, and a bool per edge.
        An edge's bool is true when that tree edge ran the sheet cone check.
        The normals match rsr_normals with the same orientation.
    """
    method = {"mst": 1, "spt": 2}.get(orientation)
    if method is None:
        raise ValueError("orientation must be 'mst' or 'spt'")
    vertices_data, n_vertices = _as_vec3_f(vertices)
    normals = np.zeros((n_vertices, 3), dtype=ct.c_double, order='F')
    edges = np.zeros((n_vertices, 2), dtype=np.int32, order='C')
    cone = np.zeros(n_vertices, dtype=np.uint8)
    count = ct.c_int(0)
    if n_vertices == 0:
        return np.array(normals, order='C', copy=True), edges[:0], cone[:0].astype(bool)
    lib_py_gel.rsr_orientation_mst(
        vertices_data, n_vertices, normals, edges, cone, ct.byref(count),
        use_Euclid_dist, num_neighbors, cone_check, method)
    n_edges = count.value
    return (np.array(normals, order='C', copy=True),
            edges[:n_edges].copy(),
            cone[:n_edges].astype(bool))

def rsr_orientation_mst(vertices: ArrayLike,
                        use_Euclid_dist: bool=False,
                        num_neighbors: int=70,
                        cone_check: bool=False) -> tuple[ndarray, ndarray, ndarray]:
    """ Oriented normals and the minimum spanning tree that oriented them.

        Returns the same triple as rsr_orientation_tree(..., orientation="mst").
    """
    return rsr_orientation_tree(vertices, use_Euclid_dist, num_neighbors, cone_check, "mst")

def lrsr_recon(vertices: ArrayLike, radius_factor: float = 4.0) -> Manifold:
    """ Local rotation system reconstruction.

        `vertices` is the point cloud. The Delaunay radius is `radius_factor`
        times the median nearest-neighbor distance. Each open side of an edge
        under consideration keeps the Delaunay triangle that minimizes
        perimeter times area divided by the area projected along that edge's
        normal. The edge normal is the average of the unoriented adaptive
        normals at the two endpoints, after flipping one when they point
        opposite ways. `kGrowthMode` in LRsR.cpp selects the queue and is 2.
        Mode 1 queues both sides of every tunnel-weighted spanning-tree edge
        and, in the same queue, the free side of each new edge of an accepted
        triangle. Mode 2 starts from the single lowest-score triangle and then
        queues only those free sides. Mode 3 exhausts the tree edges before
        opening any other edge, then continues like mode 2. The queued score
        multiplies the projected-perimeter score by `2 - cos(alpha)` for each
        face already across one of the triangle's edges. The two faces are
        given opposite directions along the shared edge before the angle is
        measured. Coplanar agreeing normals use factor 1 and opposite normals
        use factor 3. A popped entry whose score has risen is pushed back at
        the current score and is not added yet. Mode 2 sets that winding from
        the face across the edge that queued the triangle, and drops a popped
        triangle whose winding disagrees with any neighbor. A rejected triangle is
        replaced by the next score on the same side of the edge that proposed
        it. A side that already holds a triangle is closed.
        A candidate on an occupied side of any of its edges is skipped, and
        the next score is tried. So is a candidate that would be the third
        triangle on any edge, and one whose wedge at a vertex overlaps a
        triangle already incident there. Edges are projected onto the plane
        perpendicular to the vertex normal. The wedges overlap when a
        non-shared edge of either triangle lies in the other's angle, so a
        triangle that contains an existing one is skipped along with one that
        falls inside it. An edge shared with that triangle is the boundary
        and is not part of the vertex check. A side with no triangle is
        skipped. The triangles of one edge run in opposite directions along
        that edge. Both are kept only when their wedges do not overlap at
        either endpoint. The edge normal can place them on opposite sides
        while a vertex normal still makes those fans cross. Each connected
        component is then oriented from its first triangle. A neighbor that
        traverses a shared edge in the same direction is reversed. Only the
        cyclic order of the three vertices is used.
        `LRsR mode: M` is the selected queue. `LRsR iterations: N` is how many
        triangles the queue accepted. Mode 2 does not count its first triangle.
    """
    m = Manifold()
    vertices_data, n_vertices = _as_vec3_f(vertices)
    lib_py_gel.lrsr_recon(m.obj, vertices_data, n_vertices, float(radius_factor))
    return m

def ggsr_recon(vertices: ArrayLike, radius_factor: float = 4.0, max_edges: int = 5) -> Manifold:
    """ Gabriel graph surface reconstruction.

        `vertices` is the point cloud. The Gabriel radius is `radius_factor`
        times the median nearest-neighbor distance, so the graph is the
        radius-limited Gabriel graph. Vertex normals are the unoriented
        adaptive covariance estimate. The tunnel-weighted minimum spanning
        forest of that graph is built next, one tree per component. An edge
        of length `l` costs `l * (1 + |ê·n| + |ê·m|)`. `GGSR mst edges: M`
        is the number of forest edges. Face finding walks the full Gabriel
        graph. At each vertex, every pair of incident edges is a corner,
        and that corner produces at most one candidate. A corner is dropped
        when another incident edge projects between its two edges and the
        angle between that edge and the corner plane is smaller than the
        angle between the two edges. Two walks leave along the edges that
        remain, at most `max_edges` steps each, counting the edge that
        leaves the corner. The walks alternate and are depth first. The
        lower-id edge moves first. An outgoing edge is tried in order of
        its length times its angle with the corner plane. The smallest
        product is first, and an equal product keeps the smaller neighbor
        id. The first vertex shared by the two walks closes the face. The
        polygon traces both walks from that vertex back to the corner. A
        branch dies when it repeats a vertex or would pass `max_edges`. A
        finished cycle is simple, contains both edges of the corner, and
        has at least three edges. The tracer can claim each corner of that
        cycle and refuse to start from or step onto a claimed corner. That
        single-use check is currently switched off, so one corner may
        belong to several cycles. Each undirected cycle is kept once,
        starting at its least vertex id and leaving toward the smaller
        cycle neighbor. Not every cycle is found.
        Those cycles are candidates. The mesh keeps a subset. The mode is
        `kGrowthMode` in `GGSR.cpp` and defaults to 2. A candidate is ranked
        on one side of an edge by its perimeter divided by the absolute
        cosine between its Newell normal and the edge normal. The queue
        multiplies that score by `2 - cos(alpha)` for each polygon already
        stored across one of its edges. Accepting a polygon occupies one
        side of every edge it uses. An edge holds at most one polygon per
        side and never a third. Mode 2 emits the lowest-scoring polygon on
        any Gabriel edge and grows across free sides, with each new winding
        opposite its parent. Mode 1 also offers both sides of every forest
        edge. Mode 3 drains the forest before opening any other edge, then
        grows like mode 2. Each connected set of kept polygons is oriented
        so a shared edge is traversed in opposite directions. Vertices
        within `1e-8` are stitched, then cleanup runs.
        `GGSR mode: M` is the selected queue. `GGSR corners: K` is the
        number of corners that remain. `GGSR candidates: C` is the number
        of traced cycles. `GGSR faces: N` is the number of polygons kept.
    """
    m = Manifold()
    vertices_data, n_vertices = _as_vec3_f(vertices)
    lib_py_gel.ggsr_recon(m.obj, vertices_data, n_vertices, float(radius_factor), int(max_edges))
    return m

def rsr_recon(vertices: ArrayLike, 
              normals: ArrayLike=None, 
              use_Euclid_dist: bool=False, 
              genus: int=-1,
              num_neighbors: int=70,
              max_neighbor_dist: float=20,
              max_normal_ang: float=60,
              max_handle_dist: int=50,
              max_hole_edges: int=10,
              cone_check: bool=False) -> Manifold:
    """ RsR Reconstruction. The first argument, vertices, is the point cloud. The next argument,
        normals, are the normals associated with the vertices or empty list (default) if normals 
        need to be estimated during reconstruction. use_Euclid_dist should be true if we 
        can use the Euclidean rather than projected distance. Set to true only for noise free 
        point clouds. genus controls handle insertion: -1 lets the algorithm detect genus,
        0 disables handle insertion, and values > 0 request that many handles. The reconstruction
        graph is the radius-limited Delaunay graph. max_neighbor_dist is that radius as a
        multiple of the median nearest-neighbor distance. The same multiple drops a component
        edge longer than the average edge length times this value. num_neighbors sizes the
        sheet cone and the handle search. 
        max_normal_ang is the threshold on angles between normals: two points are only connected if the angle
        between their normals is less than max_normal_ang. max_handle_dist is the threshold on the distance between 
        vertices that are connected by handle edges (check paper). For large max_handle_dist, it is harder for 
        the algorithm to add handles. max_hole_edges is the largest boundary loop, in edges, that is replaced
        by a face and then ear-clipped. A non-positive value leaves every boundary loop open.
        cone_check gives an estimated normal the opposite sign from its parent
        when another sheet sits in the cone on a tough edge. It has no effect
        when normals are supplied. """
    m = Manifold()
    vertices_data, n_vertices = _as_vec3_f(vertices)
    normal_data, n_normal = _as_vec3_f(normals)

    lib_py_gel.rsr_recon(m.obj, vertices_data, normal_data, n_vertices, n_normal, 
                         use_Euclid_dist, genus, num_neighbors, max_neighbor_dist, max_normal_ang, max_handle_dist,
                         max_hole_edges, cone_check)
    return m

def hrsr_recon(vertices: ArrayLike,
               normals: ArrayLike=None,
               collapse_iters: int=1,
               use_Euclid_dist: bool=False,
               genus: int=-1,
               num_neighbors: int=70,
               max_neighbor_dist: float=20,
               max_normal_ang: float=60,
               max_handle_dist: int=50,
               skip_reexpansion: bool=False,
               max_hole_edges: int=100,
               cone_check: bool=False) -> Manifold:
    """ Hierarchical RsR reconstruction.
        The arguments match rsr_recon, with two additions: collapse_iters controls
        how many collapse iterations to run, and skip_reexpansion disables the
        final reexpansion stage when set to True. max_hole_edges is the same
        boundary-loop limit as in rsr_recon.

        Genus semantics are intentionally the same as rsr_recon:
        - genus = -1: auto-detect
        - genus = 0: do not add handles
        - genus > 0: request genus handle insertions

        cone_check is the same MST sheet test as in rsr_recon.
    """
    m = Manifold()
    vertices_data, n_vertices = _as_vec3_f(vertices)
    normal_data, n_normal = _as_vec3_f(normals)

    lib_py_gel.hrsr_recon(m.obj, vertices_data, normal_data, n_vertices, n_normal,
                          collapse_iters, use_Euclid_dist, genus,
                          num_neighbors, max_neighbor_dist, max_normal_ang, max_handle_dist, skip_reexpansion,
                          max_hole_edges, cone_check)
    return m

def hrsr_recon_graph(vertices: ArrayLike,
                     normals: ArrayLike=None,
                     collapse_iters: int=1,
                     use_Euclid_dist: bool=False,
                     genus: int=-1,
                     num_neighbors: int=70,
                     max_neighbor_dist: float=20,
                     max_normal_ang: float=60,
                     max_handle_dist: int=50,
                     skip_reexpansion: bool=False,
                     max_hole_edges: int=100,
                     cone_check: bool=False) -> Manifold:
    """ Hierarchical RsR reconstruction from the simplified contraction graph.

        The collapse graph is the num_neighbors neighborhood. Only edges
        inside the local one-ring are contracted, so the longer edges are still
        there for RsR. hrsr_recon instead collapses a 5-neighbor graph and then
        builds a radius-limited Delaunay graph from the collapsed points. The
        arguments match hrsr_recon, so the two can be compared by changing the
        function name. cone_check is the same MST sheet test as in rsr_recon.
    """
    m = Manifold()
    vertices_data, n_vertices = _as_vec3_f(vertices)
    normal_data, n_normal = _as_vec3_f(normals)

    lib_py_gel.hrsr_recon_graph(m.obj, vertices_data, normal_data, n_vertices, n_normal,
                                collapse_iters, use_Euclid_dist, genus,
                                num_neighbors, max_neighbor_dist, max_normal_ang, max_handle_dist, skip_reexpansion,
                                max_hole_edges, cone_check)
    return m

def connected_components(m: Manifold) -> List[Manifold]:
    """ Returns a list of Manifolds that form the connected components of the mesh m. """
    comp = lib_py_gel.connected_components(m.obj)
    N = lib_py_gel.mesh_vec_size(comp)
    if N == 0:
        return []
    meshes = []
    for i in range(N):
        obj = ct.c_void_p(lib_py_gel.mesh_vec_get(comp, i))
        meshes.append(Manifold(obj))
    lib_py_gel.mesh_vec_del(comp)
    return meshes

def count_boundary_curves(m: Manifold) -> int:
    """ Returns the number of boundary curves in the mesh m. """
    return lib_py_gel.count_boundary_curves(m.obj)

def analyze_topology(m: Manifold) -> List[Dict[str, Any]]:
    """ Returns a list of dictionaries with information about the connected components of the mesh m.
    Each dictionary contains the Manifold ('m'), number of vertices ('V'), edges ('E'), faces ('F'), 
    boundary curves ('b'), and the genus ('g') of the component. The genus is calculated using the 
    Euler-Poincaré formula:"""
    components = connected_components(m)
    output = []
    for _,comp in enumerate(components):
        b = count_boundary_curves(comp)
        V = len(comp.vertices())  # Number of vertices
        E = len(comp.halfedges())//2  # Number of edges
        F = len(comp.faces())  # Number of faces
        g = -(V - E + F - 2 + b)//2 # Genus calculation
        output.append({'m': comp, 'V': V, 'E': E, 'F': F, 'b': b, 'g': g})
    return output

def sphere_delaunay(pts: ArrayLike) -> Manifold:
    """ Given a set of points on the unit sphere, compute the spherical Delaunay triangulation
    and return it as a Manifold mesh. The points should be given as an array-like of shape (N,3). """
    m = Manifold()
    pts_data = np.asarray(pts, dtype=ct.c_double, order='C')
    if pts_data.size % 3 != 0:
        raise ValueError("pts should be of shape (N,3)")
    n_pts = pts_data.shape[0]
    lib_py_gel.sphere_delaunay(m.obj, pts_data, n_pts)
    return m
