"""Compare minimum principal curvature on the torus.

The mesh is data/Solids/torus.obj: a torus of revolution about the Y axis
with major radius 1 and minor radius 1/2. Vertex normals point out of the
solid. The analytical value is shown first. Then eight paraboloid fits.
One axis is the stencil: the one-ring, or the one-ring plus the vertex
across each link edge. Another is the polynomial: quadratic terms only, or
those terms together with the linear terms. The third is the sample weight:
uniform, or a Gaussian of distance from the vertex.
"""

from pygel3d import hmesh, gl_display as gl
from sys import argv
from numpy import array, hypot

# Major and minor radii of data/Solids/torus.obj.
R = 1.0
r = 0.5


def analytical_min_curvature(m):
    """Analytical minimum principal curvature at the vertex positions.

    With the outward normal this is the parallel curvature
    (rho - R) / (r * rho), where rho is the distance to the Y axis.
    The meridional curvature 1/r is never smaller.
    """
    pos = m.positions()
    rho = hypot(pos[:, 0], pos[:, 2])
    return (rho - R) / (r * rho)


def min_principal(m, use_opposite_vertices, use_weights, use_linear_terms):
    """Minimum principal curvature for one cell of the comparison."""
    return array([
        m.principal_curvatures(v, use_opposite_vertices, use_weights, use_linear_terms)[0]
        for v in m.vertices()
    ])


def show_scalar(viewer, mesh, title, values, reference=None):
    print(title)
    print("  range:", values.min(), values.max())
    if reference is not None:
        error = abs(values - reference)
        print("  mean abs error:", error.mean(), " max abs error:", error.max())
    viewer.display(mesh, mode='s', data=values, bg_col=(1,1,1))


fn = "../../../data/Solids/torus.obj" if len(argv) < 2 else argv[1]
m = hmesh.load(fn)
hmesh.triangulate(m)

k_ref = analytical_min_curvature(m)
stencils = ((False, "one ring"), (True, "one ring + flaps"))
polynomials = ((False, "quadratic"), (True, "quadratic + linear"))
weights = ((False, "unweighted"), (True, "weighted"))

viewer = gl.Viewer()
show_scalar(viewer, m, "Displaying analytical minimum principal curvature", k_ref)
for use_flaps, stencil in stencils:
    for use_linear, polynomial in polynomials:
        for use_weights, weight in weights:
            label = stencil + ", " + polynomial + ", " + weight
            values = min_principal(m, use_flaps, use_weights, use_linear)
            show_scalar(viewer, m, "Displaying minimum principal curvature (" + label + ")", values, k_ref)
