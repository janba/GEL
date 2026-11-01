"""Geodesics by the heat method of Crane, Weischedel, and Wardetzky.

The first click on the mesh picks the source. The program integrates the
heat equation from that point, normalizes the heat gradient on each
triangle, and solves a Poisson equation for the divergence of that unit
field. The solution is the geodesic distance. Each later click traces the
distance downhill, back to the source, and adds that curve in the viewer.
The trace follows the triangle gradients. Within two mean edge lengths of
the source it ends with a straight segment to that point. The gradient of
the distance is drawn on the faces.
"""

import math
from sys import argv

import colorsys
import numpy as np
import polyscope as ps
import polyscope.imgui as psim
from pygel3d import hmesh
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve

EPS = 1e-12
# The trace follows face gradients until it is this many mean edge lengths
# from the source, then ends with a straight segment to that point.
SNAP_EDGES = 2.0


def barycentric(p0, p1, p2, point):
    """Barycentric coordinates of point in the plane of triangle p0, p1, p2."""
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


def sanitize(bary):
    clipped = np.maximum(bary, 0.0)
    total = clipped.sum()
    if total <= 0.0:
        return np.full(3, 1.0 / 3.0)
    return clipped / total


def point_at(mesh, face, bary):
    verts = mesh["faces"][face]
    corners = mesh["positions"][verts]
    return bary[0] * corners[0] + bary[1] * corners[1] + bary[2] * corners[2]


def shortest_edge(mesh, face):
    verts = mesh["faces"][face]
    corners = mesh["positions"][verts]
    return float(min(
        np.linalg.norm(corners[1] - corners[0]),
        np.linalg.norm(corners[2] - corners[1]),
        np.linalg.norm(corners[0] - corners[2]),
    ))


def build_mesh(manifold):
    """Triangle corners and the face across each edge.

    Slot i of a face stores the neighbor across the edge opposite vertex i.
    """
    positions = np.array(manifold.positions(), dtype=np.float64, copy=True)
    faces = []
    compact = {}
    for face in manifold.faces():
        face = int(face)
        incident = [int(v) for v in manifold.circulate_face(face, "v")]
        if len(incident) != 3:
            continue
        compact[face] = len(faces)
        faces.append(incident)
    faces = np.asarray(faces, dtype=np.int64)
    neighbors = np.full((len(faces), 3), -1, dtype=np.int64)
    for face, index in compact.items():
        adjacent = [int(other) for other in manifold.circulate_face(face, "f")]
        if len(adjacent) != 3:
            continue
        for slot in range(3):
            other = adjacent[slot]
            if other in compact:
                neighbors[index, (slot + 1) % 3] = compact[other]
    vertex_faces = [[] for _ in range(len(positions))]
    for index, verts in enumerate(faces):
        for vertex in verts:
            vertex_faces[vertex].append(index)
    low = positions.min(axis=0)
    high = positions.max(axis=0)
    return {
        "positions": positions,
        "faces": faces,
        "neighbors": neighbors,
        "vertex_faces": vertex_faces,
        "diagonal": float(np.linalg.norm(high - low)),
    }


def hat_gradients(p0, p1, p2):
    """Gradients of the three hat functions, and the triangle area.

    The gradient of hat i is the inward perpendicular to the opposite edge,
    with length 1 / altitude.
    """
    normal = np.cross(p1 - p0, p2 - p0)
    twice_area = float(np.linalg.norm(normal))
    if twice_area < 1e-18:
        return None
    unit = normal / twice_area
    opposite = (p2 - p1, p0 - p2, p1 - p0)
    grads = tuple(np.cross(unit, edge) / twice_area for edge in opposite)
    return grads, 0.5 * twice_area


def build_operators(mesh):
    """Cotangent Laplacian, lumped mass, and the heat time step.

    The Laplacian is the stiffness matrix of the hat functions, so its action
    on a vertex scalar equals the integrated divergence of that scalar's
    gradient. The stored time step is the short time from the heat method,
    one mean edge length squared. heat_distance widens it when that kernel
    does not reach across the surface.
    """
    positions = mesh["positions"]
    faces = mesh["faces"]
    count = len(positions)
    rows = []
    cols = []
    values = []
    mass = np.zeros(count)
    hats = []
    lengths = []
    used = np.zeros(count, dtype=bool)
    for verts in faces:
        corners = positions[verts]
        lengths.extend((
            float(np.linalg.norm(corners[1] - corners[0])),
            float(np.linalg.norm(corners[2] - corners[1])),
            float(np.linalg.norm(corners[0] - corners[2])),
        ))
        local = hat_gradients(*corners)
        hats.append(local)
        if local is None:
            continue
        grads, area = local
        for vertex in verts:
            used[int(vertex)] = True
            mass[int(vertex)] += area / 3.0
        for a in range(3):
            for b in range(3):
                rows.append(int(verts[a]))
                cols.append(int(verts[b]))
                values.append(area * float(np.dot(grads[a], grads[b])))
    for vertex in range(count):
        if not used[vertex]:
            rows.append(vertex)
            cols.append(vertex)
            values.append(1.0)
            mass[vertex] = 1.0
    laplacian = coo_matrix((values, (rows, cols)), shape=(count, count)).tocsc()
    laplacian.sum_duplicates()
    mass[mass <= 0.0] = 1.0
    mean_edge = float(np.mean(lengths)) if lengths else 1.0
    mesh["hats"] = hats
    mesh["mass"] = mass
    mesh["mean_edge"] = mean_edge
    mesh["time"] = mean_edge * mean_edge
    return laplacian


def scalar_gradient(mesh, values, face):
    local = mesh["hats"][face]
    if local is None:
        return None
    grads, _ = local
    verts = mesh["faces"][face]
    return values[verts[0]] * grads[0] + values[verts[1]] * grads[1] + values[verts[2]] * grads[2]


def distance_gradients(mesh, distance):
    """Gradient of the distance, one vector per face."""
    field = np.zeros((len(mesh["faces"]), 3), dtype=np.float64)
    for face in range(len(mesh["faces"])):
        gradient = scalar_gradient(mesh, distance, face)
        if gradient is not None:
            field[face] = gradient
    return field


def integrated_divergence(mesh, field):
    """Integrated divergence of one vector per face. Pairs with the Laplacian."""
    divergence = np.zeros(len(mesh["positions"]))
    for face, vector in enumerate(field):
        local = mesh["hats"][face]
        if local is None:
            continue
        grads, area = local
        verts = mesh["faces"][face]
        for slot in range(3):
            divergence[int(verts[slot])] += area * float(np.dot(grads[slot], vector))
    return divergence


def solve_poisson(laplacian, rhs, pin):
    """Solve L phi = rhs with phi[pin] = 0."""
    mask = np.ones(laplacian.shape[0], dtype=bool)
    mask[pin] = False
    keep = np.flatnonzero(mask)
    system = laplacian[keep][:, keep].tocsc()
    solution = spsolve(system, rhs[keep])
    if not np.all(np.isfinite(solution)):
        system = system + diags(np.full(len(keep), 1e-8))
        solution = spsolve(system, rhs[keep])
    phi = np.zeros(laplacian.shape[0])
    phi[keep] = solution
    return phi


def unit_field(mesh, heat):
    """Unit vectors pointing away from the heat peak, one per face."""
    field = []
    missing = 0
    for face in range(len(mesh["faces"])):
        gradient = scalar_gradient(mesh, heat, face)
        if gradient is None:
            field.append(np.zeros(3))
            missing += 1
            continue
        length = float(np.linalg.norm(gradient))
        if length < 1e-12:
            field.append(np.zeros(3))
            missing += 1
        else:
            field.append(-gradient / length)
    return field, missing


def shift_distance(mesh, distance, face, bary):
    """Move the distance so the source point is zero and values increase away from it."""
    distance = np.asarray(distance, dtype=np.float64).copy()
    distance -= float(np.dot(bary, distance[mesh["faces"][face]]))
    if float(np.mean(distance)) < 0.0:
        distance = -distance
    return distance


def distance_slope(mesh, distance):
    """Tenth percentile of |grad distance|. A finished field is near 1."""
    slopes = np.empty(len(mesh["faces"]))
    for face in range(len(mesh["faces"])):
        gradient = scalar_gradient(mesh, distance, face)
        slopes[face] = 0.0 if gradient is None else float(np.linalg.norm(gradient))
    if len(slopes) == 0:
        return 0.0
    return float(np.percentile(slopes, 10))


def heat_distance(mesh, laplacian, face, bary):
    """Geodesic distance from a point, by the three steps of the heat method.

    Integrate heat from a unit source at the point, replace the heat gradient
    by its unit direction away from the source, then solve a Poisson problem
    whose right-hand side is the divergence of that direction field. The time
    step starts at one squared mean edge length and doubles while the kernel
    still fails to reach the whole surface. The distance is kept once its
    gradient is near unit length on all but a few faces.
    """
    bary = sanitize(np.asarray(bary, dtype=np.float64))
    count = len(mesh["positions"])
    source = np.zeros(count)
    for weight, vertex in zip(bary, mesh["faces"][face]):
        source[int(vertex)] += float(weight)
    time = mesh["mean_edge"] ** 2
    if time <= 0.0:
        time = 1.0
    pin = int(mesh["faces"][face][int(np.argmax(bary))])
    distance = np.zeros(count)
    faces = max(1, len(mesh["faces"]))
    for _ in range(12):
        heat = spsolve((time * laplacian + diags(mesh["mass"])).tocsc(), source)
        field, missing = unit_field(mesh, heat)
        distance = solve_poisson(laplacian, integrated_divergence(mesh, field), pin)
        distance = shift_distance(mesh, distance, face, bary)
        if missing / faces <= 0.001 and distance_slope(mesh, distance) >= 0.7:
            break
        if time >= (mesh["mean_edge"] ** 2) * 4096.0:
            break
        time *= 2.0
    mesh["time"] = time
    return distance


def bary_rate(mesh, face, direction):
    """Change in barycentric coordinates per unit step along direction."""
    corners = mesh["positions"][mesh["faces"][face]]
    shifted = barycentric(*corners, corners[0] + direction)
    if shifted is None:
        return None
    return shifted - np.array([1.0, 0.0, 0.0])


def exit_along(mesh, face, bary, direction):
    """First boundary hit walking from bary along direction.

    Returns the opposite-vertex index of the exit edge, the step length, the
    exit barycentric coordinates, and the exit point. The step is zero when
    the point is already on an edge and direction leaves the face.
    """
    rate = bary_rate(mesh, face, direction)
    if rate is None:
        return -1, 0.0, None, None
    best_s = math.inf
    best_i = -1
    for slot in range(3):
        if rate[slot] >= -1e-14:
            continue
        step = -float(bary[slot]) / float(rate[slot])
        if step < best_s:
            best_s = step
            best_i = slot
    if best_i < 0 or not math.isfinite(best_s):
        return -1, 0.0, None, None
    best_s = max(0.0, best_s)
    exit_bary = sanitize(bary + best_s * rate)
    exit_bary[best_i] = 0.0
    exit_bary = sanitize(exit_bary)
    return best_i, best_s, exit_bary, point_at(mesh, face, exit_bary)


def sample(mesh, values, face, bary):
    return float(np.dot(bary, values[mesh["faces"][face]]))


def append_point(points, point):
    if np.linalg.norm(points[-1] - point) > 0.0:
        points.append(np.asarray(point, dtype=np.float64))


def clip_bary(bary):
    """Clamp to the triangle and renormalize. None when every weight is nonpositive."""
    clipped = np.maximum(np.asarray(bary, dtype=np.float64), 0.0)
    total = float(clipped.sum())
    if total <= 0.0:
        return None
    return clipped / total


def locate(bary):
    """Classify a point as a vertex, an edge, or a face interior.

    Returns the kind and the slot of the vertex, or of the edge's opposite
    vertex. The face-interior slot is unused.
    """
    slots = [slot for slot in range(3) if bary[slot] <= 1e-5]
    if len(slots) >= 2:
        return "vertex", int(np.argmax(bary))
    if len(slots) == 1:
        return "edge", slots[0]
    return "face", -1


def source_gap(point, source_point):
    delta = np.asarray(point, dtype=np.float64) - np.asarray(source_point, dtype=np.float64)
    return float(np.linalg.norm(delta))


def downhill(mesh, distance, face):
    """Unit steepest decrease of the constant face gradient, and d(phi)/ds."""
    gradient = scalar_gradient(mesh, distance, face)
    if gradient is None:
        return None
    length = float(np.linalg.norm(gradient))
    if length < 1e-12:
        return None
    return -gradient / length, -length


def sector_contains(rate, vertex_slot):
    """True when a direction at a vertex stays inside that face, edges included."""
    if rate is None or float(rate[vertex_slot]) >= -1e-8:
        return False
    for slot in range(3):
        if slot != vertex_slot and float(rate[slot]) < -1e-8:
            return False
    return True


def transfer_across(mesh, face, slot, bary):
    """Carry an edge point onto the neighboring face.

    The two edge weights are copied onto the same vertices. Nothing is
    reprojected, so a point in the middle of an edge cannot snap to a vertex.
    Returns the neighbor, the barycentric coordinates there, and the slot of
    the shared edge on the neighbor.
    """
    nxt = int(mesh["neighbors"][face, slot])
    if nxt < 0:
        return None
    verts = mesh["faces"][face]
    first = int(verts[(slot + 1) % 3])
    second = int(verts[(slot + 2) % 3])
    weights = {
        first: float(bary[(slot + 1) % 3]),
        second: float(bary[(slot + 2) % 3]),
    }
    carried = np.zeros(3)
    shared = -1
    matched = 0
    for index, vertex in enumerate(mesh["faces"][nxt]):
        vertex = int(vertex)
        if vertex in weights:
            carried[index] = weights[vertex]
            matched += 1
        else:
            shared = index
    if matched != 2 or shared < 0:
        return None
    carried = clip_bary(carried)
    if carried is None:
        return None
    return nxt, carried, shared


def accept_move(mesh, distance, face, bary, new_face, new_bary):
    """Keep a move only when it travels and the distance strictly falls."""
    new_bary = clip_bary(new_bary)
    if new_bary is None:
        return None
    moved = float(np.linalg.norm(
        point_at(mesh, new_face, new_bary) - point_at(mesh, face, bary)
    ))
    if moved <= 1e-8 * mesh["mean_edge"]:
        return None
    old_phi = sample(mesh, distance, face, bary)
    new_phi = sample(mesh, distance, new_face, new_bary)
    if new_phi >= old_phi - 1e-8 * mesh["mean_edge"]:
        return None
    return new_face, new_bary


def move_from_vertex(mesh, distance, face, slot):
    """Steepest feasible step away from a vertex.

    The direction is this triangle's downhill gradient. A face is feasible
    when that direction lies in the face. An edge is always feasible. The
    face wins a tie, so the trace enters a triangle whenever one contains
    the descent. An edge is used when the gradient points out of every
    incident triangle, which is what used to end the curve early.
    """
    vertex = int(mesh["faces"][face][slot])
    origin = mesh["positions"][vertex]
    phi = float(distance[vertex])
    candidates = []
    seen = set()
    for incident in mesh["vertex_faces"][vertex]:
        verts = mesh["faces"][incident]
        local = int(np.where(verts == vertex)[0][0])
        descent = downhill(mesh, distance, incident)
        if descent is not None:
            direction, slope = descent
            rate = bary_rate(mesh, incident, direction)
            if sector_contains(rate, local):
                start = np.zeros(3)
                start[local] = 1.0
                _edge, step, exit_bary, _point = exit_along(mesh, incident, start, direction)
                if exit_bary is not None and step > 1e-8 * mesh["mean_edge"]:
                    candidates.append((slope, 0, incident, exit_bary))
        for offset in (1, 2):
            other_slot = (local + offset) % 3
            other = int(verts[other_slot])
            key = (vertex, other) if vertex < other else (other, vertex)
            if key in seen:
                continue
            seen.add(key)
            length = float(np.linalg.norm(mesh["positions"][other] - origin))
            if length < 1e-15:
                continue
            slope = (float(distance[other]) - phi) / length
            if slope >= -1e-8:
                continue
            landed = np.zeros(3)
            landed[other_slot] = 1.0
            candidates.append((slope, 1, incident, landed))
    candidates.sort(key=lambda item: (item[0], item[1]))
    start = np.zeros(3)
    start[slot] = 1.0
    for _slope, _tie, new_face, new_bary in candidates:
        accepted = accept_move(mesh, distance, face, start, new_face, new_bary)
        if accepted is not None:
            return accepted
    return None


def move_from_edge(mesh, distance, face, bary, slot):
    """Cross into a face whose downhill direction enters it, or slide the edge.

    Sliding is the descent of a valley: both adjacent gradients point back
    onto the edge, so the piecewise-linear distance falls toward one endpoint.
    """
    options = [(face, bary, slot)]
    across = transfer_across(mesh, face, slot, bary)
    if across is not None:
        options.append(across)
    candidates = []
    for other_face, other_bary, other_slot in options:
        descent = downhill(mesh, distance, other_face)
        if descent is None:
            continue
        direction, slope = descent
        rate = bary_rate(mesh, other_face, direction)
        if rate is None or float(rate[other_slot]) <= 1e-8:
            continue
        _edge, step, exit_bary, _point = exit_along(mesh, other_face, other_bary, direction)
        if exit_bary is None or step <= 1e-8 * mesh["mean_edge"]:
            continue
        candidates.append((slope, other_face, exit_bary))
    candidates.sort(key=lambda item: item[0])
    for _slope, new_face, new_bary in candidates:
        accepted = accept_move(mesh, distance, face, bary, new_face, new_bary)
        if accepted is not None:
            return accepted
    endpoints = ((slot + 1) % 3, (slot + 2) % 3)
    lower = min(endpoints, key=lambda index: float(distance[int(mesh["faces"][face][index])]))
    landed = np.zeros(3)
    landed[lower] = 1.0
    return accept_move(mesh, distance, face, bary, face, landed)


def move_inside(mesh, distance, face, bary):
    """Walk in a straight line along this triangle's downhill gradient."""
    descent = downhill(mesh, distance, face)
    if descent is None:
        return None
    direction, _slope = descent
    _edge, step, exit_bary, _point = exit_along(mesh, face, bary, direction)
    if exit_bary is None or step <= 1e-8 * mesh["mean_edge"]:
        return None
    return accept_move(mesh, distance, face, bary, face, exit_bary)


def project_onto(mesh, face, point):
    verts = mesh["faces"][face]
    corners = mesh["positions"][verts]
    normal = np.cross(corners[1] - corners[0], corners[2] - corners[0])
    length = float(np.linalg.norm(normal))
    if length < 1e-18:
        return None
    unit = normal / length
    projected = point - unit * float(np.dot(point - corners[0], unit))
    bary = barycentric(*corners, projected)
    if bary is None:
        return None
    return sanitize(bary)


def descend_step(mesh, distance, face, bary):
    """One downhill step along the constant gradient of the current triangle.

    On an edge, both adjacent faces are tried and the steeper descent is
    kept. If that direction does not enter the face, the step slides toward
    the lower endpoint. At a vertex, a descending edge is the fallback when
    the gradient points out of every incident triangle.
    """
    kind, slot = locate(bary)
    if kind == "vertex":
        return move_from_vertex(mesh, distance, face, slot)

    options = [(face, bary, -1 if kind == "face" else slot)]
    if kind == "edge":
        across = transfer_across(mesh, face, slot, bary)
        if across is not None:
            options.append(across)

    best = None
    best_slope = None
    for other_face, other_bary, other_slot in options:
        descent = downhill(mesh, distance, other_face)
        if descent is None:
            continue
        direction, slope = descent
        if other_slot >= 0:
            rate = bary_rate(mesh, other_face, direction)
            if rate is None or float(rate[other_slot]) <= 1e-8:
                continue
        _edge, step, exit_bary, _point = exit_along(mesh, other_face, other_bary, direction)
        if exit_bary is None or step <= 1e-8 * mesh["mean_edge"]:
            continue
        accepted = accept_move(mesh, distance, face, bary, other_face, exit_bary)
        if accepted is None:
            continue
        if best is None or slope < best_slope:
            best_slope = slope
            best = accepted
    if best is not None:
        return best
    if kind == "edge":
        return move_from_edge(mesh, distance, face, bary, slot)
    return move_inside(mesh, distance, face, bary)


def trace_geodesic(mesh, distance, source_face, source_bary, start_face, start_bary):
    """Follow the distance gradient downhill, then snap to the source.

    Each step uses the constant downhill gradient of its triangle. On an
    edge that neither side descends into, the step slides toward the lower
    endpoint. At a vertex where the gradient points out of every incident
    triangle, it takes the steepest descending edge. Within SNAP_EDGES mean
    edge lengths the curve ends with a straight segment to the source.
    """
    source_bary = sanitize(np.asarray(source_bary, dtype=np.float64))
    source_point = point_at(mesh, source_face, source_bary)
    bary = sanitize(np.asarray(start_bary, dtype=np.float64))
    points = [point_at(mesh, start_face, bary)]

    if source_gap(points[0], source_point) <= 1e-8 * mesh["diagonal"]:
        return [points[0], source_point]

    face = int(start_face)
    limit = max(8, 6 * len(mesh["faces"]))
    arrival = 1e-8 * mesh["diagonal"]
    snap = SNAP_EDGES * mesh["mean_edge"]
    for _ in range(limit):
        gap = source_gap(point_at(mesh, face, bary), source_point)
        if gap <= arrival:
            return points
        if gap <= snap:
            append_point(points, source_point)
            return points
        moved = descend_step(mesh, distance, face, bary)
        if moved is None:
            break
        face, bary = moved
        append_point(points, point_at(mesh, face, bary))
    return points


def curve_length(curve):
    total = 0.0
    for start, end in zip(curve, curve[1:]):
        total += float(np.linalg.norm(end - start))
    return total


def curve_hues(count):
    """Hue for each curve. It depends only on that curve's index.

    Spacing the hues by the current count repaints every curve when another
    is added, and the newest falls on the same hue as the first because the
    hue wraps at one. A fixed step leaves each curve the color it had.
    """
    if count <= 0:
        return []
    return [
        colorsys.hsv_to_rgb((index * 0.618033988749895) % 1.0, 0.75, 0.95)
        for index in range(count)
    ]


def register_curves(curves):
    if ps.has_curve_network("geodesics"):
        ps.remove_curve_network("geodesics")
    if not curves:
        return
    nodes = []
    edges = []
    colors = []
    for curve, color in zip(curves, curve_hues(len(curves))):
        base = len(nodes)
        nodes.extend(curve)
        for index in range(len(curve) - 1):
            edges.append((base + index, base + index + 1))
            colors.append(color)
    network = ps.register_curve_network(
        "geodesics", np.asarray(nodes), np.asarray(edges, dtype=np.int32)
    )
    network.add_color_quantity(
        "color", np.asarray(colors, dtype=np.float64), defined_on="edges", enabled=True
    )
    network.set_radius(0.0015)


class Session:
    def __init__(self, mesh, laplacian, surface, mesh_name):
        self.mesh = mesh
        self.laplacian = laplacian
        self.surface = surface
        self.mesh_name = mesh_name
        self.source = None
        self.distance = None
        self.curves = []
        self.press = None
        self.showing_distance = False

    def clear_source(self):
        self.source = None
        self.distance = None
        self.curves = []
        self.press = None
        if ps.has_point_cloud("source"):
            ps.remove_point_cloud("source")
        if ps.has_curve_network("geodesics"):
            ps.remove_curve_network("geodesics")
        if self.showing_distance:
            self.surface.remove_quantity("geodesic distance")
            self.surface.remove_quantity("distance gradient")
            self.showing_distance = False
        print("click the mesh to place a source")

    def set_source(self, face, bary):
        self.curves = []
        if ps.has_curve_network("geodesics"):
            ps.remove_curve_network("geodesics")
        bary = sanitize(np.asarray(bary, dtype=np.float64))
        face = int(face)
        self.source = (face, bary)
        self.distance = heat_distance(self.mesh, self.laplacian, face, bary)
        self.surface.add_scalar_quantity(
            "geodesic distance", self.distance, defined_on="vertices", enabled=True
        )
        self.surface.add_vector_quantity(
            "distance gradient",
            distance_gradients(self.mesh, self.distance),
            defined_on="faces",
            enabled=False,
        )
        self.showing_distance = True
        point = point_at(self.mesh, face, bary)
        if ps.has_point_cloud("source"):
            ps.remove_point_cloud("source")
        cloud = ps.register_point_cloud("source", point.reshape(1, 3))
        cloud.set_radius(0.004)
        cloud.set_color((0.85, 0.15, 0.1))
        factor = self.mesh["time"] / self.mesh["mean_edge"] ** 2 if self.mesh["mean_edge"] else 1.0
        print(
            f"source at ({point[0]:.4g}, {point[1]:.4g}, {point[2]:.4g}),"
            f" distance {np.min(self.distance):.4g} .. {np.max(self.distance):.4g},"
            f" heat time {factor:.3g} edge lengths squared"
        )

    def add_curve(self, face, bary):
        source_face, source_bary = self.source
        curve = trace_geodesic(self.mesh, self.distance, source_face, source_bary, face, bary)
        if len(curve) < 2 or curve_length(curve) <= 1e-8 * self.mesh["diagonal"]:
            return
        self.curves.append(curve)
        register_curves(self.curves)
        reached = sample(self.mesh, self.distance, face, sanitize(np.asarray(bary, dtype=np.float64)))
        print(
            f"geodesic {len(self.curves)}: length {curve_length(curve):.4g},"
            f" distance at click {reached:.4g}"
        )


def pick_surface_point(session, screen_coords):
    pick = ps.pick(screen_coords=screen_coords)
    if not pick.is_hit or pick.structure_name != session.mesh_name:
        return None
    if "index" not in pick.structure_data:
        return None
    face = int(pick.structure_data["index"])
    if face < 0 or face >= len(session.mesh["faces"]):
        return None
    bary = project_onto(session.mesh, face, np.asarray(pick.position, dtype=np.float64))
    if bary is None:
        return None
    return face, bary


def callback():
    session = callback.session
    psim.TextUnformatted("Click the mesh to place the source.")
    psim.TextUnformatted("Each later click adds a geodesic back to that point.")
    psim.TextUnformatted("Drag to orbit. A click is a press without much movement.")
    if psim.Button("New source"):
        session.clear_source()
    io = psim.GetIO()
    if io.WantCaptureMouse:
        session.press = None
        return
    if io.MouseClicked[0]:
        pos = io.MousePos
        session.press = (float(pos[0]), float(pos[1]))
    if io.MouseReleased[0] and session.press is not None:
        pos = io.MousePos
        released = (float(pos[0]), float(pos[1]))
        pressed = session.press
        session.press = None
        if (released[0] - pressed[0]) ** 2 + (released[1] - pressed[1]) ** 2 <= 16.0:
            hit = pick_surface_point(session, released)
            if hit is None:
                return
            if session.source is None:
                session.set_source(*hit)
            else:
                session.add_curve(*hit)


def main():
    filename = "../../../data/Solids/torus.obj" if len(argv) < 2 else argv[1]
    manifold = hmesh.load(filename)
    hmesh.triangulate(manifold)
    mesh = build_mesh(manifold)
    laplacian = build_operators(mesh)

    ps.init()
    ps.set_ground_plane_mode("shadow_only")
    corners = [list(map(int, face)) for face in mesh["faces"]]
    surface = ps.register_surface_mesh(filename, mesh["positions"], corners)
    surface.set_selection_mode("faces_only")
    callback.session = Session(mesh, laplacian, surface, filename)
    ps.set_user_callback(callback)
    print("click the mesh to place a source")
    ps.show()


if __name__ == "__main__":
    main()
