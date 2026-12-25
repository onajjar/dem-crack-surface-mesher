"""DEAP broken faces to a :class:`CrackNetwork`, without a height map or smoothing.

``deap_crack_surface.py`` fits one single-valued sheet through one crack.  Here
every broken face of the simulation becomes part of the network as it is: all
components, branches, crossings and overhangs.

How ``deap_post.h5`` is read:

* ``vs_broken_connect`` holds each broken face twice, once per element it
  separated, as ``3, n, v1 ... vn``.  The two copies have the same coordinates in
  ``v_elem_coord`` and their own displacements in ``disp_<step>``.
* The gap at a corner is the displacement jump projected on the face normal,
  positive when the two elements moved apart.  ``crack_open_<step>`` is the length
  of the whole jump, sliding included, so it is larger than the gap; it is 0
  where the elements overlap.
* ``nSurfaces_per_time_step[step]`` counts the copies broken at ``step``.

Faces stay at their undeformed position, so neighbours match exactly.  The gap is
first order in the displacements, as fits openings far below the element size.

The second half of the module repairs, on request only, the edge rows and columns
that the surface fit closes because they lie outside the displaced data.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from ..flow.crack_network import CrackNetwork
from ..flow.crack_network_tools import RoundHole, cut_round_holes, refine_network
from .deap_crack_surface import SurfaceConfig, SurfaceResult

# Same column order as the surface fit: these global axes become x, y, z.
_ORIENTATIONS = {"XY": (0, 1, 2), "YZ": (1, 2, 0), "ZX": (2, 0, 1)}
FLOW_DIRECTIONS = ("+x", "-x", "+y", "-y", "+z", "-z")
# Below about 0.1 um (one mean free path of air at 1 bar) the walls count as touching.
CONTACT_GAP = 1.0e-7


@dataclass(frozen=True)
class DeapCrackNetwork:
    """The network and what was found while building it."""

    network: CrackNetwork
    report: dict[str, object]


def _records(stream: list[int], count: int, name: str) -> list[list[int]]:
    """The first ``count`` polygons of an XDMF ``3, n, v1 ... vn`` stream."""

    records, cursor = [], 0
    for _ in range(count):
        if cursor + 2 > len(stream):
            raise ValueError(f"{name} ends before all {count} faces are read")
        size = stream[cursor + 1]
        end = cursor + 2 + size
        if stream[cursor] != 3 or size < 3 or end > len(stream):
            raise ValueError(f"{name} has an invalid polygon record at position {cursor}")
        records.append(stream[cursor + 2 : end])
        cursor = end
    return records


def _open_post(case_dir: Path) -> h5py.File:
    path = case_dir / "deap_post.h5"
    if not path.is_file():
        raise FileNotFoundError(f"{path} does not exist")
    with path.open("rb") as stream:
        if stream.read(23) == b"version https://git-lfs":
            raise ValueError(f"{path} is only a Git LFS pointer; run 'git lfs pull' first")
    return h5py.File(path, "r")


def _merge_points(points: np.ndarray, tolerance: float) -> tuple[np.ndarray, np.ndarray]:
    """``(unique points, number of each input point)``; closer than ``tolerance`` is one."""

    exact, inverse = np.unique(points, axis=0, return_inverse=True)
    pairs = cKDTree(exact).query_pairs(tolerance, output_type="ndarray")
    links = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(exact),) * 2)
    count, label = connected_components(links, directed=False)
    merged = np.empty((count, 3))
    merged[label] = exact
    return merged, label[np.asarray(inverse).reshape(-1)]


def _polygon_vector(points: np.ndarray) -> np.ndarray:
    centred = points - points.mean(axis=0)
    return 0.5 * np.cross(centred, np.roll(centred, -1, axis=0)).sum(axis=0)


def _element_centres(
    post: h5py.File, coordinates: np.ndarray, wanted: set[int]
) -> dict[int, np.ndarray] | None:
    """Centre of the element that owns each wanted vertex, if the file has elements."""

    if "surf_elem_ID" not in post or "vs_connect_for_xmf" not in post:
        return None
    owner = np.asarray(post["surf_elem_ID"], dtype=np.int64).reshape(-1)
    stream = np.asarray(post["vs_connect_for_xmf"], dtype=np.int64).reshape(-1)
    surfaces = _records(stream.tolist(), owner.size, "vs_connect_for_xmf")
    nodes = np.concatenate(surfaces)
    elements = np.repeat(owner, [len(surface) for surface in surfaces])
    names, slot = np.unique(elements, return_inverse=True)
    sums = np.zeros((names.size, 3))
    np.add.at(sums, slot, coordinates[nodes])
    centres = sums / np.bincount(slot)[:, None]
    return {
        node: centres[index]
        for node, index in zip(nodes.tolist(), slot.tolist(), strict=True)
        if node in wanted
    }


def _box(case_dir: Path, given: Sequence[float] | None, coordinates: np.ndarray) -> np.ndarray:
    """Global ``[[xmin, ymin, zmin], [xmax, ymax, zmax]]`` of the specimen."""

    boundary = case_dir / "input.boundary"
    if given is not None:
        box = np.asarray(given, dtype=np.float64)
        if box.shape != (6,):
            raise ValueError("bounding_box must contain Xmin Xmax Ymin Ymax Zmin Zmax")
        box = box.reshape(3, 2).T
    elif boundary.is_file():
        box = np.loadtxt(boundary, dtype=np.float64)
        if box.shape != (2, 3):
            raise ValueError(f"{boundary} must contain two rows and three columns")
    else:
        box = np.stack((coordinates.min(axis=0), coordinates.max(axis=0)))
    if not np.isfinite(box).all() or np.any(box[0] >= box[1]):
        raise ValueError("bounding box minima must be smaller than maxima")
    return box


def _on_plane(network: CrackNetwork, axis: int, value: float, tolerance: float) -> np.ndarray:
    return np.abs(network.vertices[:, axis] - value) <= tolerance


def _hanging_points(network: CrackNetwork, tolerance: float) -> int:
    """Boundary vertices that lie inside a boundary edge they do not belong to."""

    edges = network.boundary_edges()
    if len(edges) == 0:
        return 0
    used = np.unique(edges)
    start, stop = network.vertices[edges[:, 0]], network.vertices[edges[:, 1]]
    half = 0.5 * np.linalg.norm(stop - start, axis=1)
    near = cKDTree(network.vertices[used]).query_ball_point(0.5 * (start + stop), half)
    found = set()
    for index, candidates in enumerate(near):
        points = used[candidates]
        points = points[~np.isin(points, edges[index])]
        if points.size == 0:
            continue
        direction = (stop[index] - start[index]) / (2.0 * half[index])
        away = np.cross(network.vertices[points] - start[index], direction)
        found.update(points[np.linalg.norm(away, axis=1) <= tolerance].tolist())
    return len(found)


def _open_path(network: CrackNetwork) -> bool:
    """Whether faces with an open gap connect the inlet to the outlet."""

    labels = network.component_labels(network.face_gaps() > 0.0)
    edges, face_edges, _ = network.edge_table()
    pieces = []
    for name in ("inlet", "outlet"):
        tagged = {tuple(edge) for edge in np.sort(network.edge_tags[name], axis=1).tolist()}
        rows = [row for row, edge in enumerate(edges.tolist()) if tuple(edge) in tagged]
        touched = np.any(np.isin(face_edges, rows), axis=1)
        pieces.append(set(labels[touched].tolist()) - {-1})
    return bool(pieces[0] & pieces[1])


def build_deap_crack_network(
    case_dir: str | Path,
    time_step: int,
    *,
    orientation: str = "XY",
    flow_direction: str = "+y",
    bounding_box: Sequence[float] | None = None,
    magnification: float = 1.0,
    contact_gap: float = CONTACT_GAP,
    side_tolerance: float | None = None,
    max_edge: float | None = None,
    holes: Iterable[RoundHole] = (),
    hole_segments: int = 48,
) -> DeapCrackNetwork:
    """Turn every face broken at ``time_step`` into one :class:`CrackNetwork`.

    ``orientation`` reorders the axes like the surface fit (``ZX``: the columns
    are global z, x, y); ``flow_direction`` and ``holes`` use that order.  Inlet
    and outlet are the crack edges on the two specimen sides across the flow,
    taken from ``bounding_box``, else ``input.boundary``, else the extent of the
    elements; ``side_tolerance`` (metres, default a millionth of the specimen) is
    how far they may lie from it, for instance on a round side made of flat
    facets.  Overlap and gaps below ``contact_gap`` become 0 and stay in the
    network.  ``max_edge`` (metres) refines; ``holes`` are cut out.  A face that
    touches on one side and is open on the other keeps slightly too much volume;
    refining removes that.
    """

    case_dir = Path(case_dir)
    if orientation not in _ORIENTATIONS:
        raise ValueError("orientation must be one of XY, YZ, or ZX")
    if flow_direction not in FLOW_DIRECTIONS:
        raise ValueError(f"flow_direction must be one of {FLOW_DIRECTIONS}")
    if not (math.isfinite(contact_gap) and contact_gap >= 0.0):
        raise ValueError("contact_gap must be non-negative")
    if side_tolerance is not None and not (math.isfinite(side_tolerance) and side_tolerance >= 0.0):
        raise ValueError("side_tolerance must be non-negative")
    if not (math.isfinite(magnification) and magnification > 0.0):
        raise ValueError("magnification must be positive")

    with _open_post(case_dir) as post:
        if f"disp_{time_step:04d}" not in post:
            raise ValueError(f"time step {time_step} is not in the file {post.filename}")
        coordinates = np.asarray(post["v_elem_coord"], dtype=np.float64)
        moves = magnification * np.asarray(post[f"disp_{time_step:04d}"], dtype=np.float64)
        opening = np.asarray(post[f"crack_open_{time_step:04d}"], dtype=np.float64).reshape(-1)
        count = int(np.asarray(post["nSurfaces_per_time_step"]).reshape(-1)[time_step])
        if count == 0:
            raise ValueError(f"there are no broken faces at time step {time_step}")
        stream = np.asarray(post["vs_broken_connect"], dtype=np.int64).reshape(-1)
        records = _records(stream.tolist(), count, "vs_broken_connect")
        wanted = {record[0] for record in records}
        centres = _element_centres(post, coordinates, wanted)

    box = _box(case_dir, bounding_box, coordinates)
    extent = float(np.max(box[1] - box[0]))
    nodes = np.unique(np.concatenate(records))
    if nodes[0] < 0 or nodes[-1] >= len(coordinates):
        raise ValueError("vs_broken_connect points outside v_elem_coord")
    points, label = _merge_points(coordinates[nodes], 1.0e-9 * extent)
    number = dict(zip(nodes.tolist(), label.tolist(), strict=True))

    # Bring the copies of each face together: they have the same corner points.
    copies: dict[tuple[int, ...], list[int]] = {}
    degenerate = 0
    for index, record in enumerate(records):
        key = tuple(sorted({number[node] for node in record}))
        if len(key) < 3:
            degenerate += 1
            continue
        copies.setdefault(key, []).append(index)

    vertices = list(points)
    faces: list[tuple[int, int, int]] = []
    gaps: list[tuple[float, float, float]] = []
    unpaired = touching = partly = 0
    for members in copies.values():
        first = records[members[0]]
        # Keep one node per corner point, in the order of the polygon.
        corner = {number[node]: node for node in first}
        ids, own = list(corner), list(corner.values())
        polygon = points[ids]
        vector = _polygon_vector(polygon)
        area = float(np.linalg.norm(vector))
        if area <= 1.0e-12 * float(np.max(np.ptp(polygon, axis=0))) ** 2:
            degenerate += 1
            continue
        if len(members) == 2:
            second = records[members[1]]
            partner = {number[node]: node for node in second}
            jump = (moves[[partner[i] for i in ids]] - moves[own]) @ (vector / area)
            if centres is not None:
                side = float((centres[second[0]] - centres[first[0]]) @ vector)
                gap = jump if side > 0.0 else -jump
            elif opening[members[0]] > 0.0:
                gap = jump if jump.mean() > 0.0 else -jump
            else:
                gap = np.zeros(len(ids))
        else:
            unpaired += 1
            gap = np.full(len(ids), magnification * float(np.max(opening[members])))
        # Overlap stays negative until the mesh is final: then refining sharpens
        # the line between contact and opening inside a partly touching face.
        touching += bool(gap.max() < contact_gap)
        partly += bool(gap.min() < -contact_gap and gap.max() >= contact_gap)
        if len(ids) == 3:
            faces.append(tuple(ids))
            gaps.append(tuple(gap))
            continue
        # A fan around the middle: the gap varies evenly, so its mean belongs there.
        middle = len(vertices)
        vertices.append(polygon.mean(axis=0))
        centre_gap = float(gap.mean())
        for a in range(len(ids)):
            b = (a + 1) % len(ids)
            faces.append((ids[a], ids[b], middle))
            gaps.append((gap[a], gap[b], centre_gap))
    if not faces:
        raise ValueError(f"all broken faces at time step {time_step} have zero area")

    columns = list(_ORIENTATIONS[orientation])
    box = box[:, columns]
    used, face_array = np.unique(np.asarray(faces, dtype=np.int64), return_inverse=True)
    repeat = [0, 1, 2, 2]
    network = CrackNetwork(
        np.asarray(vertices)[used][:, columns],
        face_array.reshape(-1, 3)[:, repeat],
        np.asarray(gaps, dtype=np.float64)[:, repeat],
    )

    axis = "xyz".index(flow_direction[1])
    ends = box[:, axis] if flow_direction[0] == "+" else box[::-1, axis]
    tolerance = 1.0e-6 * extent if side_tolerance is None else float(side_tolerance)
    edges, _, counts = network.edge_table()
    tags, shared_side_edges = {}, 0
    for name, value in zip(("inlet", "outlet"), ends, strict=True):
        on_side = _on_plane(network, axis, float(value), tolerance)[edges].all(axis=1)
        tags[name] = edges[on_side & (counts == 1)]
        shared_side_edges += int(np.count_nonzero(on_side & (counts > 1)))
    network = CrackNetwork(network.vertices, network.faces, network.gap, tags)
    hanging = _hanging_points(network, 1.0e-9 * extent)

    if max_edge is not None:
        network = refine_network(network, max_edge)
    network = cut_round_holes(network, holes, segments=hole_segments)
    gap = np.where(network.gap < contact_gap, 0.0, network.gap)
    network = replace(network, gap=gap).validate()

    areas, face_gaps = network.face_areas(), network.face_gaps()
    open_path = _open_path(network)
    warnings = []
    if unpaired:
        warnings.append(
            f"{unpaired} broken faces have no partner; their gap is crack_open, "
            "which includes sliding."
        )
    if degenerate:
        warnings.append(f"{degenerate} broken face records without area were left out.")
    if hanging:
        warnings.append(f"{hanging} points lie inside the edge of another face: not connected.")
    if shared_side_edges:
        warnings.append(
            f"{shared_side_edges} edges on the inlet or outlet side join two or more faces "
            "and could not be tagged."
        )
    if not open_path:
        warnings.append("there is no open path from inlet to outlet.")
    report: dict[str, object] = {
        "time_step": time_step,
        "broken_faces": len(copies),
        "touching_broken_faces": touching,
        "partly_touching_broken_faces": partly,
        "network_faces": len(network.faces),
        "network_vertices": len(network.vertices),
        "components": int(network.component_labels().max()) + 1,
        "junction_edges": len(network.junction_edges()),
        "total_area_m2": float(areas.sum()),
        "open_area_m2": float(areas[face_gaps > 0.0].sum()),
        "void_volume_m3": network.void_volume(),
        "open_path": open_path,
        "warnings": warnings,
    }
    return DeapCrackNetwork(network, report)


# --------------------------------------------------------------------------- sealed edges
def reopen_sealed_edges(
    x: np.ndarray,
    y: np.ndarray,
    zmin: np.ndarray,
    zmax: np.ndarray,
    data_range: Sequence[float],
    crack_range: Sequence[float],
) -> np.ndarray:
    """Upper wall with the falsely sealed edge rows and columns opened again.

    The surface fit closes every grid point outside ``data_range`` (``xmin, xmax,
    ymin, ymax`` of the displaced crack points).  Of those, only points inside
    ``crack_range``, the same limits before displacement, are repaired: there the
    crack exists and merely moved off the grid point.  They take the opening of
    the nearest row or column inside the data, so next to real contact they stay
    closed.  All other points, contact included, keep their value.
    """

    x, y = np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)
    if x.ndim == 1 and y.ndim == 1:
        x, y = np.meshgrid(x, y)
    zmin, zmax = np.asarray(zmin, dtype=np.float64), np.asarray(zmax, dtype=np.float64)
    if not x.shape == y.shape == zmin.shape == zmax.shape or x.ndim != 2:
        raise ValueError("reopen_sealed_edges: x, y, zmin and zmax need the same grid shape")

    def nearest_inside(axis: np.ndarray, data: Sequence[float], crack: Sequence[float]):
        inside = np.flatnonzero((axis >= data[0]) & (axis <= data[1]))
        if inside.size == 0:
            raise ValueError("reopen_sealed_edges: no grid line lies inside data_range")
        slack = 1.0e-9 * float(np.ptp(axis))
        allowed = (axis >= crack[0] - slack) & (axis <= crack[1] + slack)
        source = np.clip(np.arange(axis.size), inside[0], inside[-1])
        return source, allowed, source != np.arange(axis.size)

    source_x, allowed_x, outside_x = nearest_inside(x[0], data_range[:2], crack_range[:2])
    source_y, allowed_y, outside_y = nearest_inside(y[:, 0], data_range[2:], crack_range[2:])
    sealed = (outside_x[None, :] | outside_y[:, None]) & allowed_x[None, :] & allowed_y[:, None]
    opening = (zmax - zmin)[np.ix_(source_y, source_x)]
    return np.where(sealed & (zmax == zmin), zmin + opening, zmax)


def repair_sealed_edges(
    config: SurfaceConfig, result: SurfaceResult, *, side_tolerance: float = 1.0e-3
) -> SurfaceResult:
    """Copy of a fitted surface with falsely sealed edges open; the fit is unchanged.

    The undeformed crack points are read again from ``deap_post.h5`` to tell a
    crack that moved off the edge from one that ends before it.  A crack that ends
    within ``side_tolerance`` (share of the grid length) of a side reaches it: a
    round specimen is made of flat facets, which stay slightly inside its box.
    """

    if not (math.isfinite(side_tolerance) and 0.0 <= side_tolerance < 1.0):
        raise ValueError("side_tolerance must be at least 0 and below 1")
    with _open_post(config.case_dir) as post:
        coordinates = np.asarray(post["v_elem_coord"], dtype=np.float64)
    columns = list(_ORIENTATIONS[config.orientation])
    nodes = np.unique(coordinates[:, columns], axis=0)[result.component.node_ids]
    data_range = (
        float(result.fit_x.min()),
        float(result.fit_x.max()),
        float(result.fit_y.min()),
        float(result.fit_y.max()),
    )
    crack_range: list[float] = []
    for axis, line in enumerate((result.x[0], result.y[:, 0])):
        low, high = float(nodes[:, axis].min()), float(nodes[:, axis].max())
        start, stop = float(line.min()), float(line.max())
        slack = side_tolerance * (stop - start)
        crack_range.append(min(low, start) if low - start <= slack else low)
        crack_range.append(max(high, stop) if stop - high <= slack else high)
    z_max = reopen_sealed_edges(
        result.x, result.y, result.z_min, result.z_max, data_range, crack_range
    )
    reopened = int(np.count_nonzero(z_max != result.z_max))
    return replace(
        result, z_max=z_max, metadata={**result.metadata, "reopened_edge_points": reopened}
    )
