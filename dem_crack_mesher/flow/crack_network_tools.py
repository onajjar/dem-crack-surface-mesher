"""Refine a :class:`CrackNetwork` and cut round holes in it.

Both work edge by edge, so faces that share an edge stay matched, also where
three or more of them meet.  Quads are first cut into two triangles; that is
exact for flat quads with an evenly varying gap.  Every new point then lies on
an existing edge with the gap interpolated per face, so refining changes neither
the shape nor the area nor the void volume.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

import numpy as np

from .crack_network import CrackNetwork

_AXES = {"x": (1, 2), "y": (0, 2), "z": (0, 1)}
# A crossing closer than this fraction of its edge to a vertex uses the vertex.
_SNAP = 0.02


@dataclass(frozen=True)
class RoundHole:
    """A cylinder through the crack along ``axis``.

    ``center`` holds the two coordinates across the axis in the order x, y, z:
    ``(x, y)`` for the default axis ``z``.
    """

    name: str
    center: tuple[float, float]
    radius: float
    axis: str = "z"

    def validate(self) -> None:
        if not str(self.name).strip():
            raise ValueError("RoundHole: the name must not be empty.")
        if self.axis not in _AXES:
            raise ValueError("RoundHole: axis must be 'x', 'y' or 'z'.")
        if np.shape(self.center) != (2,) or not np.isfinite(self.center).all():
            raise ValueError(f"RoundHole {self.name!r}: center must be two finite numbers.")
        if not (np.isfinite(self.radius) and self.radius > 0.0):
            raise ValueError(f"RoundHole {self.name!r}: radius must be positive.")


def triangulate(network: CrackNetwork) -> CrackNetwork:
    """Cut every quad along its shorter diagonal."""

    quad = ~network.is_triangle
    faces, gap = network.faces[quad], network.gap[quad]
    points = network.vertices[faces]
    first = np.linalg.norm(points[:, 2] - points[:, 0], axis=1)
    second = np.linalg.norm(points[:, 3] - points[:, 1], axis=1)
    turn = (np.arange(4)[None, :] + (second < first)[:, None]) % 4
    faces, gap = np.take_along_axis(faces, turn, 1), np.take_along_axis(gap, turn, 1)
    halves = ([0, 1, 2, 2], [0, 2, 3, 3])
    return CrackNetwork(
        network.vertices,
        np.vstack((network.faces[~quad], *(faces[:, half] for half in halves))),
        np.vstack((network.gap[~quad], *(gap[:, half] for half in halves))),
        network.edge_tags,
    )


def _rows(edges: np.ndarray, wanted: np.ndarray) -> np.ndarray:
    """Row of each wanted edge in the sorted unique ``edges``."""

    base = int(max(edges.max(), wanted.max(initial=0))) + 1
    wanted = np.sort(wanted, axis=1)
    return np.searchsorted(edges[:, 0] * base + edges[:, 1], wanted[:, 0] * base + wanted[:, 1])


def _split(network: CrackNetwork, table: tuple, where: np.ndarray) -> CrackNetwork:
    """Split the edges with a finite position ``where`` (0 to 1 from the lower vertex)."""

    edges, face_edges, _ = table
    marked = np.isfinite(where)
    middle = np.full(len(edges), -1, dtype=np.int64)
    middle[marked] = len(network.vertices) + np.arange(np.count_nonzero(marked))
    ends = network.vertices[edges[marked]]
    fraction = where[marked, None]
    vertices = np.vstack((network.vertices, (1 - fraction) * ends[:, 0] + fraction * ends[:, 1]))

    corner = network.faces[:, :3]
    sides = face_edges[:, [0, 1, 3]]
    corner_gap = network.gap[:, :3]
    following, next_gap = np.roll(corner, -1, axis=1), np.roll(corner_gap, -1, axis=1)
    part = where[sides]
    part = np.where(corner < following, part, 1.0 - part)
    # Columns 0-2: the corners; columns 3-5: the split points of the sides after them.
    ids = np.hstack((corner, middle[sides]))
    gaps = np.hstack((corner_gap, (1.0 - part) * corner_gap + part * next_gap))
    split = marked[sides]
    number = split.sum(axis=1)

    new_faces, new_gaps = [ids[number == 0][:, :3]], [gaps[number == 0][:, :3]]

    def emit(rows: np.ndarray, turn: np.ndarray, pieces: tuple[tuple[int, int, int], ...]) -> None:
        order = (np.arange(3)[None, :] + turn[:, None]) % 3
        order = np.hstack((order, order + 3))
        row_ids = np.take_along_axis(ids[rows], order, axis=1)
        row_gaps = np.take_along_axis(gaps[rows], order, axis=1)
        for piece in pieces:
            new_faces.append(row_ids[:, piece])
            new_gaps.append(row_gaps[:, piece])

    one = np.flatnonzero(number == 1)
    emit(one, np.argmax(split[one], axis=1), ((0, 3, 2), (3, 1, 2)))
    two = np.flatnonzero(number == 2)
    turn = (np.argmin(split[two], axis=1) + 1) % 3
    order = (np.arange(3)[None, :] + turn[:, None]) % 3
    points = vertices[np.take_along_axis(ids[two], np.hstack((order, order + 3)), axis=1)]
    direct = np.linalg.norm(points[:, 0] - points[:, 4], axis=1)
    other = np.linalg.norm(points[:, 3] - points[:, 2], axis=1)
    short = direct <= other
    emit(two[short], turn[short], ((3, 1, 4), (0, 3, 4), (0, 4, 2)))
    emit(two[~short], turn[~short], ((3, 1, 4), (0, 3, 2), (3, 4, 2)))
    three = np.flatnonzero(number == 3)
    emit(three, np.zeros(three.size, dtype=int), ((0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5)))

    tags = {}
    for name, tagged in network.edge_tags.items():
        cut = middle[_rows(edges, tagged)] if len(tagged) else np.empty(0, dtype=np.int64)
        whole = cut < 0
        tags[name] = np.vstack(
            (
                tagged[whole],
                np.column_stack((tagged[~whole, 0], cut[~whole])),
                np.column_stack((cut[~whole], tagged[~whole, 1])),
            )
        )
    faces, gap = np.vstack(new_faces), np.vstack(new_gaps)
    repeat = [0, 1, 2, 2]
    return CrackNetwork(vertices, faces[:, repeat], gap[:, repeat], tags)


def _refine(network: CrackNetwork, allowed) -> CrackNetwork:
    """Halve edges longer than ``allowed(ends, length)`` until none is left."""

    for _ in range(60):
        table = network.edge_table()
        edges, face_edges, _ = table
        ends = network.vertices[edges]
        length = np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1)
        marked = length > allowed(ends, length)
        if not marked.any():
            return network
        # A face with a split edge also splits its longest edge: this keeps angles bounded.
        sides = face_edges[:, [0, 1, 3]]
        longest = sides[np.arange(len(sides)), np.argmax(length[sides], axis=1)]
        while True:
            extra = longest[marked[sides].any(axis=1)]
            if marked[extra].all():
                break
            marked[extra] = True
        network = _split(network, table, np.where(marked, 0.5, np.nan))
    raise ValueError("refinement did not finish; the requested edge length is far too small.")


def refine_network(network: CrackNetwork, max_edge: float) -> CrackNetwork:
    """Triangulate and halve edges until none is longer than ``max_edge`` metres."""

    if not (np.isfinite(max_edge) and max_edge > 0.0):
        raise ValueError("refine_network: max_edge must be positive.")
    limit = float(max_edge) * (1.0 + 1.0e-12)
    return _refine(triangulate(network), lambda ends, length: limit)


def _keep_faces(network: CrackNetwork, keep: np.ndarray) -> CrackNetwork:
    """Drop faces, vertices without a face and tags of edges that are gone."""

    faces = network.faces[keep]
    used = np.unique(faces)
    number = np.full(len(network.vertices), -1, dtype=np.int64)
    number[used] = np.arange(used.size)
    tags = {name: number[edges] for name, edges in network.edge_tags.items()}
    trimmed = CrackNetwork(network.vertices[used], number[faces], network.gap[keep], {})
    present = {tuple(edge) for edge in trimmed.boundary_edges().tolist()}
    kept = {
        name: edges[[tuple(edge) in present for edge in np.sort(edges, axis=1).tolist()]]
        if len(edges)
        else edges
        for name, edges in tags.items()
    }
    return CrackNetwork(trimmed.vertices, trimmed.faces, trimmed.gap, kept)


def _cut(network: CrackNetwork, hole: RoundHole, segments: int) -> CrackNetwork:
    across = list(_AXES[hole.axis])
    center, radius = np.asarray(hole.center, dtype=float), float(hole.radius)
    size = 2.0 * np.pi * radius / segments

    def allowed(ends: np.ndarray, length: np.ndarray) -> np.ndarray:
        start = ends[:, 0][:, across] - center
        step = (ends[:, 1] - ends[:, 0])[:, across]
        square = np.maximum(np.sum(step * step, axis=1), 1.0e-300)
        nearest = np.clip(-np.sum(start * step, axis=1) / square, 0.0, 1.0)
        closest = np.linalg.norm(start + nearest[:, None] * step, axis=1)
        farthest = np.maximum(np.linalg.norm(start, axis=1), np.linalg.norm(start + step, axis=1))
        # Distance to the rim, 0 when the edge crosses it; inside, size does not matter.
        distance = np.where(farthest < radius, np.inf, np.maximum(closest - radius, 0.0))
        return size + 0.5 * distance

    network = _refine(network, allowed)
    table = network.edge_table()
    edges = table[0]
    points = network.vertices[:, across] - center
    level = np.linalg.norm(points, axis=1) - radius
    start, step = points[edges[:, 0]], points[edges[:, 1]] - points[edges[:, 0]]

    crossing = level[edges[:, 0]] * level[edges[:, 1]] < 0.0
    a = np.sum(step * step, axis=1)
    b = np.sum(start * step, axis=1)
    c = np.sum(start * start, axis=1) - radius**2
    root = np.sqrt(np.maximum(b * b - a * c, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        # Leaving the circle is the larger root, entering it the smaller one.
        where = np.where(level[edges[:, 0]] < 0.0, -b + root, -b - root) / a
    where[~crossing] = np.nan
    on_rim = np.abs(level) <= 1.0e-12 * radius
    on_rim[edges[crossing & (where < _SNAP), 0]] = True
    on_rim[edges[crossing & (where > 1.0 - _SNAP), 1]] = True
    where[on_rim[edges].any(axis=1)] = np.nan

    old_count = len(network.vertices)
    network = _split(network, table, where)
    level = np.where(on_rim, 0.0, level)
    level = np.r_[level, np.zeros(len(network.vertices) - old_count)]
    keep = np.any(level[network.faces] > 0.0, axis=1)
    if keep.all():
        raise ValueError(f"hole {hole.name!r} does not meet the crack.")
    if not keep.any():
        raise ValueError(f"hole {hole.name!r} removes the whole crack.")

    # The rim is where a removed face met a kept one.
    edges, face_edges, _ = network.edge_table()
    removed_sides, kept_sides = face_edges[~keep][:, [0, 1, 3]], face_edges[keep][:, [0, 1, 3]]
    rim = edges[np.intersect1d(removed_sides, kept_sides)]
    if len(rim) == 0:
        raise ValueError(f"hole {hole.name!r} does not meet the crack.")
    tags = {**network.edge_tags, f"hole:{hole.name}": rim}
    return _keep_faces(CrackNetwork(network.vertices, network.faces, network.gap, tags), keep)


def cut_round_holes(
    network: CrackNetwork, holes: Iterable[RoundHole], *, segments: int = 48
) -> CrackNetwork:
    """Remove what lies inside the holes and tag each rim ``hole:<name>``.

    The mesh is refined to about ``segments`` edges around each rim and grows
    coarser with the distance.  A hole cuts every sheet it meets.
    """

    holes = list(holes)
    if segments < 8:
        raise ValueError("cut_round_holes: segments must be at least 8.")
    for index, hole in enumerate(holes):
        hole.validate()
        if f"hole:{hole.name}" in network.edge_tags:
            raise ValueError(f"cut_round_holes: the hole name {hole.name!r} is already used.")
        for other in holes[:index]:
            if other.name == hole.name:
                raise ValueError(f"cut_round_holes: the hole name {hole.name!r} is used twice.")
            apart = np.hypot(*(np.subtract(hole.center, other.center)))
            if hole.axis == other.axis and apart <= hole.radius + other.radius:
                raise ValueError(f"holes {other.name!r} and {hole.name!r} overlap.")
    if holes:
        network = triangulate(network)
    for hole in holes:
        network = _cut(network, hole, segments)
    return network
