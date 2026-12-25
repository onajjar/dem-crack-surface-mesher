"""Crack mid-surface network: the geometry shared by the network flow solvers.

A crack is a set of quadrilateral or triangular faces in 3D with the wall-normal
gap at every face corner.  Unlike the ``(ny, nx)`` grids of the project it can
branch, cross itself, overhang, contain holes and touch.  All lengths are metres.

* A triangle repeats its last vertex (and that corner's gap).
* The gap belongs to the face corner, not to the vertex: two branches that meet
  in a vertex may have different gaps there.  Zero means the walls touch.
* An edge used by one face is a boundary edge.  It is a closed wall unless it is
  tagged ``inlet``, ``outlet`` or ``hole:<name>``.
* An edge used by three or more faces is a junction: one pressure, mass conserved.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

FLOW_DIRECTIONS = ("+y", "-y", "+x", "-x")


def _array(values: object, dtype: type, empty_width: int) -> np.ndarray:
    array = np.asarray(values)
    if array.size == 0:
        return np.empty((0, empty_width), dtype=dtype)
    if dtype is np.int64 and not np.issubdtype(array.dtype, np.integer):
        raise ValueError("CrackNetwork: faces and edge tags must hold integer vertex numbers.")
    return array.astype(dtype)


@dataclass(frozen=True)
class CrackNetwork:
    """Mid-surface faces, corner gaps and tagged boundary edges (SI units)."""

    vertices: np.ndarray
    faces: np.ndarray
    gap: np.ndarray
    edge_tags: dict[str, np.ndarray] = field(default_factory=dict)

    def __post_init__(self) -> None:
        object.__setattr__(self, "vertices", _array(self.vertices, np.float64, 3))
        object.__setattr__(self, "faces", _array(self.faces, np.int64, 4))
        object.__setattr__(self, "gap", _array(self.gap, np.float64, 4))
        if not isinstance(self.edge_tags, Mapping):
            raise ValueError("CrackNetwork: edge_tags must map tag names to (K, 2) arrays.")
        tags = {str(name): _array(edges, np.int64, 2) for name, edges in self.edge_tags.items()}
        object.__setattr__(self, "edge_tags", tags)

    @classmethod
    def from_surface(cls, x, y, zmin, zmax, flow_direction: str = "+y") -> CrackNetwork:
        """See :func:`from_surface`."""

        return from_surface(x, y, zmin, zmax, flow_direction)

    # ---------------------------------------------------------------- topology
    @property
    def is_triangle(self) -> np.ndarray:
        return self.faces[:, 2] == self.faces[:, 3]

    def edge_table(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``(edges (E, 2), face_edges (M, 4), face_count (E,))``.

        ``face_edges[i, j]`` is the edge from corner ``j`` to corner ``j + 1`` of
        face ``i``; the missing side ``2`` of a triangle is ``-1``.  The vertex
        numbers of an edge are in ascending order.
        """

        sides = np.stack((self.faces, np.roll(self.faces, -1, axis=1)), axis=2).reshape(-1, 2)
        real = sides[:, 0] != sides[:, 1]
        edges, inverse, counts = np.unique(
            np.sort(sides[real], axis=1), axis=0, return_inverse=True, return_counts=True
        )
        face_edges = np.full(len(sides), -1, dtype=np.int64)
        face_edges[real] = np.asarray(inverse).reshape(-1)
        return edges, face_edges.reshape(-1, 4), counts

    def boundary_edges(self) -> np.ndarray:
        """Edges used by exactly one face, ``(K, 2)``."""

        edges, _, counts = self.edge_table()
        return edges[counts == 1]

    def junction_edges(self) -> np.ndarray:
        """Edges shared by three or more faces, ``(K, 2)``."""

        edges, _, counts = self.edge_table()
        return edges[counts >= 3]

    def component_labels(self, active: np.ndarray | None = None) -> np.ndarray:
        """Number of the edge-connected piece each face belongs to.

        Faces outside the boolean mask ``active`` do not connect and get ``-1``.
        Faces that only share a vertex are not connected: no flow passes a point.
        """

        count = len(self.faces)
        keep = np.ones(count, dtype=bool) if active is None else np.asarray(active, dtype=bool)
        edges, face_edges, _ = self.edge_table()
        face, side = np.nonzero((face_edges >= 0) & keep[:, None])
        links = (np.ones(face.size), (face, count + face_edges[face, side]))
        size = count + len(edges)
        _, raw = connected_components(coo_matrix(links, shape=(size, size)), directed=False)
        labels = np.full(count, -1, dtype=np.int64)
        labels[keep] = np.unique(raw[:count][keep], return_inverse=True)[1]
        return labels

    # ---------------------------------------------------------------- measures
    def _vector_areas(self) -> np.ndarray:
        a, b, c, d = np.moveaxis(self.vertices[self.faces], 1, 0)
        return 0.5 * np.cross(c - a, d - b)

    def face_areas(self) -> np.ndarray:
        return np.linalg.norm(self._vector_areas(), axis=1)

    def face_normals(self) -> np.ndarray:
        """Unit normals; their sign follows the corner order and carries no meaning."""

        vectors = self._vector_areas()
        return vectors / np.linalg.norm(vectors, axis=1)[:, None]

    def face_gaps(self) -> np.ndarray:
        """Mean of the three or four corner gaps of every face."""

        total = np.sum(self.gap, axis=1)
        return np.where(self.is_triangle, (total - self.gap[:, 3]) / 3.0, total / 4.0)

    def void_volume(self) -> float:
        """Sum of face area times mean corner gap."""

        return float(np.sum(self.face_areas() * self.face_gaps()))

    # -------------------------------------------------------------- validation
    def validate(self) -> CrackNetwork:
        """Return the network itself or raise ``ValueError`` naming the first problem."""

        def fail(message: str) -> None:
            raise ValueError(f"CrackNetwork: {message}")

        if self.vertices.ndim != 2 or self.vertices.shape[1] != 3:
            fail(f"vertices must have shape (N, 3), not {self.vertices.shape}.")
        if self.faces.ndim != 2 or self.faces.shape[1] != 4:
            fail(f"faces must have shape (M, 4), not {self.faces.shape}.")
        if len(self.faces) == 0:
            fail("there are no faces.")
        if self.gap.shape != self.faces.shape:
            fail(f"gap must have shape {self.faces.shape}, not {self.gap.shape}.")
        if not np.isfinite(self.vertices).all():
            fail("vertices contains non-finite values.")
        if not np.isfinite(self.gap).all():
            fail("gap contains non-finite values.")
        if np.any(self.gap < 0.0):
            face = int(np.flatnonzero(np.any(self.gap < 0.0, axis=1))[0])
            fail(f"face {face} has a negative gap; use 0 where the walls touch.")
        if self.faces.min() < 0 or self.faces.max() >= len(self.vertices):
            fail("faces points outside the vertex list.")

        ordered = np.sort(self.faces, axis=1)
        repeats = np.count_nonzero(np.diff(ordered, axis=1) == 0, axis=1)
        wrong = np.flatnonzero(repeats != self.is_triangle)
        if wrong.size:
            fail(
                f"face {int(wrong[0])} repeats a vertex; only a triangle may, "
                "and only its last one."
            )
        uneven = np.flatnonzero(self.is_triangle & (self.gap[:, 2] != self.gap[:, 3]))
        if uneven.size:
            fail(f"triangle face {int(uneven[0])} must repeat the gap of its last vertex.")
        # Sort triangles by their three distinct vertices, whichever one is repeated.
        keys = self.faces.copy()
        keys[self.is_triangle, 3] = -1
        _, twins = np.unique(np.sort(keys, axis=1), axis=0, return_counts=True)
        if np.any(twins > 1):
            fail("two faces have the same vertices.")
        used = np.zeros(len(self.vertices), dtype=bool)
        used[self.faces] = True
        if not used.all():
            fail(f"vertex {int(np.flatnonzero(~used)[0])} is not used by any face.")
        corners = self.vertices[self.faces]
        size = np.max(np.ptp(corners, axis=1), axis=1)
        flat = np.flatnonzero(self.face_areas() <= 1.0e-12 * size**2)
        if flat.size:
            fail(f"face {int(flat[0])} has zero area.")

        boundary = {tuple(edge) for edge in self.boundary_edges().tolist()}
        seen: dict[tuple[int, int], str] = {}
        for name, edges in self.edge_tags.items():
            if name not in ("inlet", "outlet") and not (
                name.startswith("hole:") and name[len("hole:") :].strip()
            ):
                fail(f"unknown edge tag {name!r}; use 'inlet', 'outlet' or 'hole:<name>'.")
            if edges.ndim != 2 or edges.shape[1] != 2:
                fail(f"edge tag {name!r} must have shape (K, 2), not {edges.shape}.")
            for edge in np.sort(edges, axis=1).tolist():
                key = (edge[0], edge[1])
                if key not in boundary:
                    fail(f"edge {key} tagged {name!r} is not a boundary edge.")
                if key in seen:
                    fail(f"edge {key} is tagged twice ({seen[key]!r} and {name!r}).")
                seen[key] = name
        return self


def _axis(values: object, along_columns: bool, label: str) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    if array.ndim == 2:
        line = array[0] if along_columns else array[:, 0]
        full = line[None, :] if along_columns else line[:, None]
        if not np.allclose(array, full, rtol=1.0e-10, atol=1.0e-9 * max(np.ptp(line), 1e-300)):
            raise ValueError(f"from_surface: the {label} grid is not rectilinear.")
        array = line
    if array.ndim != 1 or array.size < 2:
        raise ValueError(f"from_surface: {label} must be an axis or a matrix with 2+ points.")
    steps = np.diff(array)
    if not np.isfinite(array).all():
        raise ValueError(f"from_surface: {label} contains non-finite values.")
    if not (np.all(steps > 0.0) or np.all(steps < 0.0)):
        raise ValueError(f"from_surface: the {label} axis must be strictly monotonic.")
    return array


def from_surface(x, y, zmin, zmax, flow_direction: str = "+y") -> CrackNetwork:
    """One quad per grid cell of the project's ``(ny, nx)`` wall pair.

    ``x`` and ``y`` are matrices or axes; vertex ``iy * nx + ix`` is grid point
    ``[iy, ix]``.  As in the LCL solver, overlap counts as contact (gap 0, lower
    wall kept) and the vertical opening is divided by
    ``sqrt(1 + |grad z_mid|^2)`` of the cell to get the wall-normal gap.
    """

    if flow_direction not in FLOW_DIRECTIONS:
        raise ValueError(f"from_surface: flow_direction must be one of {FLOW_DIRECTIONS}.")
    x_axis, y_axis = _axis(x, True, "x"), _axis(y, False, "y")
    lower, upper = np.asarray(zmin, dtype=np.float64), np.asarray(zmax, dtype=np.float64)
    shape = (y_axis.size, x_axis.size)
    if lower.shape != shape or upper.shape != shape:
        raise ValueError(
            f"from_surface: zmin {lower.shape} and zmax {upper.shape} must both have "
            f"the grid shape {shape}."
        )
    if not (np.isfinite(lower).all() and np.isfinite(upper).all()):
        raise ValueError("from_surface: zmin or zmax contains non-finite values.")

    opening = np.clip(upper - lower, 0.0, None)
    mid = lower + 0.5 * opening
    grid_x, grid_y = np.meshgrid(x_axis, y_axis)
    vertices = np.column_stack((grid_x.ravel(), grid_y.ravel(), mid.ravel()))
    number = np.arange(mid.size, dtype=np.int64).reshape(shape)

    def corners(values: np.ndarray) -> np.ndarray:
        cells = (values[:-1, :-1], values[:-1, 1:], values[1:, 1:], values[1:, :-1])
        return np.stack(cells, axis=2).reshape(-1, 4)

    z = corners(mid)
    dx = np.tile(np.diff(x_axis), y_axis.size - 1)
    dy = np.repeat(np.diff(y_axis), x_axis.size - 1)
    slope_x = 0.5 * (z[:, 1] - z[:, 0] + z[:, 2] - z[:, 3]) / dx
    slope_y = 0.5 * (z[:, 3] - z[:, 0] + z[:, 2] - z[:, 1]) / dy
    gap = corners(opening) / np.sqrt(1.0 + slope_x**2 + slope_y**2)[:, None]

    def side(line: np.ndarray) -> np.ndarray:
        return np.column_stack((line[:-1], line[1:]))

    along_x = flow_direction.endswith("x")
    axis = x_axis if along_x else y_axis
    ends = (number[:, 0], number[:, -1]) if along_x else (number[0], number[-1])
    if (axis[0] > axis[-1]) != flow_direction.startswith("-"):
        ends = ends[::-1]
    tags = {"inlet": side(ends[0]), "outlet": side(ends[1])}
    return CrackNetwork(vertices, corners(number), gap, tags)
