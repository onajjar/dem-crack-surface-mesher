"""Crack-surface grids and hole shapes used by the Python mesher.

Loading the fitted surface CSV files, interpolating a surface at new points,
hole shapes (circle, rectangle, triangle, regular polygon) and the rings of
boundary points around them, radial layer grading, and the NASTRAN number
format shared by the BDF writers.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np


@dataclass(frozen=True)
class HoleGeometry:
    """One supported star-shaped internal boundary in the XY plane."""

    shape: str
    cx: float
    cy: float
    radius: float | None = None
    width: float | None = None
    height: float | None = None
    side_length: float | None = None
    sides: int | None = None
    rotation_degrees: float = 0.0

    @property
    def selection_radius(self) -> float:
        """Radius of a conservative square used by the preserved DGIBI."""

        if self.shape == "circle":
            return float(self.radius)
        if self.shape == "rectangle":
            return 0.5 * float(np.hypot(self.width, self.height))
        if self.shape == "triangle":
            return float(self.side_length) / np.sqrt(3.0)
        return float(self.radius)


@dataclass(frozen=True)
class HoleRing:
    """Counter-clockwise outer and projected inner boundaries for one hole."""

    hole_index: int
    outer_xy: np.ndarray
    xy: np.ndarray
    geometry: HoleGeometry


# Backwards-compatible public name retained for callers written for circles.
CircleRing = HoleRing


def _load_matrix(path: Path) -> np.ndarray:
    try:
        values = np.loadtxt(path, delimiter=",", dtype=float)
    except ValueError as exc:
        raise ValueError(f"Could not read numeric CSV data from {path}.") from exc
    values = np.atleast_2d(values)
    if values.ndim != 2 or min(values.shape) < 2:
        raise ValueError(f"{path} must contain a 2D grid with at least 2 rows and 2 columns.")
    if not np.isfinite(values).all():
        raise ValueError(f"{path} contains non-finite values.")
    return values


def load_surface_csvs(
    csv_x: Path, csv_y: Path, csv_zmin: Path, csv_zmax: Path
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load and validate the four equally shaped structured-grid CSV files."""

    x = _load_matrix(csv_x)
    y = _load_matrix(csv_y)
    zmin = _load_matrix(csv_zmin)
    zmax = _load_matrix(csv_zmax)
    expected_shape = x.shape
    for label, values in (("y", y), ("zmin", zmin), ("zmax", zmax)):
        if values.shape != expected_shape:
            raise ValueError(
                f"CSV grids must have one shape; x is {expected_shape} but {label} is {values.shape}."
            )
    return x, y, zmin, zmax


def _quantized_xy(x: float, y: float, tolerance: float) -> tuple[int, int]:
    return (int(round(x / tolerance)), int(round(y / tolerance)))


def normalize_hole_geometry(hole: object, index: int = 1) -> HoleGeometry:
    """Validate a geometry or convert a legacy ``cx/cy/r`` circle object."""

    if isinstance(hole, HoleGeometry):
        geometry = hole
    else:
        try:
            geometry = HoleGeometry(
                shape="circle",
                cx=float(hole.cx),
                cy=float(hole.cy),
                radius=float(hole.r),
            )
        except AttributeError as exc:
            raise TypeError(
                "Each hole must be HoleGeometry or provide legacy cx, cy, and r attributes."
            ) from exc

    shape = geometry.shape.strip().lower().replace("-", "_").replace(" ", "_")
    if shape == "polygon":
        shape = "regular_polygon"
    geometry = HoleGeometry(
        shape=shape,
        cx=float(geometry.cx),
        cy=float(geometry.cy),
        radius=None if geometry.radius is None else float(geometry.radius),
        width=None if geometry.width is None else float(geometry.width),
        height=None if geometry.height is None else float(geometry.height),
        side_length=None if geometry.side_length is None else float(geometry.side_length),
        sides=None if geometry.sides is None else int(geometry.sides),
        rotation_degrees=float(geometry.rotation_degrees),
    )
    if shape not in {"circle", "rectangle", "triangle", "regular_polygon"}:
        raise ValueError(
            f"Hole {index}: shape must be circle, rectangle, triangle, or regular_polygon."
        )
    if not np.isfinite((geometry.cx, geometry.cy, geometry.rotation_degrees)).all():
        raise ValueError(f"Hole {index}: center and rotation must be finite.")
    if shape == "circle" and (
        geometry.radius is None or not np.isfinite(geometry.radius) or geometry.radius <= 0.0
    ):
        raise ValueError(f"Hole {index}: circle radius must be finite and > 0.")
    if shape == "rectangle" and (
        geometry.width is None
        or geometry.height is None
        or not np.isfinite((geometry.width, geometry.height)).all()
        or geometry.width <= 0.0
        or geometry.height <= 0.0
    ):
        raise ValueError(f"Hole {index}: rectangle width and height must be finite and > 0.")
    if shape == "triangle" and (
        geometry.side_length is None
        or not np.isfinite(geometry.side_length)
        or geometry.side_length <= 0.0
    ):
        raise ValueError(f"Hole {index}: triangle side_length must be finite and > 0.")
    if shape == "regular_polygon":
        if geometry.sides is None or geometry.sides < 3:
            raise ValueError(f"Hole {index}: regular polygon sides must be an integer >= 3.")
        if geometry.radius is None or not np.isfinite(geometry.radius) or geometry.radius <= 0.0:
            raise ValueError(f"Hole {index}: regular polygon circumradius must be finite and > 0.")
    return geometry


def parse_hole_spec(value: str, index: int = 1) -> HoleGeometry:
    """Parse one documented comma-separated INI hole specification."""

    parts = [part.strip() for part in value.split(",")]
    if len(parts) == 3:
        # Published circle-only INI files remain valid.
        cx, cy, radius = (float(part) for part in parts)
        return normalize_hole_geometry(
            HoleGeometry("circle", cx, cy, radius=radius), index
        )
    if not parts:
        raise ValueError(f"Hole {index}: empty specification.")
    shape = parts[0].lower().replace("-", "_").replace(" ", "_")
    try:
        if shape == "circle" and len(parts) == 4:
            return normalize_hole_geometry(
                HoleGeometry(shape, float(parts[1]), float(parts[2]), radius=float(parts[3])),
                index,
            )
        if shape == "rectangle" and len(parts) == 6:
            return normalize_hole_geometry(
                HoleGeometry(
                    shape,
                    float(parts[1]),
                    float(parts[2]),
                    width=float(parts[3]),
                    height=float(parts[4]),
                    rotation_degrees=float(parts[5]),
                ),
                index,
            )
        if shape == "triangle" and len(parts) == 5:
            return normalize_hole_geometry(
                HoleGeometry(
                    shape,
                    float(parts[1]),
                    float(parts[2]),
                    side_length=float(parts[3]),
                    rotation_degrees=float(parts[4]),
                ),
                index,
            )
        if shape in {"regular_polygon", "polygon"} and len(parts) == 6:
            return normalize_hole_geometry(
                HoleGeometry(
                    "regular_polygon",
                    float(parts[1]),
                    float(parts[2]),
                    radius=float(parts[4]),
                    sides=int(parts[3]),
                    rotation_degrees=float(parts[5]),
                ),
                index,
            )
    except ValueError as exc:
        raise ValueError(f"Hole {index}: invalid numeric value in '{value}'.") from exc
    raise ValueError(
        f"Hole {index}: expected circle,cx,cy,r; rectangle,cx,cy,width,height,rotation; "
        "triangle,cx,cy,side,rotation; or regular_polygon,cx,cy,sides,radius,rotation."
    )


def _polygon_vertices(geometry: HoleGeometry) -> np.ndarray:
    """Return counter-clockwise vertices relative to the hole center."""

    angle = np.deg2rad(geometry.rotation_degrees)
    if geometry.shape == "rectangle":
        half_width = 0.5 * float(geometry.width)
        half_height = 0.5 * float(geometry.height)
        vertices = np.array(
            (
                (-half_width, -half_height),
                (half_width, -half_height),
                (half_width, half_height),
                (-half_width, half_height),
            ),
            dtype=float,
        )
        cosine, sine = np.cos(angle), np.sin(angle)
        rotation = np.array(((cosine, -sine), (sine, cosine)))
        return vertices @ rotation.T
    sides = 3 if geometry.shape == "triangle" else int(geometry.sides)
    radius = (
        float(geometry.side_length) / np.sqrt(3.0)
        if geometry.shape == "triangle"
        else float(geometry.radius)
    )
    angles = angle + np.arange(sides, dtype=float) * (2.0 * np.pi / sides)
    return radius * np.column_stack((np.cos(angles), np.sin(angles)))


def hole_boundary_vertices(geometry: HoleGeometry, circle_points: int = 128) -> np.ndarray:
    """Return absolute XY vertices suitable for previews and validation plots."""

    geometry = normalize_hole_geometry(geometry)
    center = np.array((geometry.cx, geometry.cy), dtype=float)
    if geometry.shape == "circle":
        angles = np.linspace(0.0, 2.0 * np.pi, circle_points, endpoint=False)
        relative = float(geometry.radius) * np.column_stack((np.cos(angles), np.sin(angles)))
    else:
        relative = _polygon_vertices(geometry)
    return center + relative


def _project_to_hole_boundary(
    outer_points: np.ndarray,
    geometry: HoleGeometry,
    tolerance: float,
) -> np.ndarray:
    center = np.array((geometry.cx, geometry.cy), dtype=float)
    direction = outer_points - center
    distance = np.hypot(direction[:, 0], direction[:, 1])
    if np.any(distance <= tolerance):
        raise ValueError("A detected outer-boundary point is at the hole centre.")
    if geometry.shape == "circle":
        return center + float(geometry.radius) * direction / distance[:, np.newaxis]

    vertices = _polygon_vertices(geometry)
    edges = np.roll(vertices, -1, axis=0) - vertices
    ray = direction[:, np.newaxis, :]
    edge = edges[np.newaxis, :, :]
    vertex = vertices[np.newaxis, :, :]
    denominator = ray[:, :, 0] * edge[:, :, 1] - ray[:, :, 1] * edge[:, :, 0]
    valid_denominator = np.abs(denominator) > tolerance
    safe_denominator = np.where(valid_denominator, denominator, 1.0)
    ray_scale = (
        vertex[:, :, 0] * edge[:, :, 1] - vertex[:, :, 1] * edge[:, :, 0]
    ) / safe_denominator
    segment_scale = (
        vertex[:, :, 0] * ray[:, :, 1] - vertex[:, :, 1] * ray[:, :, 0]
    ) / safe_denominator
    valid = (
        valid_denominator
        & (ray_scale > tolerance)
        & (segment_scale >= -tolerance)
        & (segment_scale <= 1.0 + tolerance)
    )
    ray_scale = np.where(valid, ray_scale, np.inf)
    nearest = np.min(ray_scale, axis=1)
    if not np.isfinite(nearest).all():
        raise ValueError(f"Could not project all contour rays onto the {geometry.shape} boundary.")
    return center + nearest[:, np.newaxis] * direction


def _edge_subdivision_count(
    start: np.ndarray,
    end: np.ndarray,
    grid_locations: dict[tuple[int, int], list[tuple[int, int]]],
    *,
    nelem_x: int,
    nelem_y: int,
    tolerance: float,
) -> int:
    """Match one ordered contour edge to its structured-grid subdivision."""

    start_locations = grid_locations.get(_quantized_xy(*start, tolerance), ())
    end_locations = grid_locations.get(_quantized_xy(*end, tolerance), ())
    same_row: list[int] = []
    same_column: list[int] = []
    for start_row, start_column in start_locations:
        for end_row, end_column in end_locations:
            if start_row == end_row and start_column != end_column:
                # CR_SURF creates its source-cell side lines along table rows
                # with nelem_x, then uses REGL with nelem_y between those
                # lines.  A same-row edge is therefore subdivided by nelem_y.
                same_row.append(abs(end_column - start_column) * nelem_y)
            if start_column == end_column and start_row != end_row:
                same_column.append(abs(end_row - start_row) * nelem_x)
    if same_row or same_column:
        return min((*same_row, *same_column))

    # The angular ordering should normally connect source-grid neighbours. A
    # geometric fallback keeps mildly curvilinear/duplicated coordinate grids
    # usable while retaining the axis-specific Cast3M subdivision intent.
    delta = np.abs(end - start)
    return nelem_y if delta[0] >= delta[1] else nelem_x


def _subdivide_ordered_contour(
    points: np.ndarray,
    grid_locations: dict[tuple[int, int], list[tuple[int, int]]],
    *,
    nelem_x: int,
    nelem_y: int,
    tolerance: float,
) -> np.ndarray:
    """Insert the same edge nodes that Cast3M creates on the background grid."""

    blocks: list[np.ndarray] = []
    for index, start in enumerate(points):
        end = points[(index + 1) % len(points)]
        count = _edge_subdivision_count(
            start,
            end,
            grid_locations,
            nelem_x=nelem_x,
            nelem_y=nelem_y,
            tolerance=tolerance,
        )
        fractions = np.arange(count, dtype=float)[:, np.newaxis] / count
        blocks.append((1.0 - fractions) * start + fractions * end)
    return np.vstack(blocks)


def detect_hole_rings(
    x: np.ndarray,
    y: np.ndarray,
    holes: Sequence[object],
    *,
    tolerance: float = 1.0e-10,
    margin: float = 1.05,
    nelem_x: int = 1,
    nelem_y: int = 1,
) -> tuple[HoleRing, ...]:
    """Detect a conformal square contour and project it to each hole shape.

    ``CR_SURF`` skips a source cell when a corner falls inside a hole's
    inflated bounding square.  Its outside corners then form the rectangle
    side of the fill region. Candidate corners are de-duplicated, ordered by
    angle, subdivided exactly like the corresponding background-grid edges,
    and projected along center rays onto a circle or convex regular boundary.
    """

    if x.shape != y.shape:
        raise ValueError("x and y grids must have the same shape.")
    if tolerance <= 0.0:
        raise ValueError("tolerance must be positive.")
    if margin <= 0.0:
        raise ValueError("margin must be positive.")
    if nelem_x < 1 or nelem_y < 1:
        raise ValueError("nelem_x and nelem_y must be >= 1.")

    normalized_holes = [
        normalize_hole_geometry(hole, index)
        for index, hole in enumerate(holes, start=1)
    ]

    if not normalized_holes:
        return ()

    rows, cols = x.shape
    grid_locations: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for row in range(rows):
        for col in range(cols):
            grid_locations.setdefault(
                _quantized_xy(float(x[row, col]), float(y[row, col]), tolerance),
                [],
            ).append((row, col))
    candidates: list[dict[tuple[int, int], tuple[float, float]]] = [
        {} for _ in normalized_holes
    ]

    for row in range(rows - 1):
        for col in range(cols - 1):
            corners = (
                (float(x[row, col]), float(y[row, col])),
                (float(x[row + 1, col]), float(y[row + 1, col])),
                (float(x[row + 1, col + 1]), float(y[row + 1, col + 1])),
                (float(x[row, col + 1]), float(y[row, col + 1])),
            )
            for hole_index, geometry in enumerate(normalized_holes):
                cx, cy = geometry.cx, geometry.cy
                inflated = margin * geometry.selection_radius
                inside = tuple(
                    (cx - inflated < px < cx + inflated)
                    and (cy - inflated < py < cy + inflated)
                    for px, py in corners
                )
                if any(inside):
                    for is_inside, point in zip(inside, corners, strict=True):
                        if not is_inside:
                            candidates[hole_index].setdefault(
                                _quantized_xy(*point, tolerance), point
                            )

    rings: list[HoleRing] = []
    for hole_index, (geometry, per_hole_candidates) in enumerate(
        zip(normalized_holes, candidates, strict=True), start=1
    ):
        cx, cy = geometry.cx, geometry.cy
        # ``ELIM (po_rec_hi ET SURF1)`` in the Cast3M workflow merges coincident
        # Cast3M point objects.  It does not subtract the outer contour from
        # ``po_rec_hi``.  Retaining every unique candidate therefore mirrors
        # the following ``UNIQ po_rec_hi`` operation.
        boundary = list(per_hole_candidates.values())
        if len(boundary) < 3:
            raise ValueError(
                f"Hole {hole_index} produced only {len(boundary)} boundary points. "
                "Move the shape fully inside the input grid and away from other holes."
            )

        points = np.asarray(boundary, dtype=float)
        angles = np.arctan2(points[:, 1] - cy, points[:, 0] - cx)
        points = points[np.argsort(angles, kind="stable")]
        points = _subdivide_ordered_contour(
            points,
            grid_locations,
            nelem_x=nelem_x,
            nelem_y=nelem_y,
            tolerance=tolerance,
        )
        ring_xy = _project_to_hole_boundary(points, geometry, tolerance)
        rings.append(
            HoleRing(
                hole_index=hole_index,
                outer_xy=points,
                xy=ring_xy,
                geometry=geometry,
            )
        )
    return tuple(rings)


def detect_circle_rings(
    x: np.ndarray,
    y: np.ndarray,
    holes: Sequence[object],
    **kwargs,
) -> tuple[HoleRing, ...]:
    """Backward-compatible alias for the generalized hole-ring detector."""

    return detect_hole_rings(x, y, holes, **kwargs)


def _axis_coordinates(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
    """Return grid axes for the common rectilinear CSV layout, if applicable."""

    x_axis = x[0, :]
    y_axis = y[:, 0]
    if np.allclose(x, x_axis[np.newaxis, :], rtol=0.0, atol=1.0e-12) and np.allclose(
        y, y_axis[:, np.newaxis], rtol=0.0, atol=1.0e-12
    ):
        if (np.all(np.diff(x_axis) > 0.0) or np.all(np.diff(x_axis) < 0.0)) and (
            np.all(np.diff(y_axis) > 0.0) or np.all(np.diff(y_axis) < 0.0)
        ):
            return x_axis, y_axis
    return None


def _cell_indices(axis: np.ndarray, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Locate many values on one monotonic axis without a Python point loop."""

    values = np.asarray(values, dtype=float)
    ascending = axis[-1] > axis[0]
    sorted_axis = axis if ascending else axis[::-1]
    if np.any(values < sorted_axis[0] - 1.0e-12) or np.any(
        values > sorted_axis[-1] + 1.0e-12
    ):
        raise ValueError("A hole-boundary point lies outside the source-grid extent.")
    position = np.searchsorted(sorted_axis, values, side="right") - 1
    position = np.clip(position, 0, len(sorted_axis) - 2).astype(int, copy=False)
    if not ascending:
        position = len(axis) - 2 - position
    denominator = axis[position + 1] - axis[position]
    return position, (values - axis[position]) / denominator


def _interpolate_rectilinear(
    x_axis: np.ndarray, y_axis: np.ndarray, z: np.ndarray, points: np.ndarray
) -> np.ndarray:
    cols, u = _cell_indices(x_axis, points[:, 0])
    rows, v = _cell_indices(y_axis, points[:, 1])
    z00 = z[rows, cols]
    z10 = z[rows, cols + 1]
    z11 = z[rows + 1, cols + 1]
    z01 = z[rows + 1, cols]
    return (
        (1.0 - u) * (1.0 - v) * z00
        + u * (1.0 - v) * z10
        + u * v * z11
        + (1.0 - u) * v * z01
    )


def _interpolate_curvilinear(
    x: np.ndarray, y: np.ndarray, z: np.ndarray, points: np.ndarray
) -> np.ndarray:
    """Bilinear interpolation for a structured, non-rectilinear grid.

    This fallback locates a containing cell from its bounding box and solves
    the bilinear inverse with Newton iterations. The cell bounding boxes are
    computed once, so each point tests only the cells whose box contains it,
    in the same row-major order as a full scan.
    """

    values = np.empty(len(points), dtype=float)
    rows, cols = x.shape
    cell_x = np.stack((x[:-1, :-1], x[:-1, 1:], x[1:, 1:], x[1:, :-1]))
    cell_y = np.stack((y[:-1, :-1], y[:-1, 1:], y[1:, 1:], y[1:, :-1]))
    x_low = (cell_x.min(axis=0) - 1.0e-12).ravel()
    x_high = (cell_x.max(axis=0) + 1.0e-12).ravel()
    y_low = (cell_y.min(axis=0) - 1.0e-12).ravel()
    y_high = (cell_y.max(axis=0) + 1.0e-12).ravel()
    for point_index, (px, py) in enumerate(points):
        found = False
        candidates = np.flatnonzero(
            (x_low <= px) & (px <= x_high) & (y_low <= py) & (py <= y_high)
        )
        for cell in candidates:
            row, col = divmod(int(cell), cols - 1)
            corners_x = np.array((x[row, col], x[row, col + 1], x[row + 1, col + 1], x[row + 1, col]))
            corners_y = np.array((y[row, col], y[row, col + 1], y[row + 1, col + 1], y[row + 1, col]))

            p00 = np.array((x[row, col], y[row, col]), dtype=float)
            p10 = np.array((x[row, col + 1], y[row, col + 1]), dtype=float)
            p11 = np.array((x[row + 1, col + 1], y[row + 1, col + 1]), dtype=float)
            p01 = np.array((x[row + 1, col], y[row + 1, col]), dtype=float)
            a = p10 - p00
            b = p01 - p00
            c = p00 - p10 - p01 + p11
            uv = np.array((0.5, 0.5), dtype=float)
            target = np.array((px, py), dtype=float)
            singular = False
            for _ in range(12):
                u, v = uv
                current = p00 + u * a + v * b + u * v * c
                residual = current - target
                jacobian = np.column_stack((a + v * c, b + u * c))
                try:
                    update = np.linalg.solve(jacobian, residual)
                except np.linalg.LinAlgError:
                    singular = True
                    break
                uv -= update
                if np.linalg.norm(update, ord=np.inf) <= 1.0e-11:
                    break
            if singular:
                continue
            u, v = uv
            current = p00 + u * a + v * b + u * v * c
            residual = current - target
            jacobian = np.column_stack((a + v * c, b + u * c))
            cell_scale = max(float(np.ptp(corners_x)), float(np.ptp(corners_y)), 1.0)
            residual_tolerance = 1.0e-10 * cell_scale
            jacobian_tolerance = np.finfo(float).eps * cell_scale * cell_scale * 32.0
            inverse_is_valid = (
                np.linalg.norm(residual, ord=np.inf) <= residual_tolerance
                and abs(float(np.linalg.det(jacobian))) > jacobian_tolerance
            )
            if inverse_is_valid and -1.0e-8 <= u <= 1.0 + 1.0e-8 and -1.0e-8 <= v <= 1.0 + 1.0e-8:
                z00 = z[row, col]
                z10 = z[row, col + 1]
                z11 = z[row + 1, col + 1]
                z01 = z[row + 1, col]
                values[point_index] = (
                    (1.0 - u) * (1.0 - v) * z00
                    + u * (1.0 - v) * z10
                    + u * v * z11
                    + (1.0 - u) * v * z01
                )
                found = True
                break
        if not found:
            raise ValueError(
                f"Could not locate hole-boundary point ({px:.12g}, {py:.12g}) in the structured source grid."
            )
    return values


def interpolate_surface(
    x: np.ndarray, y: np.ndarray, z: np.ndarray, points: np.ndarray
) -> np.ndarray:
    """Evaluate a structured-grid surface at XY points with bilinear interpolation."""

    if x.shape != y.shape or x.shape != z.shape:
        raise ValueError("x, y, and z must have identical shapes.")
    if points.ndim != 2 or points.shape[1] != 2:
        raise ValueError("points must be an N-by-2 array.")
    axes = _axis_coordinates(x, y)
    if axes is not None:
        return _interpolate_rectilinear(*axes, z, points)
    return _interpolate_curvilinear(x, y, z, points)


def radial_layer_fractions(num_layers: int, inflation_factor: float) -> np.ndarray:
    """Return outer-to-inner ring fractions with an exact edge-size ratio.

    The first interval touches the coarse outer contour and the last interval
    touches the hole.  Their ratio is ``inflation_factor``; intermediate widths
    follow a geometric progression, matching the intent of Cast3M's
    ``DINI=factor*density`` and ``DFIN=density`` controls.
    """

    if num_layers < 1:
        raise ValueError("num_el_fill must be >= 1.")
    if not np.isfinite(inflation_factor) or inflation_factor <= 0.0:
        raise ValueError("re_fact_hole must be a finite value > 0.")
    if num_layers == 1:
        return np.array((0.0, 1.0), dtype=float)
    ratio = inflation_factor ** (-1.0 / (num_layers - 1))
    widths = ratio ** np.arange(num_layers, dtype=float)
    fractions = np.concatenate((np.array((0.0,)), np.cumsum(widths)))
    fractions /= fractions[-1]
    return fractions


def _nastran_float(value: float) -> str:
    """16-character NASTRAN large-field real with the most digits that fit.

    Fixed point keeps about 1e-14 absolute precision for coordinates of order
    one, where ``{:16.9E}`` kept only ten significant digits (about 1e-10):
    graded opening layers thinner than that collapsed or inverted in the BDF.
    """

    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"Coordinate cannot be represented in a 16-character NASTRAN field: {value}")
    whole = len(str(int(abs(value)))) + (1 if value < 0 else 0)
    for decimals in range(15 - whole, 0, -1):
        field = f"{value:.{decimals}f}"
        if len(field) <= 16:
            return f"{field:>16}"
    field = f"{value:16.9E}"
    if len(field) > 16:
        raise ValueError(f"Coordinate cannot be represented in a 16-character NASTRAN field: {value}")
    return field


