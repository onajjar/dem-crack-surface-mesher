from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from dem_crack_mesher.castem import castem_workflow
from dem_crack_mesher.mesh.geometry import (
    HoleGeometry,
    detect_circle_rings,
    detect_hole_rings,
    hole_boundary_vertices,
    interpolate_surface,
    load_surface_csvs,
    parse_hole_spec,
    radial_layer_fractions,
)

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "examples" / "input"


def test_rectilinear_bilinear_interpolation_is_exact_for_bilinear_field() -> None:
    x_axis = np.array((-1.0, -0.2, 0.7, 1.5))
    y_axis = np.array((-0.5, 0.3, 1.2))
    x = np.tile(x_axis, (len(y_axis), 1))
    y = np.tile(y_axis[:, None], (1, len(x_axis)))
    z = 1.5 - 2.0 * x + 0.75 * y + 3.0 * x * y
    points = np.array(((-0.8, -0.1), (0.0, 0.9), (1.3, 0.6)))

    actual = interpolate_surface(x, y, z, points)
    expected = 1.5 - 2.0 * points[:, 0] + 0.75 * points[:, 1] + 3.0 * points[:, 0] * points[:, 1]
    assert np.allclose(actual, expected, rtol=0.0, atol=1.0e-12)


def test_curvilinear_bilinear_interpolation_checks_and_solves_inverse() -> None:
    x = np.array(((0.0, 1.0), (0.2, 1.2)))
    y = np.array(((0.0, 0.0), (1.0, 1.0)))
    z = 2.0 * x - 0.5 * y + 1.0
    point = np.array(((0.38, 0.4),))

    actual = interpolate_surface(x, y, z, point)

    assert np.allclose(actual, 2.0 * point[:, 0] - 0.5 * point[:, 1] + 1.0)


def test_curvilinear_interpolation_rejects_singular_cell() -> None:
    x = np.array(((0.0, 1.0), (0.0, 1.0)))
    y = np.zeros((2, 2))
    z = np.array(((0.0, 10.0), (100.0, 110.0)))

    with pytest.raises(ValueError, match="Could not locate hole-boundary point"):
        interpolate_surface(x, y, z, np.array(((0.2, 0.0),)))


def test_documented_multiple_holes_produce_expected_circle_rings() -> None:
    x, y, _zmin, _zmax = load_surface_csvs(
        INPUT / "xrange_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "yrange_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "zfit_zmin_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "zfit_zmax_ti60_crpa1_smfa5_numsp50_opmin1.csv",
    )
    holes = (castem_workflow.Hole(-0.20, 0.20, 0.07), castem_workflow.Hole(0.20, -0.20, 0.07))

    rings = detect_circle_rings(x, y, holes)

    assert [len(ring.xy) for ring in rings] == [32, 32]
    for ring, hole in zip(rings, holes, strict=True):
        radii = np.hypot(ring.xy[:, 0] - hole.cx, ring.xy[:, 1] - hole.cy)
        assert np.allclose(radii, hole.r, rtol=0.0, atol=1.0e-12)


def test_hole_ring_matches_refined_background_edge_count() -> None:
    x, y, _zmin, _zmax = load_surface_csvs(
        INPUT / "xrange_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "yrange_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "zfit_zmin_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "zfit_zmax_ti60_crpa1_smfa5_numsp50_opmin1.csv",
    )
    holes = (castem_workflow.Hole(-0.20, 0.20, 0.07), castem_workflow.Hole(0.20, -0.20, 0.07))

    rings = detect_circle_rings(x, y, holes, nelem_x=2, nelem_y=2)

    assert [len(ring.outer_xy) for ring in rings] == [64, 64]
    assert [len(ring.xy) for ring in rings] == [64, 64]
    for ring, hole in zip(rings, holes, strict=True):
        radii = np.hypot(ring.xy[:, 0] - hole.cx, ring.xy[:, 1] - hole.cy)
        assert np.allclose(radii, hole.r, rtol=0.0, atol=1.0e-12)


def _distance_to_polygon_edges(points: np.ndarray, vertices: np.ndarray) -> np.ndarray:
    starts = vertices
    edges = np.roll(vertices, -1, axis=0) - starts
    relative = points[:, np.newaxis, :] - starts[np.newaxis, :, :]
    scale = np.sum(relative * edges[np.newaxis, :, :], axis=2) / np.sum(edges * edges, axis=1)
    scale = np.clip(scale, 0.0, 1.0)
    closest = starts[np.newaxis, :, :] + scale[:, :, np.newaxis] * edges[np.newaxis, :, :]
    return np.min(np.linalg.norm(points[:, np.newaxis, :] - closest, axis=2), axis=1)


def test_all_supported_hole_shapes_are_conformal_and_on_their_boundaries() -> None:
    x, y, _zmin, _zmax = load_surface_csvs(
        INPUT / "xrange_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "yrange_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "zfit_zmin_ti60_crpa1_smfa5_numsp50_opmin1.csv",
        INPUT / "zfit_zmax_ti60_crpa1_smfa5_numsp50_opmin1.csv",
    )
    shapes = (
        HoleGeometry("circle", -0.25, 0.25, radius=0.045),
        HoleGeometry("rectangle", 0.23, 0.25, width=0.10, height=0.06, rotation_degrees=15.0),
        HoleGeometry("triangle", -0.25, -0.23, side_length=0.10, rotation_degrees=-10.0),
        HoleGeometry("regular_polygon", 0.23, -0.23, radius=0.055, sides=6, rotation_degrees=30.0),
    )

    rings = detect_hole_rings(x, y, shapes, nelem_x=2, nelem_y=2)

    assert len(rings) == 4
    for ring, geometry in zip(rings, shapes, strict=True):
        assert len(ring.xy) == len(ring.outer_xy)
        assert len(ring.xy) >= 32
        if geometry.shape == "circle":
            distance = np.hypot(ring.xy[:, 0] - geometry.cx, ring.xy[:, 1] - geometry.cy)
            assert np.allclose(distance, geometry.radius, rtol=0.0, atol=1.0e-12)
        else:
            assert np.max(
                _distance_to_polygon_edges(ring.xy, hole_boundary_vertices(geometry))
            ) < 1.0e-12


@pytest.mark.parametrize(
    ("text", "shape"),
    (
        ("circle, -0.2, 0.2, 0.07", "circle"),
        ("rectangle, 0.2, 0.2, 0.10, 0.06, 15", "rectangle"),
        ("triangle, -0.2, -0.2, 0.10, -10", "triangle"),
        ("regular_polygon, 0.2, -0.2, 6, 0.055, 30", "regular_polygon"),
    ),
)
def test_documented_shape_specifications_parse(text: str, shape: str) -> None:
    assert parse_hole_spec(text).shape == shape


def test_hole_inflation_has_requested_outer_to_inner_size_ratio() -> None:
    fractions = radial_layer_fractions(num_layers=5, inflation_factor=5.0)
    widths = np.diff(fractions)

    assert np.all(np.diff(fractions) > 0.0)
    assert fractions[0] == 0.0
    assert fractions[-1] == 1.0
    assert np.isclose(widths[0] / widths[-1], 5.0, rtol=0.0, atol=1.0e-12)


