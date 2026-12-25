"""CrackNetwork: the mid-surface data format shared by the network flow solvers."""

import dataclasses

import numpy as np
import pytest

from dem_crack_mesher.flow.crack_network import CrackNetwork, from_surface
from dem_crack_mesher.flow.crack_network_tools import (
    RoundHole,
    cut_round_holes,
    refine_network,
)


def two_quads(**changes):
    """Unit squares side by side in the plane z = 0, inlet left, outlet right."""

    fields = {
        "vertices": [[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [1, 1, 0], [2, 1, 0]],
        "faces": [[0, 1, 4, 3], [1, 2, 5, 4]],
        "gap": np.full((2, 4), 1.0e-4),
        "edge_tags": {"inlet": [[0, 3]], "outlet": [[2, 5]]},
    }
    fields.update(changes)
    return CrackNetwork(**fields)


def y_branch():
    """Three unit squares that share the edge 0-1."""

    return CrackNetwork(
        vertices=[
            [0, 0, 0],
            [0, 1, 0],
            [-1, 0, 0],
            [-1, 1, 0],
            [1, 0, 1],
            [1, 1, 1],
            [1, 0, -1],
            [1, 1, -1],
        ],
        faces=[[0, 1, 3, 2], [0, 1, 5, 4], [0, 1, 7, 6]],
        gap=np.full((3, 4), 1.0e-4),
        edge_tags={"inlet": [[2, 3]], "outlet": [[4, 5], [6, 7]]},
    )


def test_arrays_get_the_contract_types_and_the_network_is_frozen():
    network = two_quads().validate()
    assert network.vertices.dtype == np.float64 and network.vertices.shape == (6, 3)
    assert network.faces.dtype == np.int64 and network.faces.shape == (2, 4)
    assert network.gap.dtype == np.float64 and network.gap.shape == (2, 4)
    assert network.edge_tags["inlet"].dtype == np.int64
    with pytest.raises(dataclasses.FrozenInstanceError):
        network.gap = None


def test_edge_table_separates_boundary_interior_and_junction_edges():
    plain = two_quads()
    edges, face_edges, counts = plain.edge_table()
    assert len(edges) == 7 and counts.tolist().count(2) == 1
    # Column j of face_edges is the edge from corner j to corner j + 1.
    assert edges[face_edges[0, 0]].tolist() == [0, 1]
    assert plain.boundary_edges().shape == (6, 2)
    assert plain.junction_edges().shape == (0, 2)
    assert y_branch().validate().junction_edges().tolist() == [[0, 1]]


def test_triangle_repeats_its_last_vertex():
    triangle = CrackNetwork(
        vertices=[[0, 0, 0], [1, 0, 0], [0, 1, 0]],
        faces=[[0, 1, 2, 2]],
        gap=[[1.0, 2.0, 3.0, 3.0]],
        edge_tags={"inlet": [[1, 0]]},
    ).validate()
    _, face_edges, _ = triangle.edge_table()
    assert triangle.is_triangle.tolist() == [True]
    assert face_edges[0, 2] == -1 and np.all(face_edges[0, [0, 1, 3]] >= 0)
    assert triangle.boundary_edges().shape == (3, 2)
    assert triangle.face_areas() == pytest.approx([0.5])
    assert triangle.void_volume() == pytest.approx(0.5 * 2.0)


def test_areas_normals_and_volume():
    network = y_branch()
    assert network.face_areas() == pytest.approx([1.0, np.sqrt(2.0), np.sqrt(2.0)])
    assert np.linalg.norm(network.face_normals(), axis=1) == pytest.approx(np.ones(3))
    assert np.abs(network.face_normals()[0]) == pytest.approx([0.0, 0.0, 1.0])
    assert network.void_volume() == pytest.approx(1.0e-4 * (1.0 + 2.0 * np.sqrt(2.0)))


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"vertices": np.zeros((6, 2))}, "vertices must have shape"),
        ({"faces": np.zeros((0, 4), int), "gap": np.zeros((0, 4))}, "no faces"),
        ({"faces": [[0, 1, 4, 3], [1, 2, 9, 4]]}, "outside the vertex list"),
        ({"faces": [[0, 1, 4, 3], [1, 1, 5, 4]]}, "repeats a vertex"),
        ({"faces": [[0, 1, 4, 3], [4, 1, 0, 3]]}, "same vertices"),
        ({"gap": np.zeros((2, 3))}, "gap must have shape"),
        ({"gap": [[1, 1, 1, -1], [1, 1, 1, 1]]}, "negative"),
        ({"gap": [[1, 1, 1, np.nan], [1, 1, 1, 1]]}, "gap contains non-finite"),
        ({"edge_tags": {"inflow": [[0, 3]]}}, "unknown edge tag 'inflow'"),
        ({"edge_tags": {"hole:": [[0, 3]]}}, "unknown edge tag 'hole:'"),
        ({"edge_tags": {"inlet": [[1, 4]]}}, "not a boundary edge"),
        ({"edge_tags": {"inlet": [[0, 4]]}}, "not a boundary edge"),
        ({"edge_tags": {"inlet": [[0, 3]], "outlet": [[3, 0]]}}, "tagged twice"),
    ],
)
def test_validate_names_the_problem(changes, message):
    with pytest.raises(ValueError, match=message):
        two_quads(**changes).validate()


def test_validate_rejects_unused_vertices_collapsed_faces_and_bad_triangle_gaps():
    base = two_quads()
    with pytest.raises(ValueError, match="not used by any face"):
        dataclasses.replace(base, vertices=np.vstack((base.vertices, [9, 9, 9]))).validate()
    flat = base.vertices.copy()
    flat[:, 1] = 0.0
    with pytest.raises(ValueError, match="zero area"):
        dataclasses.replace(base, vertices=flat).validate()
    with pytest.raises(ValueError, match="triangle"):
        CrackNetwork(np.eye(3), [[0, 1, 2, 2]], [[1, 1, 1, 2]], {}).validate()


def test_from_surface_measures_the_gap_across_the_wall_and_tags_the_ends():
    x, y = np.linspace(0.0, 0.3, 4), np.linspace(0.0, 0.2, 3)
    mid = 0.75 * y[:, None] + 0.0 * x[None, :]
    network = from_surface(x, y, mid - 5.0e-5, mid + 5.0e-5)
    network.validate()
    assert network.vertices.shape == (12, 3) and network.faces.shape == (6, 4)
    assert network.gap == pytest.approx(1.0e-4 / np.sqrt(1.0 + 0.75**2))
    assert network.face_areas().sum() == pytest.approx(0.3 * 0.2 * 1.25)
    # Vertical opening times projected area is the exact volume of a sheared slab.
    assert network.void_volume() == pytest.approx(1.0e-4 * 0.3 * 0.2)
    assert set(network.edge_tags) == {"inlet", "outlet"}
    assert np.all(network.vertices[network.edge_tags["inlet"], 1] == 0.0)
    assert np.all(network.vertices[network.edge_tags["outlet"], 1] == 0.2)
    assert len(network.edge_tags["inlet"]) == 3


@pytest.mark.parametrize(
    ("direction", "axis", "inlet"), [("+y", 1, 0.0), ("-y", 1, 0.2), ("+x", 0, 0.0), ("-x", 0, 0.3)]
)
def test_from_surface_flow_directions_and_descending_axes(direction, axis, inlet):
    x, y = np.meshgrid(np.linspace(0.3, 0.0, 4), np.linspace(0.0, 0.2, 3))
    network = from_surface(x, y, np.zeros_like(x), np.full_like(x, 1.0e-4), direction).validate()
    assert np.allclose(network.vertices[network.edge_tags["inlet"], axis], inlet)
    assert not np.any(network.vertices[network.edge_tags["outlet"], axis] == inlet)


def test_from_surface_keeps_contact_and_clips_overlap_on_the_lower_wall():
    x, y = np.arange(3.0), np.arange(3.0)
    lower, upper = np.zeros((3, 3)), np.full((3, 3), 1.0e-3)
    upper[1, 1], upper[0, 0] = 0.0, -1.0
    network = from_surface(x, y, lower, upper).validate()
    assert len(network.faces) == 4
    assert np.all(network.gap[network.faces == 4] == 0.0)
    assert np.all(network.gap[network.faces == 0] == 0.0)
    assert network.vertices[0, 2] == 0.0


def test_from_surface_rejects_bad_input():
    x, y, flat = np.arange(3.0), np.arange(2.0), np.zeros((2, 3))
    with pytest.raises(ValueError, match="flow_direction"):
        from_surface(x, y, flat, flat + 1, "up")
    with pytest.raises(ValueError, match="grid shape"):
        from_surface(x, y, flat.T, flat.T + 1)
    with pytest.raises(ValueError, match="non-finite"):
        from_surface(x, y, flat, flat + np.nan)
    with pytest.raises(ValueError, match="monotonic"):
        from_surface(np.array([0.0, 2.0, 1.0]), y, flat, flat + 1)
    assert CrackNetwork.from_surface(x, y, flat, flat + 1).faces.shape == (2, 4)


def test_component_labels_split_at_missing_edges_and_inactive_faces():
    x, y, flat = np.arange(4.0), np.arange(2.0), np.zeros((2, 4))
    network = from_surface(x, y, flat, flat + 1.0e-4)
    assert network.component_labels().tolist() == [0, 0, 0]
    # Faces 0 and 2 only meet through face 1; an inactive face gets the label -1.
    assert network.component_labels(np.array([True, False, True])).tolist() == [0, -1, 1]
    assert y_branch().component_labels().tolist() == [0, 0, 0]


def test_refinement_keeps_area_volume_tags_and_the_junction():
    coarse = y_branch()
    fine = refine_network(coarse, 0.2).validate()
    edges, _, _ = fine.edge_table()
    lengths = np.linalg.norm(np.diff(fine.vertices[edges], axis=1)[:, 0], axis=1)
    assert lengths.max() <= 0.2
    assert fine.face_areas().sum() == pytest.approx(coarse.face_areas().sum())
    assert fine.void_volume() == pytest.approx(coarse.void_volume())
    junction = fine.vertices[fine.junction_edges()]
    assert np.allclose(junction[:, :, [0, 2]], 0.0)
    assert np.abs(np.diff(junction[:, :, 1], axis=1)).sum() == pytest.approx(1.0)
    for name, length in (("inlet", 1.0), ("outlet", 2.0)):
        ends = fine.vertices[fine.edge_tags[name]]
        assert np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1).sum() == pytest.approx(length)


def test_refinement_interpolates_the_gap_of_each_face_separately():
    coarse = y_branch()
    gap = np.array([[1.0, 1.0, 3.0, 3.0], [5.0, 5.0, 5.0, 5.0], [0.0, 0.0, 2.0, 2.0]])
    fine = refine_network(dataclasses.replace(coarse, gap=gap), 0.3).validate()
    corners = fine.vertices[fine.faces]
    lower, upper = corners[..., 2] < -1.0e-12, corners[..., 2] > 1.0e-12
    left, below, above = np.any(corners[..., 0] < -1.0e-12, axis=1), lower.any(1), upper.any(1)
    assert np.allclose(fine.gap[left], 1.0 + 2.0 * -corners[left][..., 0])
    assert np.allclose(fine.gap[above], 5.0)
    assert np.allclose(fine.gap[below], 2.0 * corners[below][..., 0])


@pytest.mark.parametrize("radius", [0.02, 0.25])
def test_round_hole_is_cut_out_and_tagged(radius):
    x = y = np.linspace(0.0, 1.0, 5)
    flat = np.zeros((5, 5))
    network = cut_round_holes(
        from_surface(x, y, flat, flat + 1.0e-4), [RoundHole("probe", (0.4, 0.55), radius)]
    ).validate()
    rim = network.vertices[network.edge_tags["hole:probe"]]
    assert np.allclose(np.hypot(rim[..., 0] - 0.4, rim[..., 1] - 0.55), radius, rtol=5.0e-3)
    assert np.linalg.norm(rim[:, 1] - rim[:, 0], axis=1).sum() == pytest.approx(
        2.0 * np.pi * radius, rel=5.0e-3
    )
    assert 1.0 - network.face_areas().sum() == pytest.approx(np.pi * radius**2, rel=1.0e-2)
    inlet = network.vertices[network.edge_tags["inlet"]]
    assert np.linalg.norm(inlet[:, 1] - inlet[:, 0], axis=1).sum() == pytest.approx(1.0)


def test_hole_through_the_side_removes_the_side_edges_inside_it():
    x = y = np.linspace(0.0, 1.0, 5)
    flat = np.zeros((5, 5))
    network = cut_round_holes(
        from_surface(x, y, flat, flat + 1.0e-4), [RoundHole("edge", (0.5, 0.0), 0.2)]
    ).validate()
    inlet = network.vertices[network.edge_tags["inlet"]]
    assert np.linalg.norm(inlet[:, 1] - inlet[:, 0], axis=1).sum() == pytest.approx(0.6, rel=5e-3)


def test_hole_cuts_every_sheet_it_meets_and_reports_misuse():
    vertices = [[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1)]
    two_sheets = CrackNetwork(vertices, [[0, 1, 3, 2], [4, 5, 7, 6]], np.full((2, 4), 1e-4), {})
    cut = cut_round_holes(two_sheets, [RoundHole("pipe", (0.5, 0.5), 0.1)]).validate()
    heights = cut.vertices[cut.edge_tags["hole:pipe"]][..., 2]
    assert set(np.unique(heights)) == {0.0, 1.0}
    with pytest.raises(ValueError, match="does not meet the crack"):
        cut_round_holes(two_sheets, [RoundHole("far", (5.0, 5.0), 0.1)])
    with pytest.raises(ValueError, match="overlap"):
        cut_round_holes(
            two_sheets, [RoundHole("a", (0.5, 0.5), 0.1), RoundHole("b", (0.6, 0.5), 0.1)]
        )
    with pytest.raises(ValueError, match="radius"):
        cut_round_holes(two_sheets, [RoundHole("a", (0.5, 0.5), 0.0)])
