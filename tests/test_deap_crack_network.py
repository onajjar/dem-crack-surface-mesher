"""DEAP broken faces to a CrackNetwork, and the opt-in repair of sealed edges.

The synthetic files are made up here in the format of ``deap_post.h5``: every
broken face is stored twice, once for the element on either side.
"""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pytest

from dem_crack_mesher.flow.crack_network_tools import RoundHole
from dem_crack_mesher.flow.lcl_flow import LCLSettings, solve_lcl
from dem_crack_mesher.surface.deap_crack_network import (
    build_deap_crack_network,
    reopen_sealed_edges,
    repair_sealed_edges,
)
from dem_crack_mesher.surface.deap_crack_surface import SurfaceConfig, reconstruct_surface

ROOT = Path(__file__).resolve().parents[1]
SIMPLE = ROOT / "examples" / "deap" / "1_simple" / "results"
GAP = 1.0e-4


# ------------------------------------------------------------------ made-up DEAP files
def newell(polygon):
    return 0.5 * np.cross(polygon, np.roll(polygon, -1, axis=0)).sum(axis=0)


def write_case(folder, faces, *, elements=True, steps=1, late=0, box=((0, 0, 0), (1, 1, 1))):
    """``faces``: (polygon, displacement on the +normal side, on the -normal side).

    A displacement is one vector or one per corner.  The last ``late`` faces only
    break in the last step.
    """

    points, moves, surfaces, owner, broken, opening = [], [], [], [], [], []

    def add(polygon, move, element):
        first = sum(map(len, points))
        points.append(polygon)
        moves.append(np.broadcast_to(np.asarray(move, dtype=float), polygon.shape))
        surfaces.append(np.arange(first, first + len(polygon)))
        owner.append(element)
        return surfaces[-1]

    for index, (polygon, above, below) in enumerate(faces):
        polygon = np.asarray(polygon, dtype=float)
        normal = newell(polygon) / np.linalg.norm(newell(polygon))
        jump = np.broadcast_to(np.subtract(above, below), polygon.shape)
        opens = np.mean(jump @ normal) > 0.0
        # Which side comes first is arbitrary in DEAP files.
        sides = [(above, 0.1 * normal, 2 * index), (below, -0.1 * normal, 2 * index + 1)]
        for move, depth, element in sides[:: 1 if index % 2 else -1]:
            broken.append(add(polygon, move, element))
            add(polygon + depth, move, element)
            opening.append(np.linalg.norm(jump.mean(axis=0)) if opens else 0.0)

    def records(polygons):
        return np.concatenate([np.r_[3, len(polygon), polygon] for polygon in polygons])

    folder.mkdir(parents=True, exist_ok=True)
    points, moves = np.vstack(points), np.vstack(moves)
    with h5py.File(folder / "deap_post.h5", "w") as post:
        post["v_elem_coord"] = points
        post["vs_broken_connect"] = records(broken)
        post["nSurfaces_per_time_step"] = np.array(
            [0] + [len(broken) - 2 * late] * (steps - 1) + [len(broken)]
        )
        for step in range(steps + 1):
            post[f"disp_{step:04d}"] = moves * step / steps
            post[f"crack_open_{step:04d}"] = np.array(opening) * step / steps
        if elements:
            post["surf_elem_ID"] = np.array(owner)
            # Real files end this list with zeros.
            post["vs_connect_for_xmf"] = np.r_[records(surfaces), np.zeros(20, dtype=int)]
    with h5py.File(folder / "deap_output.h5", "w") as output:
        for step in range(steps):
            output[f"disp_trans_{step:04d}"] = np.zeros((1, 3))
    np.savetxt(folder / "input.boundary", np.asarray(box, dtype=float))
    return folder


def strip(profile, above, below, cells=4):
    """Extrude the polyline ``profile`` in x-z along y from 0 to 1 (normal: left of it)."""

    faces, y = [], np.linspace(0.0, 1.0, cells + 1)
    for (xa, za), (xb, zb) in zip(profile[:-1], profile[1:], strict=True):
        for low, high in zip(y[:-1], y[1:], strict=True):
            polygon = [[xa, low, za], [xb, low, zb], [xb, high, zb], [xa, high, za]]
            faces.append((np.array(polygon), above, below))
    return faces


def line(start, stop, cells=4):
    return np.linspace(start, stop, cells + 1)


def length(network, name):
    ends = network.vertices[network.edge_tags[name]]
    return np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1).sum()


# ------------------------------------------------------------------ whole cracks
def crossing_faces():
    half = GAP / 2
    block = {(sx, sz): np.array([sx * half, 0.0, sz * half]) for sx in (-1, 1) for sz in (-1, 1)}
    return [
        *strip(line((0.0, 0.5), (0.5, 0.5)), block[-1, 1], block[-1, -1]),
        *strip(line((0.5, 0.5), (1.0, 0.5)), block[1, 1], block[1, -1]),
        *strip(line((0.5, 0.0), (0.5, 0.5)), block[-1, -1], block[1, -1]),
        *strip(line((0.5, 0.5), (0.5, 1.0)), block[-1, 1], block[1, 1]),
    ]


def test_crossing_cracks_keep_both_sheets_and_meet_in_a_junction(tmp_path):
    result = build_deap_crack_network(write_case(tmp_path, crossing_faces()), 1)
    network = result.network
    assert network.face_areas().sum() == pytest.approx(2.0)
    assert network.gap == pytest.approx(GAP)
    assert network.void_volume() == pytest.approx(2.0 * GAP)
    junction = network.vertices[network.junction_edges()]
    assert np.allclose(junction[..., [0, 2]], 0.5)
    assert np.linalg.norm(junction[:, 1] - junction[:, 0], axis=1).sum() == pytest.approx(1.0)
    assert set(network.component_labels()) == {0}
    # The cross reaches the inlet side y = 0 along two lines of length 1.
    assert length(network, "inlet") == pytest.approx(2.0)
    assert length(network, "outlet") == pytest.approx(2.0)
    assert result.report["junction_edges"] == 4 and result.report["open_path"] is True


def test_y_branch_keeps_a_separate_gap_on_every_branch(tmp_path):
    right, left, below = (3.0e-4, 0.0, 2.0e-4), (-1.0e-4, 0.0, 1.0e-4), (0.0, 0.0, 0.0)
    upper = np.array([1.0, 1.0]) / np.sqrt(2.0)
    faces = [
        *strip(line((0.0, 0.5), (0.5, 0.5)), left, below),
        *strip(line((0.5, 0.5), (1.0, 0.5)), right, below),
        *strip(line((0.5, 0.5), (1.0, 1.0)), left, right),
    ]
    result = build_deap_crack_network(write_case(tmp_path, faces), 1, flow_direction="+x")
    network = result.network
    points = network.vertices[network.faces]
    branch = points[..., 2].max(axis=1) > 0.5 + 1e-9
    trunk = points[..., 0].max(axis=1) < 0.5 + 1e-9
    assert np.allclose(network.gap[trunk], 1.0e-4)
    assert np.allclose(network.gap[~trunk & ~branch], 2.0e-4)
    expected = np.dot([-4.0e-4, -1.0e-4], [-upper[1], upper[0]])
    assert np.allclose(network.gap[branch], expected)
    assert len(network.junction_edges()) == 4
    assert length(network, "inlet") == pytest.approx(1.0)
    assert length(network, "outlet") == pytest.approx(2.0)


def test_overhang_stays_folded(tmp_path):
    profile = [(0.0, 0.4), (0.6, 0.5), (0.4, 0.6), (1.0, 0.7)]
    move = np.array([-1.0e-3, 0.0, 2.0e-4])
    result = build_deap_crack_network(write_case(tmp_path, strip(profile, move, (0, 0, 0))), 1)
    network = result.network
    segments = np.diff(profile, axis=0)
    lengths = np.linalg.norm(segments, axis=1)
    jumps = (-segments[:, 1] * move[0] + segments[:, 0] * move[2]) / lengths
    assert np.all(jumps > 0.0)
    assert network.face_areas().sum() == pytest.approx(lengths.sum())
    assert network.void_volume() == pytest.approx(np.sum(lengths * jumps))
    # Three heights above x = 0.5: impossible on a single-height sheet.
    points = network.vertices[network.faces]
    over = (points[..., 0].min(axis=1) < 0.5) & (points[..., 0].max(axis=1) > 0.5)
    assert len(np.unique(np.round(points[over].mean(axis=1)[:, 2], 1))) == 3
    assert len(network.junction_edges()) == 0


def test_two_separate_cracks_are_both_kept(tmp_path):
    up = np.array([0.0, 0.0, GAP])
    faces = [
        *strip(line((0.0, 0.3), (1.0, 0.3)), up, 0 * up),
        *strip(line((0.0, 0.7), (1.0, 0.7)), 3 * up, up),
    ]
    result = build_deap_crack_network(write_case(tmp_path, faces), 1)
    network, labels = result.network, result.network.component_labels()
    assert result.report["components"] == 2 and set(labels) == {0, 1}
    volumes = network.face_areas() * network.face_gaps()
    assert sorted(np.bincount(labels, volumes)) == pytest.approx([GAP, 2 * GAP])


def test_touching_and_overlapping_faces_stay_with_gap_zero(tmp_path):
    faces = strip(line((0.0, 0.5), (1.0, 0.5)), (0, 0, GAP), (0, 0, 0))
    faces[5] = (faces[5][0], (0, 0, 0), (0, 0, 0))
    faces[6] = (faces[6][0], (0, 0, 0), (0, 0, GAP))
    result = build_deap_crack_network(write_case(tmp_path, faces), 1)
    network = result.network
    touching = np.all(network.gap == 0.0, axis=1)
    assert network.face_areas().sum() == pytest.approx(1.0)
    assert network.face_areas()[touching].sum() == pytest.approx(2.0 / 16.0)
    assert np.allclose(network.gap[~touching], GAP)
    assert result.report["touching_broken_faces"] == 2


def test_gap_varies_over_a_face_that_opens_like_a_hinge(tmp_path):
    x, y = np.array([0.0, 1.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0, 1.0])
    polygon = np.column_stack((x, y, np.full(4, 0.5)))
    above = np.column_stack((0 * x, 0 * x, GAP * x))
    network = build_deap_crack_network(
        write_case(tmp_path, [(polygon, above, np.zeros((4, 3)))]), 1
    ).network
    assert np.allclose(network.gap, GAP * network.vertices[network.faces][..., 0])
    assert network.void_volume() == pytest.approx(0.5 * GAP)


def test_refinement_sharpens_the_contact_line_of_a_partly_touching_face(tmp_path):
    x, y = np.array([0.0, 1.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0, 1.0])
    polygon = np.column_stack((x, y, np.full(4, 0.5)))
    above = np.column_stack((0 * x, 0 * x, GAP * (x - 0.4)))
    case = write_case(tmp_path, [(polygon, above, np.zeros((4, 3)))])
    exact = 0.5 * 0.6**2 * GAP
    fine = build_deap_crack_network(case, 1, max_edge=0.03)
    assert fine.network.void_volume() == pytest.approx(exact, rel=2.0e-3)
    assert fine.network.gap.min() == 0.0
    assert fine.report["partly_touching_broken_faces"] == 1
    assert build_deap_crack_network(case, 1).network.void_volume() > 1.05 * exact


# ------------------------------------------------------------------ options and bad files
def flat_faces():
    return strip(line((0.0, 0.5), (1.0, 0.5)), (0, 0, GAP), (0, 0, 0))


def test_files_without_elements_take_the_side_from_crack_open(tmp_path):
    faces = flat_faces()
    faces[3] = (faces[3][0], (0, 0, 0), (0, 0, GAP))
    full = build_deap_crack_network(write_case(tmp_path / "a", faces), 1).network
    bare = build_deap_crack_network(write_case(tmp_path / "b", faces, elements=False), 1).network
    assert np.array_equal(full.gap, bare.gap) and np.any(bare.gap == 0.0)


def test_rounding_noise_in_shared_points_does_not_cut_the_crack(tmp_path):
    noise = np.random.default_rng(1)
    faces = [
        (polygon + noise.uniform(-1e-13, 1e-13, polygon.shape), above, below)
        for polygon, above, below in flat_faces()
    ]
    network = build_deap_crack_network(write_case(tmp_path, faces), 1).network
    assert set(network.component_labels()) == {0}


def test_only_faces_broken_at_the_time_step_count(tmp_path):
    case = write_case(tmp_path, flat_faces(), steps=3, late=4)
    early, last = build_deap_crack_network(case, 2), build_deap_crack_network(case, 3)
    assert early.report["broken_faces"] == 12 and last.report["broken_faces"] == 16
    assert early.network.gap == pytest.approx(2 * GAP / 3)
    with pytest.raises(ValueError, match="time step 4 is not in the file"):
        build_deap_crack_network(case, 4)
    with pytest.raises(ValueError, match="no broken faces"):
        build_deap_crack_network(case, 0)


def test_orientation_turns_the_axes_like_the_surface_fit(tmp_path):
    case = write_case(tmp_path, flat_faces())
    network = build_deap_crack_network(case, 1, orientation="ZX", flow_direction="+z").network
    # Columns are now global z, x, y; the flow runs along global y as before.
    assert np.allclose(network.vertices[:, 0], 0.5)
    assert np.allclose(network.vertices[network.edge_tags["inlet"], 2], 0.0)


def test_refinement_and_round_holes_in_a_branching_crack(tmp_path):
    result = build_deap_crack_network(
        write_case(tmp_path, crossing_faces()),
        1,
        max_edge=0.1,
        holes=[RoundHole("probe", (0.25, 0.5), 0.05)],
    )
    network = result.network
    edges = network.edge_table()[0]
    assert np.linalg.norm(np.diff(network.vertices[edges], axis=1)[:, 0], axis=1).max() <= 0.1
    assert 2.0 - network.face_areas().sum() == pytest.approx(np.pi * 0.05**2, rel=0.01)
    assert length(network, "hole:probe") == pytest.approx(2 * np.pi * 0.05, rel=0.01)


def test_side_tolerance_tags_edges_just_inside_the_box(tmp_path):
    case = write_case(tmp_path, flat_faces(), box=((0, 0, 0), (1, 1.0003, 1)))
    assert len(build_deap_crack_network(case, 1).network.edge_tags["outlet"]) == 0
    loose = build_deap_crack_network(case, 1, side_tolerance=1.0e-3)
    assert length(loose.network, "outlet") == pytest.approx(1.0)
    assert loose.report["open_path"] is True


def test_a_crack_that_stops_inside_has_no_open_path(tmp_path):
    faces = strip(line((0.0, 0.5), (1.0, 0.5)), (0, 0, GAP), (0, 0, 0))
    inner = [face for face in faces if face[0][:, 1].max() < 0.9]
    result = build_deap_crack_network(write_case(tmp_path, inner), 1)
    assert len(result.network.edge_tags["outlet"]) == 0
    assert result.report["open_path"] is False
    assert any("no open path" in text for text in result.report["warnings"])


def test_a_face_stored_once_is_kept_with_a_warning(tmp_path):
    case = write_case(tmp_path, flat_faces())
    with h5py.File(case / "deap_post.h5", "r+") as post:
        kept = post["vs_broken_connect"][6:]
        opening = {name: post[name][1:] for name in post if name.startswith("crack_open")}
        count = post["nSurfaces_per_time_step"][:] - np.array([0, 1])
        for name, values in {
            "vs_broken_connect": kept,
            "nSurfaces_per_time_step": count,
            **opening,
        }.items():
            del post[name]
            post[name] = values
    result = build_deap_crack_network(case, 1)
    assert result.network.face_areas().sum() == pytest.approx(1.0)
    assert any("no partner" in text for text in result.report["warnings"])


def test_git_lfs_pointer_and_missing_files_are_named(tmp_path):
    with pytest.raises(FileNotFoundError, match="deap_post.h5"):
        build_deap_crack_network(tmp_path, 1)
    (tmp_path / "deap_post.h5").write_text("version https://git-lfs.github.com/spec/v1\n")
    with pytest.raises(ValueError, match="git lfs pull"):
        build_deap_crack_network(tmp_path, 1)


# ------------------------------------------------------------------ the real case
def raw_sums(step=10):
    """Open area and void volume added up straight from the file, face by face."""

    with h5py.File(SIMPLE / "deap_post.h5") as post:
        points, moves = post["v_elem_coord"][:], post[f"disp_{step:04d}"][:]
        opening, stream = post[f"crack_open_{step:04d}"][:], post["vs_broken_connect"][:]
        count = int(post["nSurfaces_per_time_step"][step])
    records, cursor = [], 0
    for _ in range(count):
        size = stream[cursor + 1]
        records.append(stream[cursor + 2 : cursor + 2 + size])
        cursor += 2 + size
    area = volume = 0.0
    for number in range(0, count, 2):
        one, two = records[number], records[number + 1]
        assert np.array_equal(points[one], points[two])
        if opening[number] < 1.0e-6:
            continue
        jump = moves[two] - moves[one]
        for k in range(1, len(one) - 1):
            corner = [0, k, k + 1]
            normal = 0.5 * np.cross(*(points[one[corner[1:]]] - points[one[0]]))
            area += np.linalg.norm(normal)
            volume += abs(np.mean(jump[corner], axis=0) @ normal)
    return area, volume


def test_simple_case_keeps_open_area_and_void_volume():
    result = build_deap_crack_network(SIMPLE, 10)
    network = result.network
    area, volume = raw_sums()
    opened = network.face_gaps() > 1.0e-6
    assert network.face_areas()[opened].sum() == pytest.approx(area, rel=1.0e-3)
    assert network.void_volume() == pytest.approx(volume, rel=1.0e-3)
    assert result.report["broken_faces"] == 90
    assert result.report["warnings"] == []
    for direction in ("+x", "+y"):
        assert build_deap_crack_network(SIMPLE, 10, flow_direction=direction).report["open_path"]


# ------------------------------------------------------------------ sealed edges
def simple_config():
    return SurfaceConfig(
        SIMPLE, 10, span=0.6, grid_resolution=20, opening_threshold=1.0e-5, orientation="XY"
    )


def leak(x, y, lower, upper, direction):
    settings = LCLSettings(inlet_pressure="111325", flow_direction=direction)
    return solve_lcl(x, y, lower, upper, settings).cases[0].summary["mass_flow_kg_s"]


@pytest.fixture(scope="module")
def fitted():
    return reconstruct_surface(simple_config())


def test_default_fit_seals_the_simple_crack_and_the_repair_opens_it(fitted):
    before = fitted.z_max.copy()
    repaired = repair_sealed_edges(simple_config(), fitted)
    assert np.array_equal(fitted.z_max, before)
    assert np.count_nonzero(fitted.z_max == fitted.z_min) == 39
    assert np.all(repaired.z_max - repaired.z_min > 9.0e-4)
    assert np.array_equal(repaired.z_min, fitted.z_min)
    changed = repaired.z_max != fitted.z_max
    assert changed.sum() == 39 and changed[0].all() and changed[:, 0].all()
    for direction in ("+x", "+y"):
        assert leak(fitted.x, fitted.y, fitted.z_min, fitted.z_max, direction) == 0.0
        flow = leak(repaired.x, repaired.y, repaired.z_min, repaired.z_max, direction)
        assert 0.03 < flow < 0.06


def test_repair_never_opens_real_contact():
    axis = np.linspace(0.0, 1.0, 6)
    x, y = np.meshgrid(axis, axis)
    lower, opening = np.zeros((6, 6)), np.full((6, 6), GAP)
    opening[:, 0] = opening[0, :] = 0.0  # outside the data, closed by the fit
    opening[3, 1] = opening[3, 3] = 0.0  # contact inside the data
    opening[5, 2:] = 0.0  # contact along a side the data does cover
    data = (1.0e-5, 1.0, 1.0e-5, 1.0)
    upper = reopen_sealed_edges(x, y, lower, lower + opening, data, (0.0, 1.0, 0.0, 1.0))
    expected = opening.copy()
    expected[0, :] = GAP
    expected[1:, 0] = GAP
    expected[3, 0] = 0.0  # next to contact: stays closed
    assert np.array_equal(upper, expected)


def test_repair_leaves_a_crack_that_ends_inside_the_domain_closed():
    axis = np.linspace(0.0, 1.0, 6)
    x, y = np.meshgrid(axis, axis)
    opening = np.full((6, 6), GAP)
    opening[:, :2] = 0.0
    crack = (0.35, 1.0, 0.0, 1.0)
    upper = reopen_sealed_edges(x, y, 0 * x, opening, crack, crack)
    assert np.array_equal(upper, opening)
    # Undeformed crack up to x = 0.2: only that column was sealed by mistake.
    upper = reopen_sealed_edges(x, y, 0 * x, opening, crack, (0.2, 1.0, 0.0, 1.0))
    assert np.all(upper[:, 0] == 0.0) and np.all(upper[:, 1] == GAP)


def test_repair_reaches_a_round_specimen_whose_flat_facets_end_just_short(tmp_path):
    """A disc made of flat facets ends a little inside its bounding box."""

    def fit(end):
        up = np.array([0.0, 0.0, GAP])
        faces = strip(line((0.0, 0.5), (end, 0.5)), up, 0 * up)
        # Step 2: the fit reads the number of broken faces of the step before.
        case = write_case(tmp_path / str(end), faces, steps=2)
        config = SurfaceConfig(
            case, 2, span=0.6, grid_resolution=10, opening_threshold=1.0e-6, orientation="XY"
        )
        return config, reconstruct_surface(config)

    config, short = fit(0.9998)
    assert np.all((short.z_max == short.z_min)[:, -1])
    repaired = repair_sealed_edges(config, short)
    assert np.allclose(repaired.z_max - repaired.z_min, GAP)
    assert repaired.metadata["reopened_edge_points"] == len(short.y)
    # A crack that stops well before the side keeps its closed end.
    config, inside = fit(0.85)
    kept = repair_sealed_edges(config, inside)
    assert np.array_equal(kept.z_max, inside.z_max)
    # So does the first one when no shortfall is tolerated.
    config, short = fit(0.9998)
    kept = repair_sealed_edges(config, short, side_tolerance=0.0)
    assert np.array_equal(kept.z_max, short.z_max)
