"""Mesh outputs in the original DEAP frame (``mesh_frame.py``)."""

import json
import struct
from pathlib import Path

import numpy as np
import pytest

from dem_crack_mesher.app import castem_pipeline_headless as headless
from dem_crack_mesher.flow import openfoam_export as of
from dem_crack_mesher.mesh import mesh_frame as mf
from dem_crack_mesher.mesh.python_hole_interpolation import _nastran_float
from dem_crack_mesher.mesh.python_volume_mesher import write_python_mesh_outputs, write_volume_bdf
from tests.test_openfoam_export import _params, _read_foam_lists, _surfaces

ZX_TAG = mf.FRAME_TAG.encode()


def _points(count=8, seed=7):
    rng = np.random.default_rng(seed)
    scales = np.array([0.6, 0.45, 2.0e-4])
    return rng.uniform(-1.0, 1.0, (count, 3)) * scales + np.array([0.0, 0.0, -0.55])


def _untagged(path: Path, tmp_path: Path) -> Path:
    """A copy without the frame comment: read_bdf then returns the raw coordinates."""

    lines = [line for line in path.read_bytes().splitlines(True) if not line.startswith(ZX_TAG)]
    copy = tmp_path / f"raw_{path.name}"
    copy.write_bytes(b"".join(lines))
    return copy


def test_axis_permutations() -> None:
    point = np.array([[1.0, 2.0, 3.0]])
    # fitted = deap[:, (2, 0, 1)]: fitted x = DEAP Z, y = DEAP X, z = DEAP Y.
    assert mf.fitted_to_deap(point, "ZX").tolist() == [[2.0, 3.0, 1.0]]
    assert mf.fitted_to_deap(point, "YZ").tolist() == [[3.0, 1.0, 2.0]]
    assert mf.fitted_to_deap(point, "XY").tolist() == [[1.0, 2.0, 3.0]]
    assert mf.axis_map("ZX") == {"x": "Z", "y": "X", "z": "Y"}
    for orientation in mf.ORIENTATION_COLUMNS:
        matrix = mf.fitted_to_deap(np.eye(3), orientation)
        assert np.linalg.det(matrix) == pytest.approx(1.0)  # a rotation, no mirror
        points = _points()
        assert np.array_equal(mf.deap_to_fitted(mf.fitted_to_deap(points, orientation), orientation), points)


def test_resolve_output_orientation() -> None:
    assert mf.resolve_output_orientation("deap", None, "csv") == "ZX"
    assert mf.resolve_output_orientation("DEAP", "yz", "deap") == "YZ"
    assert mf.resolve_output_orientation("fitted", "ZX", "csv") is None
    assert mf.resolve_output_orientation("deap", "ZX", "fractal") is None
    assert mf.resolve_output_orientation("deap", "ZX", "constant") is None
    with pytest.raises(ValueError, match="output_frame"):
        mf.resolve_output_orientation("rotated", "ZX", "csv")
    with pytest.raises(ValueError, match="orientation"):
        mf.resolve_output_orientation("deap", "XZ", "csv")


def test_nastran_real_keeps_full_precision_in_16_characters() -> None:
    for value in (0.0, -0.6, 0.123456789012345, -0.4999999999999, 1.0e-5, -2.5e-9, 123456.789):
        text = _nastran_float(value)
        assert len(text) <= 16
        assert float(of.nastran_float(text)) == pytest.approx(value, rel=1.0e-12, abs=1.0e-14)
    assert _nastran_float(-0.123456789012345) == "-0.1234567890123"
    with pytest.raises(ValueError):
        _nastran_float(float("nan"))


def test_large_field_bdf_round_trip(tmp_path) -> None:
    points = _points()
    path = tmp_path / "castem_mesh_v.bdf"
    write_volume_bdf(path, points, np.arange(8).reshape(1, 8))
    original = path.read_bytes()
    fitted = of.read_bdf(path).points

    assert mf.rewrite_bdf(path, "ZX") == 8
    assert mf.bdf_frame(path) == "ZX"
    data = of.read_bdf(path)
    assert data.deap_orientation == "ZX"
    assert np.array_equal(data.points, fitted)  # readers return the fitted frame
    raw = of.read_bdf(_untagged(path, tmp_path)).points
    assert np.array_equal(raw, mf.fitted_to_deap(fitted, "ZX"))  # same digits, other fields
    assert data.cells == of.read_bdf(_untagged(path, tmp_path)).cells

    assert mf.rewrite_bdf(path, "zx") == 0  # already in that frame
    assert mf.rewrite_bdf(path, "YZ") == 8
    assert np.array_equal(of.read_bdf(path).points, fitted)
    assert mf.rewrite_bdf(path, None) == 8
    assert mf.bdf_frame(path) is None
    lines = path.read_bytes().splitlines(True)
    assert lines[0].startswith(ZX_TAG + b" FITTED")
    assert b"".join(lines[1:]) == original  # exact bytes, padding included


def test_small_and_free_field_bdf(tmp_path) -> None:
    source = tmp_path / "combined_mesh.bdf"
    source.write_text(
        "BEGIN BULK\n"
        f"{'GRID':<8}{1:>8}{'':>8}{'0.1':>8}{'-0.2':>8}{'3.0E-3':>8}\n"
        "GRID,2,,0.4,-0.5,6.0e-3\n"
        "GRID*,3,,0.7,-0.8\n"
        "*,9.0e-3\n"
        f"{'GRID':<8}{4:>8}{'':>8}{'1.5':>8}{'2.5':>8}0.5\n"  # short last field
        "ENDDATA\n",
        encoding="ascii",
    )
    fitted = of.read_bdf(source).points
    target = tmp_path / "deap.bdf"
    assert mf.rewrite_bdf(source, "ZX", target=target) == 4
    assert np.array_equal(of.read_bdf(target).points, fitted)
    assert np.array_equal(
        of.read_bdf(_untagged(target, tmp_path)).points, mf.fitted_to_deap(fitted, "ZX")
    )
    text = target.read_text(encoding="ascii")
    assert "GRID,2,,-0.5,6.0e-3,0.4" in text
    assert "GRID*,3,,-0.8,9.0e-3\n*,0.7" in text
    mf.rewrite_bdf(target, None)
    assert target.read_bytes().split(b"\n", 1)[1] == source.read_bytes()


def _ascii_stl(path: Path, triangles: np.ndarray) -> None:
    rows = ["solid crack"]
    for triangle in triangles:
        normal = np.cross(triangle[1] - triangle[0], triangle[2] - triangle[0])
        rows.append("  facet normal " + " ".join(repr(float(v)) for v in normal))
        rows.append("    outer loop")
        rows.extend("      vertex " + " ".join(repr(float(v)) for v in vertex) for vertex in triangle)
        rows.append("    endloop")
        rows.append("  endfacet")
    rows.append("endsolid crack")
    path.write_text("\n".join(rows) + "\n", encoding="ascii")


def _read_ascii_stl(path: Path) -> np.ndarray:
    values = [
        [float(token) for token in line.split()[-3:]]
        for line in path.read_text(encoding="ascii").splitlines()
        if line.strip().startswith("vertex")
    ]
    return np.array(values).reshape(-1, 3, 3)


def test_stl_rewrite_ascii_and_binary(tmp_path) -> None:
    triangles = _points(6).reshape(2, 3, 3)
    order = mf._inverse(mf.orientation_columns("ZX"))
    ascii_path = tmp_path / "castem_mesh_surf_all.stl"
    _ascii_stl(ascii_path, triangles)
    assert mf.rewrite_stl(ascii_path, order) == 2
    assert np.array_equal(_read_ascii_stl(ascii_path), mf.fitted_to_deap(triangles, "ZX"))

    binary_path = tmp_path / "castem_mesh_binary.stl"
    records = b"".join(
        struct.pack("<12fH", *np.zeros(3), *triangle.ravel(), 0) for triangle in triangles
    )
    original = b"binary".ljust(80, b" ") + struct.pack("<I", 2) + records
    binary_path.write_bytes(original)
    assert mf.rewrite_stl(binary_path, order) == 2
    data = np.frombuffer(binary_path.read_bytes(), mf._STL_RECORD, offset=84)
    expected = mf.fitted_to_deap(triangles.astype(np.float32), "ZX")
    assert np.array_equal(data["vertices"], expected)
    mf.rewrite_stl(binary_path, mf.orientation_columns("ZX"))
    assert binary_path.read_bytes() == original


def test_med_rewrite(tmp_path) -> None:
    h5py = pytest.importorskip("h5py")
    points = _points(5)
    path = tmp_path / "castem_mesh_v.med"
    with h5py.File(path, "w") as med:
        group = med.create_group("ENS_MAA/mesh/-0000000000000000001-0000000000000000001/NOE")
        group.create_dataset("COO", data=points.T.ravel())  # non-interlaced x.., y.., z..
    order = mf._inverse(mf.orientation_columns("ZX"))
    assert mf.rewrite_med(path, order) == 5
    with h5py.File(path, "r") as med:
        stored = med["ENS_MAA/mesh/-0000000000000000001-0000000000000000001/NOE/COO"][...]
    assert np.array_equal(stored.reshape(3, 5).T, mf.fitted_to_deap(points, "ZX"))


def test_run_directory_in_deap_frame_and_openfoam_points(tmp_path) -> None:
    workdir = tmp_path / "run"
    x, y, zmin, zmax = _surfaces(warp=2.0e-4)
    write_python_mesh_outputs(workdir, x, y, zmin, zmax, _params(chambers=True), export_med=False)
    fitted = of.build_polymesh(of.mesh_from_workdir(workdir))

    summary = mf.apply_output_frame(workdir, "ZX")
    bdfs = sorted(workdir.glob("castem_mesh*.bdf"))
    assert summary["frame"] == "deap" and summary["orientation"] == "ZX"
    assert sorted(summary["files"]) == sorted(path.name for path in bdfs)
    assert all(mf.bdf_frame(path) == "ZX" for path in bdfs)
    assert summary["counts"]["bdf_grids"] > 0
    again = mf.apply_output_frame(workdir, "ZX")
    assert again["counts"] == {"bdf_grids": 0, "stl_facets": 0, "med_nodes": 0}
    record = json.loads((workdir / mf.FRAME_RECORD).read_text(encoding="utf-8"))
    assert record["fitted_axis_to_deap_axis"] == {"x": "Z", "y": "X", "z": "Y"}

    source = of.mesh_from_workdir(workdir)
    assert source.deap_orientation == "ZX"
    poly = of.build_polymesh(source)
    assert np.array_equal(poly.points, fitted.points)
    assert poly.report["quality"]["nonpositive_volumes"] == 0

    exported = of.export_workdir(workdir, of.OpenFOAMSettings(write_format="binary"))
    points = _read_foam_lists(exported.case_directory / "constant" / "polyMesh" / "points")[0]
    assert np.array_equal(points.reshape(-1, 3), mf.fitted_to_deap(poly.points, "ZX"))
    report = json.loads((exported.case_directory / of.EXPORT_MARKER).read_text())
    assert report["coordinate_frame"]["orientation"] == "ZX"

    exported = of.export_workdir(
        workdir, of.OpenFOAMSettings(write_format="binary"), output_orientation=None
    )
    points = _read_foam_lists(exported.case_directory / "constant" / "polyMesh" / "points")[0]
    assert np.array_equal(points.reshape(-1, 3), poly.points)


def _headless_config(tmp_path: Path, mesh_lines: list[str]) -> Path:
    x, y, zmin, zmax = _surfaces(warp=2.0e-4)
    names = {}
    for stem, matrix in (("xrange", x), ("yrange", y), ("zfit_zmin", zmin), ("zfit_zmax", zmax)):
        path = tmp_path / f"{stem}_ti60_crpa1_smfa5_numsp50_opmin1.csv"
        np.savetxt(path, matrix, delimiter=",", fmt="%.15g")
        names[stem] = path.name
    config = tmp_path / "run.ini"
    config.write_text(
        "\n".join(
            [
                "[run]",
                "operation = mesh",
                "working_directory = work",
                "[files]",
                f"x_csv = {names['xrange']}",
                f"y_csv = {names['yrange']}",
                f"zmin_csv = {names['zfit_zmin']}",
                f"zmax_csv = {names['zfit_zmax']}",
                "[surface]",
                "mode = csv",
                "orientation = ZX",
                "[mesh]",
                "mode = python_only",
                "elements_x = 1",
                "elements_y = 1",
                "elements_z = 2",
                "geometric_tolerance = 1e-10",
                "z_inflation_factor = 1.0",
                "hole_radial_cells = 6",
                "hole_outer_inner_ratio = 5",
                "export_med = false",
                "open_gmsh = false",
                "export_stl = false",
                "merge_bdfs = true",
                "export_openfoam = true",
                *mesh_lines,
                "[holes]",
                "enabled = false",
                "[fiss]",
                "model = POISEU_GELAIN_2012",
                "gas = PARF",
                "condensation = MASS",
                "critical_reynolds = 10",
                "wall_temperature = 25",
                "downstream_pressure = 101325",
                "steam_pressure = 0",
                "line_subdivisions = 5",
                "pressure_mode = single",
                "pressure_in = 5e5",
                "temperature_mode = single",
                "temperature_in = 25",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return config


def test_headless_output_frame_settings(tmp_path) -> None:
    setup = headless.load_setup(_headless_config(tmp_path, []))
    assert (setup.output_frame, setup.output_orientation) == ("deap", "ZX")
    setup = headless.load_setup(_headless_config(tmp_path, ["output_orientation = yz"]))
    assert setup.output_orientation == "YZ"
    setup = headless.load_setup(_headless_config(tmp_path, ["output_frame = rotated"]))
    with pytest.raises(ValueError, match="output_frame"):
        headless.validate_setup(setup)


def test_headless_csv_run_writes_deap_frame(tmp_path) -> None:
    assert headless.main([str(_headless_config(tmp_path, ["output_frame = deap"]))]) == 0
    work = tmp_path / "work"
    summary = json.loads((work / "headless-run-report.json").read_text())
    frame = summary["mesh"]["coordinate_frame"]
    assert frame["frame"] == "deap" and frame["orientation"] == "ZX"
    combined = sorted(work.glob("combined_*.bdf"))
    assert combined and all(mf.bdf_frame(path) == "ZX" for path in combined)
    assert mf.bdf_frame(work / "castem_mesh_v.bdf") == "ZX"
    # Crack plane x-y and opening z of the fitted frame become DEAP Z-X and Y.
    raw = of.read_bdf(_untagged(work / "castem_mesh_v.bdf", tmp_path)).points
    fitted = of.read_bdf(work / "castem_mesh_v.bdf").points
    assert np.array_equal(raw[:, 1], fitted[:, 2])
    assert np.ptp(raw[:, 1]) < 0.1 * min(np.ptp(raw[:, 0]), np.ptp(raw[:, 2]))
    openfoam = summary["mesh"]["openfoam"]
    assert openfoam["success"] is True
    assert openfoam["coordinate_frame"]["orientation"] == "ZX"
    assert of.mesh_from_combined_bdf(combined[0]).deap_orientation == "ZX"
