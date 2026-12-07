from __future__ import annotations

from dem_crack_mesher.app.castem_mesh_run import (
    archive_existing_mesh_outputs,
    expected_mesh_output_names,
)
from dem_crack_mesher.castem import castem_workflow


def test_previous_fixed_name_outputs_are_archived_before_reuse(tmp_path) -> None:
    workdir = tmp_path / "test-mesh-archive"
    workdir.mkdir(parents=True)
    previous = (workdir / "castem_mesh_v.bdf", workdir / "castem_mesh_surf_trou_3.bdf")
    for path in previous:
        path.write_text("previous run\n", encoding="ascii")
    unrelated = workdir / "notes.txt"
    unrelated.write_text("keep\n", encoding="ascii")
    messages: list[str] = []

    archive = archive_existing_mesh_outputs(workdir, messages.append)

    assert archive is not None
    assert all(not path.exists() for path in previous)
    assert all((archive / path.name).is_file() for path in previous)
    assert unrelated.is_file()
    assert "Archived 2 previous mesh artifact(s)" in "".join(messages)


def test_expected_output_manifest_matches_enabled_holes() -> None:
    params = castem_workflow.CastemMainParams(
        holes_enabled=True,
        holes=(castem_workflow.Hole(0.0, 0.0, 0.1), castem_workflow.Hole(0.3, 0.0, 0.1)),
    )

    names = expected_mesh_output_names(params)

    assert "castem_mesh_v.bdf" in names
    assert "castem_mesh_surf_trou_1.bdf" in names
    assert "castem_mesh_surf_trou_2.bdf" in names
    assert "castem_mesh_surf_trou_3.bdf" not in names
