"""Cast3M workflow runs: the Workbench base window and the mesh-run helpers.

``castem_workflow.py`` (the original program, kept unchanged) generates the
Cast3M mesh program; this module patches it (chambers, STL), runs Cast3M,
checks and merges the outputs. The Workbench and the headless runner use it
for the Cast3M mesh mode, an optional comparison with the Python mesher.
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

from dem_crack_mesher.castem import castem_workflow
from dem_crack_mesher.mesh.bdf_compat import merge_bdfs_compatible
from dem_crack_mesher.mesh.chamber_geometry import (
    CHAMBER_OUTPUT_NAMES,
    chambers_from_params,
    patch_chamber_program,
)
from dem_crack_mesher.mesh.stl_export import (
    active_native_stl_sort_lines,
    comment_native_stl_export,
    export_boundary_bdfs_to_stl,
)
from dem_crack_mesher.runtime.platform_runtime import (
    castem_command,
    install_legacy_resolvers,
    resolve_castem_exe,
)

install_legacy_resolvers(castem_workflow)

MESH_OUTPUT_PATTERNS = (
    "castem_mesh_*.bdf",
    "castem_mesh_*.med",
    "castem_mesh_*.stl",
    "combined*.bdf",
    "python_hole_fill_*.bdf",
    "python_mesh_preview.png",
    "mesh_frame.json",
)


def existing_mesh_outputs(workdir: Path) -> tuple[Path, ...]:
    """Return fixed-name mesh artifacts that could contaminate a later run."""

    found: dict[Path, None] = {}
    for pattern in MESH_OUTPUT_PATTERNS:
        for path in workdir.glob(pattern):
            if path.is_file():
                found[path] = None
    return tuple(sorted(found, key=lambda item: item.name.lower()))


def archive_existing_mesh_outputs(workdir: Path, log) -> Path | None:
    """Move prior mesh artifacts aside so a new run cannot merge stale files."""

    artifacts = existing_mesh_outputs(workdir)
    if not artifacts:
        return None
    archive_root = workdir / "_previous_mesh_runs"
    archive_name = datetime.now().strftime("%Y%m%d-%H%M%S")
    archive = archive_root / archive_name
    suffix = 1
    while archive.exists():
        archive = archive_root / f"{archive_name}-{suffix}"
        suffix += 1
    archive.mkdir(parents=True)
    for path in artifacts:
        path.replace(archive / path.name)
    log(
        f"Archived {len(artifacts)} previous mesh artifact(s) in "
        f"{archive.relative_to(workdir)}\n"
    )
    return archive


def expected_mesh_output_names(params: castem_workflow.CastemMainParams) -> tuple[str, ...]:
    """List Cast3M BDF outputs required before merge or success reporting."""

    names = [
        "castem_mesh_v.bdf",
        "castem_mesh_surf_min.bdf",
        "castem_mesh_surf_max.bdf",
        "castem_mesh_surf_mean.bdf",
        "castem_mesh_surf_xmin.bdf",
        "castem_mesh_surf_xmax.bdf",
        "castem_mesh_surf_ymin.bdf",
        "castem_mesh_surf_ymax.bdf",
    ]
    if params.holes_enabled:
        names.extend(
            f"castem_mesh_surf_trou_{index}.bdf"
            for index in range(1, len(params.holes) + 1)
        )
    if chambers_from_params(params).enabled:
        names.extend(CHAMBER_OUTPUT_NAMES)
    return tuple(names)


def missing_mesh_outputs(workdir: Path, params: castem_workflow.CastemMainParams) -> tuple[str, ...]:
    return tuple(
        name for name in expected_mesh_output_names(params) if not (workdir / name).is_file()
    )


def patch_mesh_program(template: str, params: castem_workflow.CastemMainParams) -> str:
    """Patch a mesh program and disable Cast3M's fragile native STL writer."""

    program = castem_workflow.patch_dgibi_main_program(template, params)
    program = patch_chamber_program(program, chambers_from_params(params))
    if params.opti_stl:
        program = comment_native_stl_export(program)
        active = active_native_stl_sort_lines(program)
        if active:
            raise RuntimeError(
                "Generated DGIBI still contains active native STL statements: "
                + ", ".join(active)
            )
    return program


class CastemWorkflowApp(castem_workflow.App):
    """The original window with a checked, archiving Cast3M mesh run."""

    def __init__(self) -> None:
        super().__init__()
        self.title("Cast3M workflow")

    def _run(self) -> None:
        try:
            params = self._read_params()
            self._validate_params(params)
            dgibi = Path(self.dgibi_var.get().strip())
            if not dgibi.exists():
                raise FileNotFoundError("DGIBI template not found.")

            workdir = castem_workflow.ensure_dir(self.workdir_var.get().strip())
            castem_exe = resolve_castem_exe(self.castem_version_var.get())
            csv_x = Path(self.csv_x_var.get().strip())
            csv_y = Path(self.csv_y_var.get().strip())
            csv_zmax = Path(self.csv_zmax_var.get().strip())
            csv_zmin = Path(self.csv_zmin_var.get().strip())
            for source in (csv_x, csv_y, csv_zmax, csv_zmin):
                if not source.exists():
                    raise FileNotFoundError(f"CSV not found:\n{source}")

            archive_existing_mesh_outputs(workdir, self._log)
            template_text = dgibi.read_text(encoding="utf-8", errors="ignore")
            patched = patch_mesh_program(template_text, params)
            mode_suffix = "_chambers" if chambers_from_params(params).enabled else "_castem"
        except Exception as exc:
            castem_workflow.messagebox.showerror("Error", str(exc))
            return

        self._log("\n===== MESH RUN START =====\n")
        self._log(f"Workdir: {workdir}\n")
        if params.opti_stl:
            self._log(
                "Native Cast3M STL block is commented out; boundary BDF files "
                "will be converted to high-precision ASCII STL by Python.\n"
            )

        names = self._expected_csv_names(params)
        castem_workflow.safe_copy(csv_x, workdir / names["xrange"])
        castem_workflow.safe_copy(csv_y, workdir / names["yrange"])
        castem_workflow.safe_copy(csv_zmax, workdir / names["zfit_zmax"])
        castem_workflow.safe_copy(csv_zmin, workdir / names["zfit_zmin"])

        out_dgibi = workdir / (
            f"{dgibi.stem}{mode_suffix}_ti{params.re_ti}_crpa{params.re_crpa}_"
            f"smfa{params.re_smfa_int}_numsp{params.re_numspa}_opmin{params.re_opmin_int}.dgibi"
        )
        out_dgibi.write_text(patched, encoding="utf-8")
        self._log(f"Generated DGIBI: {out_dgibi.name}\n")

        cmd = castem_command(castem_exe, out_dgibi)

        def after_castem(return_code: int) -> None:
            if return_code != 0:
                castem_workflow.messagebox.showerror("CASTEM error", f"CASTEM failed, return code {return_code}")
                self._log("===== MESH RUN END (FAILED) =====\n")
                return

            missing = missing_mesh_outputs(workdir, params)
            if missing:
                message = "Cast3M returned 0 but did not create fresh expected outputs: " + ", ".join(missing)
                castem_workflow.messagebox.showerror("Incomplete Cast3M output", message)
                self._log(message + "\n===== MESH RUN END (FAILED) =====\n")
                return

            if params.opti_stl:
                export_boundary_bdfs_to_stl(
                    workdir,
                    hole_count=len(params.holes) if params.holes_enabled else 0,
                    include_chambers=chambers_from_params(params).enabled,
                    log=self._log,
                )

            if self.do_merge_var.get():
                combined = merge_bdfs_compatible(castem_workflow, workdir, self._log)
                if combined is not None:
                    named = workdir / (
                        f"combined_ti{params.re_ti}_crpa{params.re_crpa}_smfa{params.re_smfa_int}_"
                        f"numsp{params.re_numspa}_opmin{params.re_opmin_int}.bdf"
                    )
                    if named.exists():
                        named.unlink()
                    combined.replace(named)
                    self._log(f"Final combined: {named.name}\n")

            self._log("===== MESH RUN END =====\n")

        self._log("Running the Cast3M workflow mesh...\n")
        return self._stream_process_to_log(cmd, workdir, on_done=after_castem)
