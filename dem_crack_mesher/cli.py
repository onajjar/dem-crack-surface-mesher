"""Commands of ``python dem_crack_mesher.py`` (also ``python -m dem_crack_mesher``).

Each command hands its arguments to the ``main`` of one module, so
``python dem_crack_mesher.py headless --help`` shows that module's own help.
Without a command, or with an option first (``--headless CONFIG``), the
arguments go to the Scientific Workbench.
"""

from __future__ import annotations

import importlib
import sys

PROGRAM = "dem_crack_mesher.py"
WORKBENCH = "dem_crack_mesher.app.castem_pipeline_gui_scientific"

#: command -> (module whose ``main`` runs, what it does)
COMMANDS: dict[str, tuple[str, str]] = {
    "workbench": (WORKBENCH, "open the Scientific Workbench (the default)"),
    "headless": (
        "dem_crack_mesher.app.castem_pipeline_headless",
        "run an INI configuration without a window",
    ),
    "lcl-results": (
        "dem_crack_mesher.app.lcl_gui",
        "open the LCL post-processing window on a result folder",
    ),
    "lcl-flow": ("dem_crack_mesher.flow.lcl_flow", "local cubic law (LCL) flow solver"),
    "crack-leak": (
        "dem_crack_mesher.flow.crack_leak",
        "air leak through a DEAP crack or a surface, also at high pressure",
    ),
    "lcl-castem-deck": (
        "dem_crack_mesher.flow.lcl_castem",
        "write the Cast3M deck template of the LCL solver",
    ),
    "openfoam-export": (
        "dem_crack_mesher.flow.openfoam_export",
        "export a crack volume mesh as an OpenFOAM case",
    ),
    "openfoam-run": (
        "dem_crack_mesher.flow.openfoam_runner",
        "run an exported OpenFOAM case (WSL on Windows)",
    ),
    "deap-fit": (
        "dem_crack_mesher.surface.deap_crack_surface",
        "fit a smoothed crack surface to DEAP output",
    ),
    "castem-gui": (
        "dem_crack_mesher.castem.castem_workflow",
        "open the original Cast3M workflow window (formerly T13)",
    ),
}
#: old command names that still work
ALIASES = {"baseline-gui": "castem-gui"}


def usage() -> str:
    width = max(map(len, COMMANDS))
    lines = [
        f"Usage: python {PROGRAM} [COMMAND] [ARGUMENTS]",
        "",
        "Without a command the Scientific Workbench opens.",
        f"  python {PROGRAM} --headless CONFIG [--surface-mode MODE] [--validate-only]",
        "runs an INI configuration without a window (same as the headless command).",
        "",
        "Commands (add --help after one for its own options):",
    ]
    lines += [f"  {name:<{width}}  {text}" for name, (_, text) in COMMANDS.items()]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if args and args[0] in {"-h", "--help", "help"}:
        print(usage())
        return 0
    if args and not args[0].startswith("-"):
        command = ALIASES.get(args[0], args[0])
        args.pop(0)
        if command not in COMMANDS:
            print(f"ERROR: unknown command: {command}\n\n{usage()}", file=sys.stderr)
            return 2
        module_name = COMMANDS[command][0]
    else:
        command, module_name = "", WORKBENCH
    module = importlib.import_module(module_name)
    sys.argv = [f"{PROGRAM} {command}".strip(), *args]
    if module_name == WORKBENCH:
        return module.main(args)
    result = module.main()
    return result if isinstance(result, int) else 0
