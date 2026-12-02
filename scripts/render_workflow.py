"""Render docs/workflow.puml to docs/assets/workflow.png with PlantUML.

PlantUML needs Java and Graphviz. The command is taken from the ``PLANTUML_JAR``
environment variable (path of ``plantuml.jar``, run with ``java``) or, when it is
not set, from a ``plantuml`` launcher on ``PATH``.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "docs" / "workflow.puml"
OUTPUT = ROOT / "docs" / "assets" / "workflow.png"


def plantuml_command() -> list[str]:
    """Return the command that starts PlantUML, without its arguments."""

    jar = os.environ.get("PLANTUML_JAR")
    if jar:
        java = shutil.which("java")
        if java is None:
            raise SystemExit("PLANTUML_JAR is set, but java was not found on PATH.")
        return [java, "-Djava.awt.headless=true", "-jar", jar]
    launcher = shutil.which("plantuml")
    if launcher is None:
        raise SystemExit(
            "PlantUML was not found. Install it (https://plantuml.com/download) so that "
            "'plantuml' is on PATH, or set PLANTUML_JAR to the path of plantuml.jar."
        )
    return [launcher]


def main() -> int:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    command = [*plantuml_command(), "-tpng", "-o", str(OUTPUT.parent), str(SOURCE)]
    completed = subprocess.run(command, check=False)
    if completed.returncode != 0:
        print(f"PlantUML failed with exit code {completed.returncode}.", file=sys.stderr)
        return completed.returncode
    if not OUTPUT.exists():
        print(f"PlantUML ran but did not write {OUTPUT}.", file=sys.stderr)
        return 1
    print(f"Wrote {OUTPUT} ({OUTPUT.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
