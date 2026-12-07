"""Mesh modes: the Python mesher (the reference) and the Cast3M workflow.

``python_only`` builds the HEXA8 volume mesh in Python, without DGIBI, Cast3M
or Gmsh; it is the default and the reference. ``castem`` runs the original
Cast3M workflow (``dem_crack_mesher/castem/castem_workflow.py``, formerly
T13) for comparison or where the Python mesher cannot work, such as crack
walls that touch (zero aperture).
"""

from __future__ import annotations

PYTHON_MESHER = "python_only"
CASTEM_WORKFLOW = "castem"
MESH_MODES = (PYTHON_MESHER, CASTEM_WORKFLOW)
DEFAULT_MESH_MODE = PYTHON_MESHER

#: old mode names -> (current mode, note shown when an old name is read)
_OLD_NAMES = {
    "python": (
        PYTHON_MESHER,
        "mesh mode 'python' (bulk Python holes + Cast3M volume) was removed; "
        "the Python mesher (python_only) runs instead.",
    ),
    "reference": (
        CASTEM_WORKFLOW,
        "mesh mode 'reference' is now called 'castem' (the Cast3M workflow).",
    ),
    "baseline": (
        CASTEM_WORKFLOW,
        "mesh mode 'baseline' is now called 'castem' (the Cast3M workflow).",
    ),
}


def normalize_mesh_mode(value: str | None) -> tuple[str, str | None]:
    """Return the current name of a mesh mode and a note when an old name was used.

    Unknown names are returned unchanged (lower case) for the caller to reject.
    """

    mode = (value or DEFAULT_MESH_MODE).strip().lower() or DEFAULT_MESH_MODE
    if mode in _OLD_NAMES:
        return _OLD_NAMES[mode]
    return mode, None
