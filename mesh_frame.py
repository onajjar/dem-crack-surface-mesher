"""Coordinate frame of the mesh outputs: fitted crack frame or original DEAP frame.

The DEAP surface fit (``deap_crack_surface.py`` and the MATLAB reference)
reorders the DEAP coordinate columns so that the crack plane becomes the
fitted x-y plane and the opening the fitted z axis::

    fitted = deap[:, columns]      columns = {"XY": (0, 1, 2),
                                              "YZ": (1, 2, 0),
                                              "ZX": (2, 0, 1)}[orientation]

The CSV matrices and every mesher work in that fitted frame.  The reordering
is a cyclic permutation (a proper rotation, determinant +1): no angle, no
translation, element orientation and volume signs are unchanged.  This module
applies its inverse to the delivered files so that the meshes sit in the
original DEAP orientation:

* BDF  - GRID/GRID* coordinate fields are swapped textually, so every value
  keeps its exact printed digits; a ``$`` frame comment is added on top, which
  the BDF readers of this repository use to return to the fitted frame;
* STL  - facet normals and vertices (ASCII or binary);
* MED  - the node coordinate datasets (needs h5py);
* OpenFOAM - ``openfoam_export`` writes its polyMesh points in the same frame.

``mesh_frame.json`` in the working directory records the frame and the files.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Callable, Iterable

import numpy as np

ORIENTATION_COLUMNS = {"XY": (0, 1, 2), "YZ": (1, 2, 0), "ZX": (2, 0, 1)}
SUPPORTED_OUTPUT_FRAMES = ("deap", "fitted")
FRAME_RECORD = "mesh_frame.json"
FRAME_TAG = "$ dem-crack-surface-mesher frame:"
_FRAME_PATTERN = re.compile(
    rb"^\$ dem-crack-surface-mesher frame:\s*(FITTED|DEAP\s+(XY|YZ|ZX))", re.IGNORECASE
)
OUTPUT_PATTERNS = {
    "bdf": ("castem_mesh*.bdf", "combined_*.bdf"),
    "stl": ("castem_mesh*.stl",),
    "med": ("castem_mesh*.med",),
}
LogFunction = Callable[[str], None]


# --------------------------------------------------------------------------- point maps
def orientation_columns(orientation: str) -> tuple[int, int, int]:
    key = str(orientation).strip().upper()
    if key not in ORIENTATION_COLUMNS:
        raise ValueError(f"DEAP orientation must be XY, YZ or ZX, not {orientation!r}.")
    return ORIENTATION_COLUMNS[key]


def _inverse(columns: tuple[int, int, int]) -> tuple[int, int, int]:
    inverse = [0, 0, 0]
    for fitted_axis, deap_axis in enumerate(columns):
        inverse[deap_axis] = fitted_axis
    return tuple(inverse)


def fitted_to_deap(points: np.ndarray, orientation: str) -> np.ndarray:
    """(n, 3) fitted coordinates -> DEAP coordinates (``deap[:, columns] = fitted``)."""

    points = np.asarray(points)
    return points[..., _inverse(orientation_columns(orientation))]


def deap_to_fitted(points: np.ndarray, orientation: str) -> np.ndarray:
    """(n, 3) DEAP coordinates -> fitted coordinates (``fitted = deap[:, columns]``)."""

    points = np.asarray(points)
    return points[..., orientation_columns(orientation)]


def axis_map(orientation: str) -> dict[str, str]:
    """Which DEAP axis each fitted axis becomes, e.g. ZX: {'x': 'Z', 'y': 'X', 'z': 'Y'}."""

    columns = orientation_columns(orientation)
    return {"xyz"[fitted]: "XYZ"[deap] for fitted, deap in enumerate(columns)}


def describe(orientation: str | None) -> dict[str, object]:
    if orientation is None:
        return {
            "frame": "fitted",
            "note": "crack plane = x-y, opening = z (frame of the fitted CSV matrices)",
        }
    key = str(orientation).strip().upper()
    return {
        "frame": "deap",
        "orientation": key,
        "fitted_axis_to_deap_axis": axis_map(key),
        "note": (
            "original DEAP orientation; the fit reordered the DEAP columns "
            f"{orientation_columns(key)} into the fitted x, y, z"
        ),
    }


def resolve_output_orientation(
    output_frame: str, orientation: str | None, surface_mode: str
) -> str | None:
    """DEAP orientation to write the meshes in, or None for the fitted frame.

    Only DEAP-fitted surfaces (``deap`` mode, or ``csv`` matrices produced by a
    DEAP fit) have a DEAP frame; generated surfaces stay in the fitted frame.
    """

    frame = str(output_frame).strip().lower()
    if frame not in SUPPORTED_OUTPUT_FRAMES:
        raise ValueError(f"output_frame must be one of {SUPPORTED_OUTPUT_FRAMES}, not {output_frame!r}.")
    if frame == "fitted" or surface_mode not in ("csv", "deap"):
        return None
    key = str(orientation or "ZX").strip().upper()
    orientation_columns(key)
    return key


# --------------------------------------------------------------------------- BDF
def bdf_frame(path: Path) -> str | None:
    """The DEAP orientation a BDF is written in, or None (fitted frame, no tag)."""

    with Path(path).open("rb") as stream:
        for _ in range(64):
            line = stream.readline()
            if not line:
                break
            match = _FRAME_PATTERN.match(line)
            if match:
                return match.group(2).decode().upper() if match.group(2) else None
            if line.strip() and not line.startswith(b"$"):
                break
    return None


def frame_from_comment(line: str) -> tuple[bool, str | None]:
    """(is a frame comment, orientation or None) for one BDF comment line."""

    match = _FRAME_PATTERN.match(line.encode("ascii", "ignore"))
    if not match:
        return False, None
    return True, match.group(2).decode().upper() if match.group(2) else None


def _frame_comment(orientation: str | None) -> bytes:
    if orientation is None:
        return f"{FRAME_TAG} FITTED (crack plane x-y, opening z)\n".encode()
    mapping = ", ".join(f"fitted {k} -> {v}" for k, v in axis_map(orientation).items())
    return f"{FRAME_TAG} DEAP {orientation} ({mapping})\n".encode()


def _field(line: bytes, start: int, width: int) -> bytes:
    return line[start:start + width].ljust(width)


def _permute(fields: list[bytes], order: tuple[int, int, int]) -> list[bytes]:
    return [fields[order[k]] for k in range(3)]


def _fit(rebuilt: bytes, original: bytes) -> bytes:
    # Trailing blanks only where the source line had them (e.g. the padded
    # continuation marker of a GRID* line); a short source line stays short.
    return rebuilt if original.endswith(b" ") else rebuilt.rstrip(b" ")


def rewrite_bdf(
    source: Path,
    orientation: str | None,
    *,
    target: Path | None = None,
) -> int:
    """Rewrite the GRID coordinates of ``source`` from its frame to ``orientation``.

    ``orientation`` None means the fitted frame.  Coordinate fields are moved
    as text (exact digits).  Returns the number of GRID cards rewritten; 0 when
    the file is already in the requested frame.
    """

    source = Path(source)
    target = Path(target) if target is not None else source
    if orientation is not None:
        orientation = str(orientation).strip().upper()
        orientation_columns(orientation)
    current = bdf_frame(source)
    if current == orientation:
        if target != source:
            target.write_bytes(source.read_bytes())
        return 0
    # Field order: first back to the fitted frame, then to the requested frame.
    order = (0, 1, 2)
    if current is not None:
        order = orientation_columns(current)  # fitted[k] = deap[columns[k]]
    if orientation is not None:
        inverse = _inverse(orientation_columns(orientation))  # out[k] = fitted[inverse[k]]
        order = tuple(order[inverse[k]] for k in range(3))
    temporary = target.with_name(target.name + ".frame.tmp")
    count = 0
    try:
        with source.open("rb") as reader, temporary.open("wb") as writer:
            writer.write(_frame_comment(orientation))
            lines = iter(reader)
            for line in lines:
                if line.startswith(b"$") and _FRAME_PATTERN.match(line):
                    continue
                if not line.startswith((b"GRID", b"grid")):
                    writer.write(line)
                    continue
                body = line.rstrip(b"\r\n")
                newline = line[len(body):]
                head = body[:8].split(b",")[0].strip().upper()
                if head not in (b"GRID", b"GRID*"):
                    writer.write(line)
                    continue
                if b"," in body:
                    parts = body.split(b",")
                    if head == b"GRID*":
                        continuation = next(lines)
                        cbody = continuation.rstrip(b"\r\n")
                        cparts = cbody.split(b",")
                        fields = _permute([parts[3], parts[4], cparts[1]], order)
                        parts[3], parts[4], cparts[1] = fields
                        writer.write(b",".join(parts) + newline)
                        writer.write(b",".join(cparts) + continuation[len(cbody):])
                    else:
                        parts[3:6] = _permute(parts[3:6], order)
                        writer.write(b",".join(parts) + newline)
                elif head == b"GRID*":
                    continuation = next(lines)
                    cbody = continuation.rstrip(b"\r\n")
                    fields = _permute(
                        [_field(body, 40, 16), _field(body, 56, 16), _field(cbody, 8, 16)], order
                    )
                    first = body[:40].ljust(40) + fields[0] + fields[1] + body[72:]
                    second = cbody[:8].ljust(8) + fields[2] + cbody[24:]
                    writer.write(_fit(first, body) + newline)
                    writer.write(_fit(second, cbody) + continuation[len(cbody):])
                else:
                    fields = _permute(
                        [_field(body, 24, 8), _field(body, 32, 8), _field(body, 40, 8)], order
                    )
                    rebuilt = body[:24].ljust(24) + b"".join(fields) + body[48:]
                    writer.write(_fit(rebuilt, body) + newline)
                count += 1
        os.replace(temporary, target)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    return count


# --------------------------------------------------------------------------- STL
_STL_RECORD = np.dtype([("normal", "<f4", 3), ("vertices", "<f4", (3, 3)), ("attr", "<u2")])


def _is_binary_stl(path: Path) -> bool:
    size = path.stat().st_size
    if size < 84:
        return False
    with path.open("rb") as stream:
        stream.seek(80)
        count = int(np.frombuffer(stream.read(4), "<u4")[0])
    return 84 + 50 * count == size


def rewrite_stl(path: Path, order: tuple[int, int, int]) -> int:
    """Permute STL coordinates in place: ``out[k] = in[order[k]]``. Returns facets."""

    path = Path(path)
    temporary = path.with_name(path.name + ".frame.tmp")
    try:
        if _is_binary_stl(path):
            data = path.read_bytes()
            records = np.frombuffer(data, _STL_RECORD, offset=84).copy()
            records["normal"] = records["normal"][:, order]
            records["vertices"] = records["vertices"][:, :, order]
            temporary.write_bytes(data[:84] + records.tobytes())
            os.replace(temporary, path)
            return int(records.size)
        facets = 0
        with path.open("rb") as reader, temporary.open("wb") as writer:
            for line in reader:
                stripped = line.lstrip()
                if stripped.startswith((b"vertex", b"facet normal")):
                    body = line.rstrip(b"\r\n")
                    indent = body[: len(body) - len(body.lstrip())]
                    tokens = body.split()
                    values = tokens[-3:]
                    rebuilt = indent + b" ".join(tokens[:-3] + [values[order[k]] for k in range(3)])
                    writer.write(rebuilt + line[len(body):])
                    facets += stripped.startswith(b"facet")
                else:
                    writer.write(line)
        os.replace(temporary, path)
        return facets
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise


# --------------------------------------------------------------------------- MED
def rewrite_med(path: Path, order: tuple[int, int, int]) -> int:
    """Permute the node coordinates of every mesh in a MED file in place."""

    try:
        import h5py
    except ImportError as exc:  # pragma: no cover - depends on the installation
        raise RuntimeError("Rewriting MED coordinates needs h5py.") from exc
    count = 0
    with h5py.File(path, "r+") as med:
        meshes = med.get("ENS_MAA")
        if meshes is None:
            return 0
        datasets = []
        meshes.visititems(
            lambda name, item: datasets.append(item)
            if isinstance(item, h5py.Dataset) and name.endswith("NOE/COO")
            else None
        )
        for dataset in datasets:
            values = dataset[...]
            nodes = values.size // 3
            # MED stores coordinates fully non-interlaced: all x, all y, all z.
            columns = values.reshape(3, nodes)
            dataset[...] = columns[list(order)].reshape(values.shape)
            count += nodes
    return count


# --------------------------------------------------------------------------- run outputs
def output_files(workdir: Path) -> dict[str, list[Path]]:
    workdir = Path(workdir)
    found: dict[str, list[Path]] = {}
    for kind, patterns in OUTPUT_PATTERNS.items():
        paths = sorted({p for pattern in patterns for p in workdir.glob(pattern) if p.is_file()})
        found[kind] = paths
    return found


def _record(workdir: Path) -> dict[str, object]:
    path = Path(workdir) / FRAME_RECORD
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _stamp(path: Path) -> list[int]:
    stat = path.stat()
    return [stat.st_size, stat.st_mtime_ns]


def apply_output_frame(
    workdir: Path,
    orientation: str | None,
    *,
    files: Iterable[Path] | None = None,
    log: LogFunction | None = None,
) -> dict[str, object]:
    """Write the mesh outputs of ``workdir`` in the DEAP frame of ``orientation``.

    Files are the BDF, STL and MED mesh outputs of a run (``castem_mesh*`` and
    ``combined_*``) unless ``files`` is given.  None keeps the fitted frame and
    only records it.  Files already converted (BDF frame tag, or an unchanged
    entry of ``mesh_frame.json``) are skipped, so a second call is harmless.
    """

    log = log or (lambda _message: None)
    workdir = Path(workdir)
    record = _record(workdir)
    done = record.get("files", {}) if record.get("orientation") == orientation else {}
    if files is None:
        grouped = output_files(workdir)
    else:
        grouped = {"bdf": [], "stl": [], "med": []}
        for path in files:
            kind = Path(path).suffix.lower().lstrip(".")
            if kind in grouped:
                grouped[kind].append(Path(path))
    summary = describe(orientation)
    converted: dict[str, list[int]] = dict(done) if isinstance(done, dict) else {}
    counts = {"bdf_grids": 0, "stl_facets": 0, "med_nodes": 0}
    if orientation is not None:
        order = _inverse(orientation_columns(orientation))
        for path in grouped["bdf"]:
            counts["bdf_grids"] += rewrite_bdf(path, orientation)
            converted[path.name] = _stamp(path)
        for kind, rewrite, key in (
            ("stl", rewrite_stl, "stl_facets"),
            ("med", rewrite_med, "med_nodes"),
        ):
            for path in grouped[kind]:
                if converted.get(path.name) == _stamp(path):
                    continue
                counts[key] += rewrite(path, order)
                converted[path.name] = _stamp(path)
        log(
            f"Output frame: DEAP {orientation} (fitted x,y,z -> "
            + ",".join(axis_map(orientation)[a] for a in "xyz")
            + f"); {len(grouped['bdf'])} BDF, {len(grouped['stl'])} STL, "
            f"{len(grouped['med'])} MED file(s) written in the DEAP frame.\n"
        )
    else:
        log("Output frame: fitted (crack plane x-y, opening z).\n")
    summary.update(
        files=sorted(converted) if orientation is not None else [],
        counts=counts,
    )
    payload = {"orientation": orientation, **summary, "files": converted}
    (workdir / FRAME_RECORD).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return summary
