# Contributing

Thank you for helping make this scientific workflow more reliable and reproducible.

## Baseline policy

The `v0.1.0-baseline` release is a preservation point. Changes targeting that baseline must not alter the computational behavior or bytes of:

- `dem_crack_mesher/castem/castem_workflow.py` (the Cast3M workflow, formerly T13)
- `dem_crack_mesher/castem/bpm_cfx.ico`
- any file in `source_codes/`

Run `python scripts/verify_baseline.py` before submitting a change. Behavioral refactors, numerical changes, bug fixes, or file renames should be proposed separately and must include an explanation of the scientific impact and validation evidence.

## Before opening a pull request

1. Open or reference an issue that defines the intended change and its scope.
2. Create a focused branch from the current default branch.
3. Keep generated Cast3M/Gmsh outputs, virtual environments, caches, credentials, and machine-specific paths out of the commit. Reviewed DEAP validation inputs are the narrow exception and must follow the existing Git LFS rules.
4. Add or update documentation and non-invasive tests where appropriate.
5. Run:

   ```powershell
   python scripts\verify_baseline.py
   python -m ruff check .
   python -m compileall -q .
   python -m pytest -q
   python scripts\validate_deap_examples.py
   ```

6. Inspect the complete diff and explicitly identify any checks that could not be executed.

## Scientific and test evidence

Do not invent numerical results, meshes, screenshots, or performance claims. When a change affects calculations, include enough information to reproduce the comparison: software versions, input data, parameters, commands, checksums, and acceptance criteria. Keep large artifacts outside Git and link to an approved archive if one exists.

## Code and documentation

- Support Python 3.10 to 3.13 (the range CI tests and the setup scripts accept) unless a compatibility change is discussed first.
- Prefer small, reviewable changes and preserve the current Cast3M behavior until a replacement is independently validated.
- Keep Windows and Linux equivalent: one code line serves both, and platform-specific launch code needs tests on both.
- Keep user-facing instructions free of credentials and machine-specific absolute paths.
- Document external requirements such as Cast3M and Gmsh; do not silently download them from application code.
- Use clear English for new public documentation. Existing baseline comments and identifiers are preserved as-is.

Participation in this project is governed by the [Code of Conduct](CODE_OF_CONDUCT.md).

## Licensing note

Contributions are accepted under the [MIT License](LICENSE). Do not submit third-party code unless its licence allows redistribution under compatible terms; changes to `source_codes/fiss.eso` stay under the original Cast3M terms of that file.
