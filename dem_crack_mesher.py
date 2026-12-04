"""Start here: the one entry point of DEM Crack Surface Mesher.

    python dem_crack_mesher.py              open the Scientific Workbench
    python dem_crack_mesher.py --help       list every command

The code lives in the dem_crack_mesher/ folder; README.md ("Where things are")
says what is where.
"""

from dem_crack_mesher.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
