"""Crack surfaces: DEAP fitting, MATLAB-compatible arithmetic, sources and dataset names.

``deap_crack_surface.py``, ``matlab_floating_point.py`` and ``matlab_lapack.py``
are kept byte-for-byte as recorded in ``docs/validation``; the first imports the
other two by their bare names, which are registered here.
"""

import sys

from . import matlab_floating_point, matlab_lapack

sys.modules["matlab_floating_point"] = matlab_floating_point
sys.modules["matlab_lapack"] = matlab_lapack
