#!/usr/bin/env python3
"""Project paths and the physical constants shared with the C programs.

The physical values are defined once here for the Python layer and once in
src/tissues.c; any change has to be made in both places.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
BIN = ROOT / "bin"
DATA = ROOT / "data"
PROFILES = ROOT / "profiles"
RESULTS = ROOT / "results"
SCENARIOS = RESULTS / "scenarios"
FIGURES = RESULTS / "figures"

COEFFICIENTS = DATA / "zhl16c_n2.csv"
EXAMPLE_PROFILE = DATA / "profile_example.csv"

# Executables carry the .exe suffix on Windows
EXE_SUFFIX = ".exe" if sys.platform == "win32" else ""
TISSUES_EXE = BIN / f"tissues{EXE_SUFFIX}"
BUBBLE_EXE = BIN / f"bubble{EXE_SUFFIX}"

# Physical constants, identical to those in src/tissues.c
P_SURFACE_BAR = 1.01325        # atmospheric pressure at sea level
BAR_PER_M = 0.1                # pressure added by 1 m of sea water
WATER_VAPOUR_BAR = 0.0627      # water vapour pressure in the lungs
N2_FRACTION = 0.7902           # nitrogen fraction of dry air
N_COMPARTMENTS = 16
STEP_MIN = 10.0 / 60.0         # time step of the model (10 s)


def inspired_nitrogen(depth_m):
    """Nitrogen pressure in the breathed air at a given depth [bar]."""
    return N2_FRACTION * (P_SURFACE_BAR + BAR_PER_M * depth_m - WATER_VAPOUR_BAR)
