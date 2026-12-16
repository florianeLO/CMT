#!/usr/bin/env python3
"""
main.py - Produces every result of the project with a single command.

    python src/main.py

Steps:
  1. build src/tissues.c and src/bubble.c into bin/
  2. compute the no-decompression limit of the model at each depth (ndl.py)
  3. simulate the 32 reference scenarios (depth x ascent rate x safety stop)
  4. sweep the ascent rate
  5. test the sensitivity of the bubble model to the initial nucleus radius
  6. write the tables to results/ and the figures to results/figures/

Options:
  --no-build   do not rebuild (the executables must already be in bin/)
  --no-plots   do not draw the figures (the tables are produced anyway)
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import analysis                      # noqa: E402
import figures                       # noqa: E402
import ndl                           # noqa: E402
import runner                        # noqa: E402
from constants import PROFILES, RESULTS   # noqa: E402
from dive_profiles import DEPTHS     # noqa: E402


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--no-build", action="store_true",
                        help="do not rebuild the C programs")
    parser.add_argument("--no-plots", action="store_true",
                        help="do not draw the figures")
    args = parser.parse_args()

    PROFILES.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)

    if not args.no_build:
        print("1. Building the C programs")
        runner.build()

    print("\n2. No-decompression limit of the model")
    for depth in DEPTHS:
        print(f"   {depth:2d} m : {ndl.bottom_time_limit(depth):5.1f} min"
              f"  ->  bottom time used {ndl.bottom_time(depth):3d} min")

    print("\n3. Reference scenarios")
    scenarios = analysis.run_scenarios()

    print("\n4. Ascent rate sweep")
    sweep, thresholds = analysis.run_speed_sweep()

    print("\n5. Sensitivity to the initial nucleus radius")
    sensitivity = analysis.run_sensitivity()

    if not args.no_plots:
        print("\n6. Figures")
        rho = figures.plot_synthesis(scenarios, sweep, sensitivity)
        figures.plot_per_depth(scenarios)
        figures.plot_speed_sweep(sweep)
    else:
        rho = None

    # Numerical answer to the two questions of the project
    print("\n--- Main results ---")
    worst = max(scenarios.values(), key=lambda s: s["indicators"]["gf_max"])
    best = min(scenarios.values(), key=lambda s: s["indicators"]["gf_max"])
    print(f"highest gf_max : {worst['indicators']['gf_max']:.3f} "
          f"({worst['params']['name']})")
    print(f"lowest  gf_max : {best['indicators']['gf_max']:.3f} "
          f"({best['params']['name']})")
    for criterion in analysis.SWEEP_CRITERIA:
        reached = [t for t in thresholds if t["criterion_gf_max"] == criterion
                   and t["threshold_rate_m_min"] != ""]
        if reached:
            print(f"gf_max = {criterion:.2f} reached from "
                  f"{min(t['threshold_rate_m_min'] for t in reached):.1f} m/min "
                  f"in the worst case")
    if rho is not None:
        print(f"rank correlation gf_max / largest radius : {rho:.3f}")

    print(f"\nTables in {RESULTS}/ , figures in {RESULTS / 'figures'}/")


if __name__ == "__main__":
    main()
