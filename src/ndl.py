#!/usr/bin/env python3
"""No-decompression limit of the model, depth by depth.

A very long square dive is simulated and we look for the first instant at which
the ceiling becomes positive: from then on, a direct ascent to the surface
would cross the M-value of at least one compartment.

The bottom time of the scenarios is then set to the same fraction of that limit
at every depth, which makes the depths comparable with each other instead of
comparing dives carrying very different nitrogen loads.
"""
import tempfile
from pathlib import Path

import runner
from dive_profiles import DESCENT_RATE, q, write_profile

BOTTOM_FRACTION = 0.8        # bottom time = 80 % of the no-decompression limit
MAX_BOTTOM_MIN = 300.0       # simulated duration used to search for the limit
_CACHE = {}


def bottom_time_limit(depth):
    """Longest time at the bottom [min] before the ceiling becomes positive."""
    if depth in _CACHE:
        return _CACHE[depth]

    descent_min = q(depth / DESCENT_RATE)
    points = [(0.0, 0.0), (descent_min, depth),
              (descent_min + q(MAX_BOTTOM_MIN), depth),
              (descent_min + q(MAX_BOTTOM_MIN) + q(depth / 10.0), 0.0)]

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        write_profile(work / "profile.csv", points)
        rows = runner.read_csv(runner.run_tissues(work / "profile.csv",
                                                  work / "tissues.csv"))

    saturated = next(r for r in rows if r["ceiling_m"] > 0.0)
    _CACHE[depth] = saturated["time_min"] - descent_min
    return _CACHE[depth]


def bottom_time(depth, fraction=BOTTOM_FRACTION):
    """Bottom time of a scenario [min], rounded down to the minute."""
    return max(int(bottom_time_limit(depth) * fraction), 1)


if __name__ == "__main__":
    from dive_profiles import DEPTHS
    runner.build()
    print(f"depth [m] | no-decompression limit [min] | bottom time used "
          f"at {100 * BOTTOM_FRACTION:.0f} % [min]")
    for d in DEPTHS:
        print(f"{d:9d} | {bottom_time_limit(d):28.1f} | {bottom_time(d):d}")
