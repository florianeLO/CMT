#!/usr/bin/env python3
"""Construction of the square dive profiles studied in the project.

A profile is a list of waypoints (time, depth) joined by straight lines, which
is what src/tissues.c expects. The scenarios sweep the depth, the ascent rate
and the presence of a safety stop.
"""
import csv

from constants import STEP_MIN

# Parameters of the scenario sweep
DESCENT_RATE = 18.0                  # m/min, descent rate (fixed)
SURFACE_TIME = 30.0                  # min spent at the surface after the dive
DEPTHS = [18, 25, 30, 40]            # m
ASCENT_RATES = [5, 9, 10, 18]        # m/min (10 = recommended, 18 = fast)
STOPS = [None, (5.0, 3.0)]           # None = no stop; (depth m, duration min)


def q(duration_min):
    """Round a duration to the 10 s time step of tissues.c (at least one step).

    tissues.c advances by fixed steps and uses the slope of the segment the
    step starts in: if a change of slope falls between two steps, the result is
    slightly wrong. Snapping every duration to a multiple of the time step puts
    all waypoints on the computation grid. The simulated ascent rate therefore
    differs a little from the requested one (see effective_rate).
    """
    return max(round(duration_min / STEP_MIN), 1) * STEP_MIN


def build_profile(depth, bottom_time, ascent_rate, stop=None,
                  descent_rate=DESCENT_RATE, surface_time=SURFACE_TIME):
    """Waypoints [(t_min, depth_m), ...] of one square dive.

    bottom_time : time at the bottom, counted from the end of the descent.
    stop        : None, or (depth_m, duration_min) of the safety stop.
    """
    t = 0.0
    points = [(t, 0.0)]

    t += q(depth / descent_rate)                    # descent
    points.append((t, depth))

    t += q(bottom_time)                             # time at the bottom
    points.append((t, depth))

    if stop is None:
        t += q(depth / ascent_rate)                 # direct ascent
    else:
        stop_depth, stop_duration = stop
        t += q((depth - stop_depth) / ascent_rate)  # ascent to the stop
        points.append((t, stop_depth))
        t += q(stop_duration)                       # safety stop
        points.append((t, stop_depth))
        t += q(stop_depth / ascent_rate)            # final ascent
    points.append((t, 0.0))

    t += q(surface_time)                            # observation at the surface
    points.append((t, 0.0))
    return points


def effective_rate(depth, stop, points):
    """Ascent rate actually simulated [m/min], after the rounding done by q()."""
    first_ascent_m = depth if stop is None else depth - stop[0]
    return first_ascent_m / (points[3][0] - points[2][0])


def scenario_name(depth, rate, stop):
    tag = "nostop" if stop is None else f"stop{stop[0]:g}m{stop[1]:g}min"
    return f"d{depth}_v{rate}_{tag}"


def write_profile(path, points):
    """Write a profile in the format expected by tissues.c.

    Times are written with 12 decimals: rounding them earlier (1.6667 instead
    of 1.666666...) would shift a change of slope by one computation step.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["time_min", "depth_m"])
        for t, depth in points:
            writer.writerow([f"{t:.12f}", f"{depth:.6f}"])
