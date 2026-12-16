#!/usr/bin/env python3
"""Computation of the project indicators from the output of the C programs.

Three analyses:
  1. the 32 reference scenarios (depth x ascent rate x safety stop)
  2. a fine sweep of the ascent rate
  3. the sensitivity of the bubble model to the initial nucleus radius

The indicators themselves (gradient factor, leading compartment, ceiling,
bubble radius) are computed in C; this module only collects and summarises
them.
"""
import tempfile
from pathlib import Path

import ndl
import runner
from constants import PROFILES, RESULTS, SCENARIOS
from dive_profiles import (ASCENT_RATES, DEPTHS, STOPS, build_profile,
                           effective_rate, scenario_name, write_profile)

SWEEP_RATES = [3, 5, 7, 9, 10, 12, 15, 18, 24, 30, 45, 60]   # m/min
SWEEP_CRITERIA = [0.80, 0.85]        # values of gf_max defining a threshold rate

# Initial radii swept. The closely spaced values between 0.5 and 2 um bracket
# the critical radius: below it the Laplace pressure 2*sigma/R is so strong
# that the bubble cannot grow and stays at the radius of the nucleus.
SENSITIVITY_RADII_UM = [0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0]


def indicators(tissues_path, bubble_path):
    """Collect the indicators written by the two C programs.

    Nothing is recomputed here: tissues.c and bubble.c each write a one-line
    file next to their output.
    """
    tissues = runner.read_summary(tissues_path)
    bubble = runner.read_summary(bubble_path)
    return {
        "gf_max": tissues["gf_max"],
        "t_gf_max_min": tissues["t_gf_max_min"],
        "depth_at_gf_max_m": tissues["depth_at_gf_max_m"],
        "leading_cpt": int(tissues["leading_cpt"]),
        "ceiling_max_m": tissues["ceiling_max_m"],
        "time_supersat_min": tissues["time_supersat_min"],
        "radius_max_um": bubble["radius_max_um"],
        "t_radius_max_min": bubble["t_radius_max_min"],
        "radius_at_surface_um": bubble["radius_at_surface_um"],
    }


def simulate(name, depth, bottom_time, rate, stop, workdir,
             profile_dir=None, radius_um=None, keep_series=False):
    """Simulate one complete scenario.

    keep_series : also read the full time series, needed for the figures but
    not for the sweeps.
    """
    points = build_profile(depth, bottom_time, rate, stop)
    profile_path = (profile_dir or workdir) / f"{name}.csv"
    write_profile(profile_path, points)

    tissues_path = runner.run_tissues(profile_path, workdir / f"{name}_tissues.csv")
    bubble_path = runner.run_bubble(tissues_path, workdir / f"{name}_bubble.csv",
                                    radius_um)

    values = indicators(tissues_path, bubble_path)
    if not keep_series:
        return values, points, None, None
    return values, points, runner.read_csv(tissues_path), runner.read_csv(bubble_path)


# ---------------------------------------------------------------------------
# 1. The 32 reference scenarios
# ---------------------------------------------------------------------------
def run_scenarios(verbose=True):
    """Simulate the reference scenarios and write results/summary.csv."""
    SCENARIOS.mkdir(parents=True, exist_ok=True)
    scenarios, summary = {}, []

    for depth in DEPTHS:
        bottom = ndl.bottom_time(depth)
        for stop in STOPS:
            for rate in ASCENT_RATES:
                name = scenario_name(depth, rate, stop)
                values, points, tissues_rows, bubble_rows = simulate(
                    name, depth, bottom, rate, stop, SCENARIOS,
                    profile_dir=PROFILES, keep_series=True)

                parameters = {
                    "name": name,
                    "depth_m": depth,
                    "bottom_time_min": bottom,
                    "ascent_rate_m_min": rate,
                    "effective_rate_m_min": round(effective_rate(depth, stop, points), 2),
                    "stop_depth_m": "" if stop is None else stop[0],
                    "stop_duration_min": "" if stop is None else stop[1],
                    "total_time_min": round(points[-1][0], 2),
                }
                scenarios[name] = {"params": parameters, "indicators": values,
                                   "tissues": tissues_rows, "bubble": bubble_rows,
                                   "points": points}
                summary.append({**parameters, **values})
                if verbose:
                    print(f"  {name:28s} gf_max {values['gf_max']:.3f}"
                          f"   R_max {values['radius_max_um']:8.2f} um")

    runner.write_csv(RESULTS / "summary.csv", summary)
    return scenarios


# ---------------------------------------------------------------------------
# 2. Sweep of the ascent rate
# ---------------------------------------------------------------------------
def threshold_rate(rates, values, criterion):
    """First rate (interpolated) at which values reaches criterion, else None."""
    if values[0] >= criterion:
        return rates[0]
    for i in range(1, len(rates)):
        if values[i] >= criterion:
            fraction = (criterion - values[i - 1]) / (values[i] - values[i - 1])
            return rates[i - 1] + fraction * (rates[i] - rates[i - 1])
    return None


def run_speed_sweep(verbose=True):
    """Sweep the ascent rate; write speed_sweep.csv and threshold_speeds.csv."""
    table, thresholds = [], []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for depth in DEPTHS:
            bottom = ndl.bottom_time(depth)
            for stop in STOPS:
                curve = []
                for rate in SWEEP_RATES:
                    name = scenario_name(depth, rate, stop)
                    values, _, _, _ = simulate(name, depth, bottom, rate, stop, work)
                    row = {"depth_m": depth,
                           "stop": "none" if stop is None else f"{stop[0]:g}m/{stop[1]:g}min",
                           "ascent_rate_m_min": rate, **values}
                    table.append(row)
                    curve.append(values["gf_max"])

                for criterion in SWEEP_CRITERIA:
                    rate = threshold_rate(SWEEP_RATES, curve, criterion)
                    thresholds.append({
                        "depth_m": depth,
                        "stop": "none" if stop is None else f"{stop[0]:g}m/{stop[1]:g}min",
                        "criterion_gf_max": criterion,
                        "threshold_rate_m_min": "" if rate is None else round(rate, 2),
                    })
                if verbose:
                    print(f"  {depth} m, stop {'no ' if stop is None else 'yes'} :"
                          f" gf_max from {min(curve):.3f} to {max(curve):.3f}")

    runner.write_csv(RESULTS / "speed_sweep.csv", table)
    runner.write_csv(RESULTS / "threshold_speeds.csv", thresholds)
    return table, thresholds


# ---------------------------------------------------------------------------
# 3. Sensitivity to the initial nucleus radius
# ---------------------------------------------------------------------------
def run_sensitivity(verbose=True):
    """Vary the initial radius and write results/sensitivity_r0.csv.

    The initial radius is the most uncertain parameter of the bubble model. We
    check here that it changes the magnitude of the final radius but not the
    ranking of the profiles.
    """
    table = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for depth in DEPTHS:
            bottom = ndl.bottom_time(depth)
            for stop in STOPS:
                for rate in (ASCENT_RATES[0], ASCENT_RATES[-1]):
                    for radius in SENSITIVITY_RADII_UM:
                        name = f"{scenario_name(depth, rate, stop)}_r{radius:g}"
                        values, _, _, _ = simulate(name, depth, bottom, rate, stop,
                                                   work, radius_um=radius)
                        table.append({
                            "depth_m": depth,
                            "stop": "none" if stop is None else f"{stop[0]:g}m/{stop[1]:g}min",
                            "ascent_rate_m_min": rate,
                            "initial_radius_um": radius,
                            "radius_max_um": values["radius_max_um"],
                            "radius_at_surface_um": values["radius_at_surface_um"],
                            "growth_factor": round(values["radius_max_um"] / radius, 2),
                            "gf_max": values["gf_max"],
                        })
    if verbose:
        print(f"  {len(table)} sensitivity runs")
    runner.write_csv(RESULTS / "sensitivity_r0.csv", table)
    return table
