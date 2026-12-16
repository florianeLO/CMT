#!/usr/bin/env python3
"""
Tests of the C programs: comparison with exact solutions and checks of
internal consistency.

    python tests/test_tissues.py

Each test prints OK or fails with a message. The tests use the same constants
as the code, so they check the equations rather than numbers copied by hand.
"""
import math
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import runner                                                    # noqa: E402
from constants import (N_COMPARTMENTS, STEP_MIN,                 # noqa: E402
                       COEFFICIENTS, inspired_nitrogen)
from dive_profiles import q, write_profile                       # noqa: E402

HALF_TIMES = []
with open(COEFFICIENTS) as _f:
    next(_f)
    for _line in _f:
        HALF_TIMES.append(float(_line.split(",")[1]))


def simulate(points, initial_radius_um=None):
    """Run tissues then bubble on one profile; return (tissue rows, bubble rows)."""
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        write_profile(work / "profile.csv", points)
        tissues = runner.run_tissues(work / "profile.csv", work / "tissues.csv")
        bubble = runner.run_bubble(tissues, work / "bubble.csv", initial_radius_um)
        return runner.read_csv(tissues), runner.read_csv(bubble)


def test_surface_equilibrium():
    """At the surface the compartments stay at the equilibrium pressure."""
    expected = inspired_nitrogen(0.0)
    rows, _ = simulate([(0.0, 0.0), (60.0, 0.0)])
    for row in rows:
        for i in range(N_COMPARTMENTS):
            assert abs(row[f"p_t{i + 1}_bar"] - expected) < 1e-6, "drift at the surface"
    print(f"OK  equilibrium at the surface ({expected:.6f} bar)")


def test_profile_fully_covered():
    """The output covers the whole profile, down to its last instant."""
    total = 40.0
    rows, bubble = simulate([(0.0, 0.0), (2.0, 20.0), (total, 0.0)])
    assert abs(rows[-1]["time_min"] - total) < STEP_MIN, \
        f"the output stops at {rows[-1]['time_min']:.2f} min instead of {total}"
    assert len(bubble) == len(rows), "bubble and tissue files have different lengths"
    print(f"OK  profile covered up to {rows[-1]['time_min']:.2f} min")


def test_haldane_constant_depth():
    """At constant depth: p(t) = p_i + (p_0 - p_i) exp(-k t)."""
    depth, descent = 30.0, q(30.0 / 18.0)
    rows, _ = simulate([(0.0, 0.0), (descent, depth), (descent + 40.0, depth)])
    start = min(rows, key=lambda r: abs(r["time_min"] - descent))
    end = rows[-1]
    duration = end["time_min"] - start["time_min"]
    inspired = inspired_nitrogen(depth)

    worst = 0.0
    for i in range(N_COMPARTMENTS):
        k = math.log(2.0) / HALF_TIMES[i]
        exact = inspired + (start[f"p_t{i + 1}_bar"] - inspired) * math.exp(-k * duration)
        worst = max(worst, abs(exact - end[f"p_t{i + 1}_bar"]))
    assert worst < 2e-5, f"Haldane difference too large: {worst:.2e} bar"
    print(f"OK  Haldane at constant depth (largest difference {worst:.1e} bar)")


def test_schreiner_vs_numerical_integration():
    """During the descent: comparison with a fine numerical integration of
    dp/dt = k (p_i(t) - p), where p_i changes linearly."""
    depth = 40.0
    descent = q(depth / 18.0)
    rows, _ = simulate([(0.0, 0.0), (descent, depth), (descent + 10.0, depth)])
    row = min(rows, key=lambda r: abs(r["time_min"] - descent))

    steps = 200000
    h = descent / steps
    worst = 0.0
    for i in range(N_COMPARTMENTS):
        k = math.log(2.0) / HALF_TIMES[i]
        p = inspired_nitrogen(0.0)
        for j in range(steps):                        # second-order Runge-Kutta
            t = j * h
            f1 = k * (inspired_nitrogen(depth * t / descent) - p)
            f2 = k * (inspired_nitrogen(depth * (t + h / 2) / descent) - (p + h / 2 * f1))
            p += h * f2
        worst = max(worst, abs(p - row[f"p_t{i + 1}_bar"]))
    assert worst < 5e-4, f"Schreiner difference too large: {worst:.2e} bar"
    print(f"OK  Schreiner during the descent (largest difference {worst:.1e} bar)")


def test_long_dive_saturates():
    """After a very long time at constant depth every compartment saturates."""
    depth, descent = 20.0, q(20.0 / 18.0)
    rows, _ = simulate([(0.0, 0.0), (descent, depth), (10000.0, depth)])
    for i in range(N_COMPARTMENTS):
        assert abs(rows[-1][f"p_t{i + 1}_bar"] - inspired_nitrogen(depth)) < 1e-3
    print("OK  saturation after a very long dive")


def test_leading_compartment_is_the_worst():
    """The p_leading_bar column is the pressure of the compartment of highest gf."""
    descent = q(30.0 / 18.0)
    rows, _ = simulate([(0.0, 0.0), (descent, 30.0), (descent + 15.0, 30.0),
                        (descent + 18.0, 0.0), (descent + 28.0, 0.0)])
    seen = set()
    for row in rows:
        leading = int(row["leading_cpt"])
        seen.add(leading)
        assert abs(row["p_leading_bar"] - row[f"p_t{leading}_bar"]) < 1e-9, \
            "p_leading_bar does not match the leading compartment"
    print(f"OK  leading compartment consistent (compartments seen: {sorted(seen)})")


def test_gradient_factor_sign():
    """gf_max is negative at the bottom and positive after the ascent."""
    descent = q(30.0 / 18.0)
    rows, _ = simulate([(0.0, 0.0), (descent, 30.0), (descent + 15.0, 30.0),
                        (descent + 18.0, 0.0), (descent + 28.0, 0.0)])
    assert rows[len(rows) // 3]["gf_max"] < 0.0, "gf should be negative at the bottom"
    assert max(r["gf_max"] for r in rows) > 0.0, "gf should become positive"
    print("OK  sign of the gradient factor")


def test_bubble_stays_at_nucleus_when_undersaturated():
    """Without supersaturation the bubble stays at the radius of the nucleus."""
    radius = 5.0
    _, bubble = simulate([(0.0, 0.0), (2.0, 30.0), (32.0, 30.0)], initial_radius_um=radius)
    assert max(r["radius_um"] for r in bubble) <= radius + 1e-9, \
        "the bubble grows although the tissues are not supersaturated"
    print(f"OK  bubble stable at the nucleus ({radius:g} um) without supersaturation")


def test_bubble_grows_after_fast_ascent():
    """After a fast ascent from a loaded dive the bubble grows."""
    descent = q(40.0 / 18.0)
    points = [(0.0, 0.0), (descent, 40.0), (descent + 20.0, 40.0),
              (descent + 20.0 + q(40.0 / 18.0), 0.0),
              (descent + 20.0 + q(40.0 / 18.0) + 30.0, 0.0)]
    _, bubble = simulate(points, initial_radius_um=5.0)
    largest = max(r["radius_um"] for r in bubble)
    assert largest > 5.0, "the bubble does not grow"
    print(f"OK  growth after a fast ascent (largest radius {largest:.1f} um)")


if __name__ == "__main__":
    runner.build(verbose=False)
    failures = 0
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            try:
                function()
            except AssertionError as error:
                failures += 1
                print(f"FAILED  {name}: {error}")
    if failures:
        sys.exit(f"\n{failures} test(s) failed.")
    print("\nAll tests passed.")
