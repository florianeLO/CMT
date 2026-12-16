#!/usr/bin/env python3
"""
compare_decotengu.py - Validation of the 16 compartments against DecoTengu.

DecoTengu (https://wrobell.dcmod.org/decotengu/) is an independent, published
implementation of the ZH-L16C model. It is asked to compute the same profile,
segment by segment, and its tissue pressures are compared with ours at the
waypoints of the profile.

Two comparisons:
  A. DecoTengu as it comes (its own coefficients, 79 % nitrogen in air).
  B. DecoTengu forced onto OUR coefficients (data/zhl16c_n2.csv) and OUR
     nitrogen fraction (79.02 %). If the equations are the same, the difference
     should be zero up to rounding.

Extra dependency: python -m pip install decotengu

    python src/compare_decotengu.py [profile.csv]
    (default: data/profile_example.csv)
"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import runner                                                              # noqa: E402
from constants import (BAR_PER_M, COEFFICIENTS, EXAMPLE_PROFILE,           # noqa: E402
                       N_COMPARTMENTS, P_SURFACE_BAR)

try:
    from decotengu.engine import GasMix
    from decotengu.model import ZH_L16C_GF
except ImportError:
    sys.exit("DecoTengu is not installed: python -m pip install decotengu")


def read_coefficients():
    """Return (half-times, a, b) from the coefficient file of the project."""
    half_life, a, b = [], [], []
    with open(COEFFICIENTS) as f:
        next(f)
        for line in f:
            parts = line.strip().split(",")
            if len(parts) >= 4:
                half_life.append(float(parts[1]))
                a.append(float(parts[2]))
                b.append(float(parts[3]))
    return half_life, a, b


def read_profile(path):
    with open(path) as f:
        next(f)
        return [tuple(map(float, line.split(",")[:2])) for line in f if line.strip()]


def our_tissue_pressures(profile_path):
    """Output of our C model on one profile."""
    with tempfile.TemporaryDirectory() as tmp:
        output = runner.run_tissues(profile_path, Path(tmp) / "tissues.csv")
        return runner.read_csv(output)


def decotengu_at_waypoints(model, gas, points):
    """Tissue pressures computed by DecoTengu at each waypoint of the profile."""
    data = model.init(P_SURFACE_BAR)
    pressures = [[p_n2 for p_n2, _ in data.tissues]]
    for (t0, d0), (t1, d1) in zip(points[:-1], points[1:]):
        duration = t1 - t0
        rate = BAR_PER_M * (d1 - d0) / duration            # bar/min
        data = model.load(P_SURFACE_BAR + BAR_PER_M * d0, duration, gas, rate, data)
        pressures.append([p_n2 for p_n2, _ in data.tissues])
    return pressures


def model_with_our_coefficients():
    """DecoTengu forced onto the coefficients of the project."""
    half_life, a, b = read_coefficients()

    class OurCoefficients(ZH_L16C_GF):
        N2_HALF_LIFE = tuple(half_life)
        N2_A = tuple(a)
        N2_B = tuple(b)

    return OurCoefficients()


def compare(label, model, gas, points, rows):
    """Largest difference per compartment, at the waypoints of the profile."""
    reference = decotengu_at_waypoints(model, gas, points)
    by_time = {round(r["time_min"], 3): r for r in rows}
    worst = [0.0] * N_COMPARTMENTS

    for (time_min, _), tissues in zip(points, reference):
        row = by_time.get(round(time_min, 3))
        if row is None:
            continue
        for i in range(N_COMPARTMENTS):
            worst[i] = max(worst[i], abs(tissues[i] - row[f"p_t{i + 1}_bar"]))

    print(f"\n{label}\n  largest difference per compartment [bar]:")
    print("  " + "  ".join(f"{i + 1}:{w:.5f}" for i, w in enumerate(worst)))
    print(f"  largest difference over all compartments: {max(worst):.5f} bar "
          f"(compartment {worst.index(max(worst)) + 1})")
    return worst


def main():
    profile = Path(sys.argv[1]) if len(sys.argv) > 1 else EXAMPLE_PROFILE
    runner.build(verbose=False)
    points = read_profile(profile)
    rows = our_tissue_pressures(profile)

    reference_model = ZH_L16C_GF()
    half_life, a, b = read_coefficients()
    print("Coefficients of compartment 1 (half-time, a, b):")
    print(f"  DecoTengu : {reference_model.N2_HALF_LIFE[0]}, "
          f"{reference_model.N2_A[0]}, {reference_model.N2_B[0]}")
    print(f"  ours      : {half_life[0]}, {a[0]}, {b[0]}")
    print("  (the other 15 compartments are identical)")

    compare("A. DecoTengu as it comes (79 % nitrogen in air)",
            reference_model, GasMix(0, 21, 79, 0), points, rows)
    worst = compare("B. DecoTengu with our coefficients and our nitrogen (79.02 %)",
                    model_with_our_coefficients(), GasMix(0, 20.98, 79.02, 0),
                    points, rows)

    if max(worst) > 1e-3:
        sys.exit(f"Validation failed: difference of {max(worst):.5f} bar")
    print("\nValidation passed: the two implementations agree.")


if __name__ == "__main__":
    main()
