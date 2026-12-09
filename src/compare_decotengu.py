#!/usr/bin/env python3
"""
compare_decotengu.py - Vérification des 16 compartiments contre DecoTengu (issue #12).

DecoTengu (https://wrobell.dcmod.org/decotengu/) est une implémentation indépendante du
modèle ZH-L16C. On lui fait calculer le même profil, segment par segment (l'équation de
Schreiner est exacte sur un segment linéaire), et on compare ses pressions de tissus
aux nôtres aux points du profil.

Deux comparaisons :
  A. DecoTengu tel quel (ses coefficients, azote de l'air = 79 %).
  B. DecoTengu avec NOS coefficients (fichier data/zhl16c_n2.csv) et NOTRE fraction
     d'azote (79,02 %). Si les équations sont les mêmes, l'écart doit être ~0.

Installation : python3 -m pip install decotengu
Usage        : python3 src/compare_decotengu.py [profil.csv]   (défaut : data/profile_example.csv)
"""
import csv
import shutil
import sys
import tempfile
from pathlib import Path

import main as M

try:
    from decotengu.engine import GasMix
    from decotengu.model import ZH_L16C_GF
except ImportError:
    sys.exit("DecoTengu n'est pas installé : python3 -m pip install decotengu")

P_SURF, BAR_PER_M = 1.01325, 0.1


def read_profile(path):
    with open(path) as f:
        next(f)
        pts = [tuple(map(float, line.strip().split(",")[:2])) for line in f if line.strip()]
    return pts


def our_rows(profile_path):
    a, b = M.load_coefficients()
    with tempfile.TemporaryDirectory() as tmp:
        w = Path(tmp)
        (w / "data").mkdir()
        (w / "results").mkdir()
        shutil.copy(M.COEF, w / "data" / "zhl16c_n2.csv")
        return M.post_process(M.run_model(profile_path, w), a, b)


def decotengu_at_waypoints(model, gas, pts):
    """Pressions de tissus de DecoTengu à chaque point du profil (liste de 16 valeurs)."""
    data = model.init(P_SURF)
    out = [[p_n2 for p_n2, _ in data.tissues]]
    for (t0, d0), (t1, d1) in zip(pts[:-1], pts[1:]):
        dt = t1 - t0
        rate = BAR_PER_M * (d1 - d0) / dt                       # bar/min
        data = model.load(P_SURF + BAR_PER_M * d0, dt, gas, rate, data)
        out.append([p_n2 for p_n2, _ in data.tissues])
    return out


def our_model_with_our_coefficients():
    half, a, b = [], [], []
    with open(M.COEF) as f:
        next(f)
        for line in f:
            p = line.strip().split(",")
            half.append(float(p[1])); a.append(float(p[2])); b.append(float(p[3]))

    class Ours(ZH_L16C_GF):
        N2_HALF_LIFE = tuple(half)
        N2_A = tuple(a)
        N2_B = tuple(b)
    return Ours()


def compare(label, model, gas, pts, rows):
    ref = decotengu_at_waypoints(model, gas, pts)
    by_time = {round(float(r["time_min"]), 3): r for r in rows}
    worst = [0.0] * 16
    for (t, _), tissues in zip(pts, ref):
        if t > float(rows[-1]["time_min"]) + 1e-9:
            continue            # la sortie de tissues.c s'arrête un pas (10 s) avant la fin du profil
        row = by_time.get(round(t, 3))
        if row is None:
            continue
        for i in range(16):
            worst[i] = max(worst[i], abs(tissues[i] - float(row[f"p_t{i + 1}_bar"])))
    print(f"\n{label}\n  écart maximal par compartiment [bar] :")
    print("  " + "  ".join(f"{i + 1}:{w:.5f}" for i, w in enumerate(worst)))
    print(f"  écart maximal tous compartiments : {max(worst):.5f} bar "
          f"(compartiment {worst.index(max(worst)) + 1})")
    return worst


def main():
    profile = Path(sys.argv[1]) if len(sys.argv) > 1 else M.ROOT / "data" / "profile_example.csv"
    M.compile_c()
    pts = read_profile(profile)
    rows = our_rows(profile)

    dt_model = ZH_L16C_GF()
    print("Coefficients du compartiment 1 (demi-temps, a, b) :")
    print(f"  DecoTengu : {dt_model.N2_HALF_LIFE[0]}, {dt_model.N2_A[0]}, {dt_model.N2_B[0]}")
    with open(M.COEF) as f:
        next(f)
        print("  nous      : " + ",".join(next(f).strip().split(",")[1:]))
    print("  (les 15 autres compartiments sont identiques)")

    compare("A. DecoTengu tel quel (azote de l'air = 79 %)",
            dt_model, GasMix(0, 21, 79, 0), pts, rows)
    compare("B. DecoTengu avec nos coefficients et notre azote (79,02 %)",
            our_model_with_our_coefficients(), GasMix(0, 20.98, 79.02, 0), pts, rows)


if __name__ == "__main__":
    main()
