#!/usr/bin/env python3
"""
Tests de tissues.c (issue #35) : le code C est comparé à des solutions exactes.

Lancer depuis la racine du projet :
    python3 tests/test_tissues.py
Chaque test affiche OK ou échoue avec un message.
"""
import math
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import main as M                                  # noqa: E402
from generate_profiles import write_profile       # noqa: E402

P_SURF, BAR_PER_M, P_H2O, F_N2 = 1.01325, 0.1, 0.0627, 0.7902
HALF_TIMES = []
with open(M.COEF) as f:
    next(f)
    for line in f:
        HALF_TIMES.append(float(line.split(",")[1]))


def run(pts):
    """Exécute tissues.c sur un profil, retourne les lignes de sortie (floats)."""
    a, b = M.load_coefficients()
    with tempfile.TemporaryDirectory() as tmp:
        w = Path(tmp)
        (w / "data").mkdir()
        (w / "results").mkdir()
        shutil.copy(M.COEF, w / "data" / "zhl16c_n2.csv")
        write_profile(w / "p.csv", pts)
        return M.post_process(M.run_model(w / "p.csv", w), a, b)


def p_inspired(depth):
    return F_N2 * (P_SURF + BAR_PER_M * depth - P_H2O)


def test_surface_equilibrium():
    """Au surface, les tissus restent à la pression d'équilibre 0.75112 bar."""
    rows = run([(0.0, 0.0), (60.0, 0.0)])
    for r in rows:
        for i in range(16):
            assert abs(float(r[f"p_t{i + 1}_bar"]) - 0.75112) < 1e-4, "dérive au surface"
    print("OK  équilibre en surface")


def test_haldane_constant_depth():
    """À profondeur constante : p(t) = p_i + (p_0 - p_i) exp(-k t) (équation de Haldane)."""
    depth = 30.0
    t_desc = 100.0 / 60.0                      # descente à 18 m/min, sur la grille de 10 s
    rows = run([(0.0, 0.0), (t_desc, depth), (t_desc + 40.0, depth)])
    # état au début du palier de fond = ligne à t_desc
    start = min(rows, key=lambda r: abs(float(r["time_min"]) - t_desc))
    end = rows[-1]
    dt = float(end["time_min"]) - float(start["time_min"])
    worst = 0.0
    for i in range(16):
        k = math.log(2.0) / HALF_TIMES[i]
        p0 = float(start[f"p_t{i + 1}_bar"])
        exact = p_inspired(depth) + (p0 - p_inspired(depth)) * math.exp(-k * dt)
        worst = max(worst, abs(exact - float(end[f"p_t{i + 1}_bar"])))
    assert worst < 2e-5, f"écart Haldane trop grand : {worst:.2e} bar"
    print(f"OK  Haldane à profondeur constante (écart max {worst:.1e} bar)")


def test_schreiner_vs_numerical_integration():
    """Pendant une descente : comparaison avec une intégration numérique fine de
    dp/dt = k (p_i(t) - p), où p_i varie linéairement (équation de Schreiner)."""
    depth = 40.0
    t_end = round(depth / 18.0 * 6) / 6          # durée de descente calée sur la grille de 10 s
    rows = run([(0.0, 0.0), (t_end, depth), (t_end + 10.0, depth)])
    row = min(rows, key=lambda r: abs(float(r["time_min"]) - t_end))
    n = 200000
    h = t_end / n
    worst = 0.0
    for i in range(16):
        k = math.log(2.0) / HALF_TIMES[i]
        p = F_N2 * (P_SURF - P_H2O)
        for j in range(n):                                   # Runge-Kutta d'ordre 2
            t = j * h
            f1 = k * (p_inspired(depth * t / t_end) - p)
            f2 = k * (p_inspired(depth * (t + h / 2) / t_end) - (p + h / 2 * f1))
            p += h * f2
        worst = max(worst, abs(p - float(row[f"p_t{i + 1}_bar"])))
    assert worst < 5e-4, f"écart Schreiner trop grand : {worst:.2e} bar"
    print(f"OK  Schreiner pendant la descente (écart max {worst:.1e} bar)")


def test_long_dive_saturates():
    """Après très longtemps à profondeur constante, tous les tissus tendent vers p_inspirée."""
    depth = 20.0
    t_desc = round(depth / 18.0 * 6) / 6
    rows = run([(0.0, 0.0), (t_desc, depth), (10000.0, depth)])
    last = rows[-1]
    for i in range(16):
        assert abs(float(last[f"p_t{i + 1}_bar"]) - p_inspired(depth)) < 1e-3
    print("OK  saturation après une très longue plongée")


def test_ascent_gradient_factor_sign():
    """gf_max est négatif au fond (sous-saturé) et positif juste après la remontée
    d'une plongée longue."""
    t_d = 100.0 / 60.0
    rows = run([(0.0, 0.0), (t_d, 30.0), (t_d + 15.0, 30.0), (t_d + 15.0 + 3.0, 0.0),
                (t_d + 15.0 + 3.0 + 10.0, 0.0)])
    assert float(rows[len(rows) // 3]["gf_max"]) < 0.0
    assert max(float(r["gf_max"]) for r in rows) > 0.0
    print("OK  signe du gradient factor")


if __name__ == "__main__":
    M.compile_c()
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
    print("\nTous les tests sont passés.")
