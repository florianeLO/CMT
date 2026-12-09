#!/usr/bin/env python3
"""
ndl.py - Limite sans palier (no-decompression limit, NDL) du modèle, par profondeur.

On simule une longue plongée carrée avec tissues.c et on cherche le premier instant
où le plafond (ceiling_m) devient positif : à partir de là, une remontée directe à la
surface dépasserait la M-value d'au moins un compartiment.

Le temps est compté à partir de la fin de la descente (temps passé au fond).
Les temps au fond des scénarios sont ensuite choisis comme une même fraction de cette
limite pour chaque profondeur (voir BOTTOM_FRACTION), ce qui rend les profondeurs
comparables entre elles.
"""
import shutil
import tempfile
from pathlib import Path

import main as M
from generate_profiles import DESCENT_RATE, q, write_profile

BOTTOM_FRACTION = 0.8      # temps au fond = 80 % de la limite sans palier
_CACHE = {}


def bottom_time_limit(depth, max_bottom_min=300.0):
    """Temps maximal au fond [min] avant que le plafond devienne positif."""
    if depth in _CACHE:
        return _CACHE[depth]
    a, b = M.load_coefficients()
    t_desc = q(depth / DESCENT_RATE)
    pts = [(0.0, 0.0), (t_desc, depth), (t_desc + q(max_bottom_min), depth),
           (t_desc + q(max_bottom_min) + q(depth / 10.0), 0.0),
           (t_desc + q(max_bottom_min) + q(depth / 10.0) + q(10), 0.0)]
    with tempfile.TemporaryDirectory() as tmp:
        w = Path(tmp)
        (w / "data").mkdir()
        (w / "results").mkdir()
        shutil.copy(M.COEF, w / "data" / "zhl16c_n2.csv")
        write_profile(w / "p.csv", pts)
        rows = M.post_process(M.run_model(w / "p.csv", w), a, b)
    first = next(r for r in rows if float(r["ceiling_m"]) > 0.0)
    limit = float(first["time_min"]) - t_desc
    _CACHE[depth] = limit
    return limit


def bottom_time(depth, fraction=BOTTOM_FRACTION):
    """Temps au fond d'un scénario, arrondi à la minute inférieure (au moins 1 min)."""
    return max(int(bottom_time_limit(depth) * fraction), 1)


if __name__ == "__main__":
    M.compile_c()
    print("profondeur [m] | limite sans palier au fond [min] | temps au fond à %.0f %% [min]"
          % (100 * BOTTOM_FRACTION))
    for d in (18, 25, 30, 40):
        print(f"{d:14d} | {bottom_time_limit(d):33.1f} | {bottom_time(d):d}")
