#!/usr/bin/env python3
"""
generate_profiles.py - Génère les profils de plongée (carrés) du projet et,
optionnellement, lance le programme C bin/buhlmann sur chacun.

Format de sortie (compatible avec main_buhlmann.c) :
    time_min,depth_m
    0,0
    ...
La profondeur varie linéairement entre deux points (waypoints).

Usage :
    python generate_profiles.py                  # écrit profiles/*.csv + manifest
    python generate_profiles.py --run            # + exécute bin/buhlmann -> results/*.csv
    python generate_profiles.py --run --dt 5     # pas de sortie de 5 s
"""
import argparse
import csv
import itertools
import subprocess
from pathlib import Path

# ----------------------------------------------------------------------------
# Paramètres du balayage de scénarios (à adapter)
# ----------------------------------------------------------------------------
DESCENT_RATE = 18.0        # m/min, vitesse de descente (fixe)
SURFACE_TIME = 30.0        # min passées en surface après la plongée

DEPTHS = [18, 25, 30, 40]            # m
ASCENT_RATES = [5, 9, 10, 18]        # m/min (10 m/min ~ recommandation, 18 = rapide)
STOPS = [None, (5.0, 3.0)]           # None = pas de palier ; (profondeur m, durée min)

# Temps passé au fond (après la descente) : main.py le calcule avec ndl.py, comme une même
# fraction (80 %) de la limite sans palier du modèle pour chaque profondeur.
# Les valeurs ci-dessous ne servent que si on lance ce fichier seul.
BOTTOM_TIME = {18: 47, 25: 20, 30: 12, 40: 6}   # min


STEP_MIN = 10.0 / 60.0   # pas de temps de tissues.c (10 s)


def q(duration_min):
    """Arrondit une durée au pas de 10 s de tissues.c (au moins un pas).

    tissues.c avance par pas fixes de 10 s et utilise la pente du segment où le pas
    commence : si un changement de pente tombe entre deux pas, le calcul est faussé.
    En calant chaque durée sur un multiple de 10 s, tous les points du profil tombent
    sur la grille de calcul. La vitesse réelle diffère donc légèrement de la vitesse
    demandée (voir effective_rate dans main.py).
    """
    return max(round(duration_min / STEP_MIN), 1) * STEP_MIN


def build_profile(depth, bottom_time, ascent_rate, stop=None,
                  descent_rate=DESCENT_RATE, surface_time=SURFACE_TIME):
    """Retourne la liste de waypoints [(t_min, depth_m), ...] d'une plongée carrée.

    bottom_time : durée au fond, comptée à partir de la fin de la descente.
    stop        : None ou (profondeur_m, durée_min) du palier de sécurité.
    """
    t = 0.0
    pts = [(t, 0.0)]

    t += q(depth / descent_rate)                  # descente
    pts.append((t, depth))

    t += q(bottom_time)                           # palier de fond (carré)
    pts.append((t, depth))

    if stop is not None:
        stop_depth, stop_dur = stop
        t += q((depth - stop_depth) / ascent_rate)  # remontée jusqu'au palier
        pts.append((t, stop_depth))
        t += q(stop_dur)                          # palier de sécurité
        pts.append((t, stop_depth))
        t += q(stop_depth / ascent_rate)          # remontée finale
    else:
        t += q(depth / ascent_rate)               # remontée directe
    pts.append((t, 0.0))

    t += q(surface_time)                          # temps en surface
    pts.append((t, 0.0))
    return pts


def scenario_name(depth, rate, stop):
    stop_tag = "nostop" if stop is None else f"stop{stop[0]:g}m{stop[1]:g}min"
    return f"d{depth}_v{rate}_{stop_tag}"


def write_profile(path, pts):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_min", "depth_m"])
        for t, d in pts:
            # 12 décimales : un temps arrondi après le pas de calcul de tissues.c
            # (ex. 1.6667 au lieu de 1.666666...) décalerait le changement de pente d'un pas.
            w.writerow([f"{t:.12f}", f"{d:.6f}"])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="profiles", help="dossier des profils")
    ap.add_argument("--results", default="results", help="dossier des résultats C")
    ap.add_argument("--run", action="store_true", help="lancer bin/buhlmann")
    ap.add_argument("--exe", default="bin/buhlmann", help="exécutable C")
    ap.add_argument("--coef", default="data/zhl16c_n2.csv", help="fichier de coefficients")
    ap.add_argument("--dt", type=float, default=10.0, help="pas de sortie [s]")
    args = ap.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    res_dir = Path(args.results)
    if args.run:
        res_dir.mkdir(parents=True, exist_ok=True)

    manifest = []
    for depth, rate, stop in itertools.product(DEPTHS, ASCENT_RATES, STOPS):
        name = scenario_name(depth, rate, stop)
        pts = build_profile(depth, BOTTOM_TIME[depth], rate, stop)
        write_profile(out_dir / f"{name}.csv", pts)
        manifest.append({
            "name": name,
            "depth_m": depth,
            "bottom_time_min": BOTTOM_TIME[depth],
            "ascent_rate_m_min": rate,
            "stop_depth_m": "" if stop is None else stop[0],
            "stop_duration_min": "" if stop is None else stop[1],
            "total_time_min": f"{pts[-1][0]:.2f}",
        })

        if args.run:
            with open(out_dir / f"{name}.csv") as fin, \
                 open(res_dir / f"{name}.csv", "w") as fout:
                subprocess.run([args.exe, args.coef, str(args.dt)],
                               stdin=fin, stdout=fout, check=True)

    with open(out_dir / "manifest.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(manifest[0].keys()))
        w.writeheader()
        w.writerows(manifest)

    print(f"{len(manifest)} profils écrits dans {out_dir}/"
          + (f", résultats dans {res_dir}/" if args.run else ""))


if __name__ == "__main__":
    main()
