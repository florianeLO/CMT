#!/usr/bin/env python3
"""
speed_sweep.py - Balayage fin de la vitesse de remontée (issues #20, #32, #33).

Pour chaque profondeur, avec et sans palier de sécurité, on fait varier la vitesse de
remontée sur une large plage et on relève gf_max (sursaturation maximale à partir de la
remontée, en fraction de la limite de Bühlmann). Le temps au fond est le même pourcentage
de la limite sans palier pour toutes les profondeurs (voir ndl.py).

Sorties :
  results/speed_sweep.csv      une ligne par (profondeur, palier, vitesse)
  results/threshold_speeds.csv vitesse à laquelle gf_max atteint chaque critère
  results/figures/gf_max_vs_speed.png

Usage :
    python3 src/speed_sweep.py
"""
import csv
import shutil
import tempfile
from pathlib import Path

import main as M
import ndl
from generate_profiles import DEPTHS, STOPS, build_profile, write_profile

RATES = [3, 5, 7, 9, 10, 12, 15, 18, 24, 30, 45, 60]    # m/min
CRITERIA = [0.80, 0.85]     # valeurs de gf_max utilisées pour définir une "vitesse seuil"


def stop_label(stop):
    return "sans palier" if stop is None else f"palier {stop[0]:g} m / {stop[1]:g} min"


def threshold(rates, values, criterion):
    """Première vitesse (interpolée linéairement) où values atteint criterion.

    Retourne None si le critère n'est jamais atteint, et la plus petite vitesse
    s'il est déjà atteint à la plus lente.
    """
    if values[0] >= criterion:
        return rates[0]
    for i in range(1, len(rates)):
        if values[i] >= criterion:
            frac = (criterion - values[i - 1]) / (values[i] - values[i - 1])
            return rates[i - 1] + frac * (rates[i] - rates[i - 1])
    return None


def main():
    M.compile_c()
    a, b = M.load_coefficients()
    M.RESULTS.mkdir(exist_ok=True)

    table = []
    with tempfile.TemporaryDirectory() as tmp:
        w = Path(tmp)
        (w / "data").mkdir()
        (w / "results").mkdir()
        shutil.copy(M.COEF, w / "data" / "zhl16c_n2.csv")
        for stop in STOPS:
            for depth in DEPTHS:
                bt = ndl.bottom_time(depth)
                for rate in RATES:
                    pts = build_profile(depth, bt, rate, stop)
                    write_profile(w / "p.csv", pts)
                    rows = M.post_process(M.run_model(w / "p.csv", w), a, b)
                    s = M.summarize(rows, pts[2][0])
                    first_leg = depth if stop is None else depth - stop[0]
                    table.append({
                        "depth_m": depth,
                        "stop": "none" if stop is None else f"{stop[0]:g}m_{stop[1]:g}min",
                        "bottom_time_min": bt,
                        "ascent_rate_m_min": rate,
                        "effective_rate_m_min": f"{first_leg / (pts[3][0] - pts[2][0]):.2f}",
                        "gf_max": s["gf_max"],
                        "leading_cpt": s["leading_cpt"],
                    })
            print(f"balayage terminé : {stop_label(stop)}")

    with open(M.RESULTS / "speed_sweep.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(table[0].keys()))
        wr.writeheader()
        wr.writerows(table)

    # Vitesses seuil
    thr_rows = []
    for stop in STOPS:
        key = "none" if stop is None else f"{stop[0]:g}m_{stop[1]:g}min"
        for depth in DEPTHS:
            sel = [r for r in table if r["depth_m"] == depth and r["stop"] == key]
            rates = [r["ascent_rate_m_min"] for r in sel]
            gfs = [float(r["gf_max"]) for r in sel]
            for crit in CRITERIA:
                v = threshold(rates, gfs, crit)
                thr_rows.append({
                    "depth_m": depth, "stop": key, "criterion_gf_max": crit,
                    "threshold_rate_m_min": "not reached" if v is None else f"{v:.1f}",
                })
    with open(M.RESULTS / "threshold_speeds.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(thr_rows[0].keys()))
        wr.writeheader()
        wr.writerows(thr_rows)

    print("\nVitesse de remontée [m/min] à laquelle gf_max atteint le critère :")
    for r in thr_rows:
        print(f"  {r['depth_m']:>2} m, {r['stop']:>10}, gf_max >= {r['criterion_gf_max']}: "
              f"{r['threshold_rate_m_min']}")

    # Figure
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib absent : figure ignorée.")
        return
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    cmap = plt.get_cmap("viridis")
    for ax, stop in zip(axes, STOPS):
        key = "none" if stop is None else f"{stop[0]:g}m_{stop[1]:g}min"
        for i, depth in enumerate(DEPTHS):
            sel = [r for r in table if r["depth_m"] == depth and r["stop"] == key]
            ax.plot([r["ascent_rate_m_min"] for r in sel],
                    [float(r["gf_max"]) for r in sel], "o-", ms=3,
                    color=cmap(i / max(len(DEPTHS) - 1, 1)),
                    label=f"{depth} m ({sel[0]['bottom_time_min']} min au fond)")
        for crit in CRITERIA:
            ax.axhline(crit, color="grey", ls=":", lw=1)
        ax.set_xscale("log")
        ax.minorticks_off()
        ax.set_xticks(RATES)
        ax.set_xticklabels([str(r) for r in RATES], fontsize=7)
        ax.set_xlabel("vitesse de remontée [m/min]")
        ax.set_title(stop_label(stop))
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("gf_max (1 = limite de Bühlmann)")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    out = M.RESULTS / "figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "gf_max_vs_speed.png", dpi=150)
    print(f"\nFigure écrite dans {out / 'gf_max_vs_speed.png'}")


if __name__ == "__main__":
    main()
