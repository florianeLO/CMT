#!/usr/bin/env python3
"""
main.py - Lance tous les scénarios du projet, de bout en bout, avec src/tissues.c.

Étapes :
  1. compile src/tissues.c -> bin/tissues
  2. génère les profils de plongée (profiles/*.csv)
  3. exécute tissues sur chaque profil (results/<scénario>.csv)
  4. calcule les indicateurs (gf_max, compartiment directeur, plafond)
  5. écrit results/summary.csv et trace les figures (results/figures/) si matplotlib est installé

tissues.c lit toujours data/profile_example.csv et data/zhl16c_n2.csv et écrit
results/tissues_output.csv (chemins fixes, pas d'arguments). Pour ne pas toucher à
vos fichiers, chaque scénario est exécuté dans un dossier temporaire qui contient
sa propre copie de ces fichiers. tissues.c n'est pas modifié.

Usage (depuis n'importe quel dossier) :
    python3 src/main.py
    python3 src/main.py --no-plots
"""
import argparse
import csv
import itertools
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from generate_profiles import (DEPTHS, ASCENT_RATES, STOPS,  # noqa: E402
                               build_profile, scenario_name, write_profile)

C_SOURCE = SRC / "tissues.c"
EXE = ROOT / "bin" / ("tissues.exe" if sys.platform == "win32" else "tissues")
COEF = ROOT / "data" / "zhl16c_n2.csv"
PROFILES = ROOT / "profiles"
RESULTS = ROOT / "results"

P_SURFACE = 1.01325   # bar, comme dans tissues.c
BAR_PER_M = 0.1
N_CPT = 16


# ----------------------------------------------------------------------------
# 1. Compilation (toujours refaite : c'est rapide, et cela évite les exécutables
#    à signature invalide sur Mac)
# ----------------------------------------------------------------------------
def compile_c():
    print("Compilation de bin/tissues ...")
    EXE.parent.mkdir(exist_ok=True)
    subprocess.run(["gcc", "-O2", "-o", str(EXE), str(C_SOURCE), "-lm"], check=True)


# ----------------------------------------------------------------------------
# Coefficients ZH-L16C (pour calculer gf_max et le plafond en Python)
# ----------------------------------------------------------------------------
def load_coefficients():
    a, b = [], []
    with open(COEF) as f:
        next(f)  # en-tête
        for line in f:
            parts = line.strip().split(",")
            if len(parts) >= 4:
                a.append(float(parts[2]))
                b.append(float(parts[3]))
    if len(a) != N_CPT:
        raise SystemExit(f"{COEF} : {len(a)} compartiments lus, {N_CPT} attendus")
    return a, b


# ----------------------------------------------------------------------------
# 3. Exécution de tissues.c dans un dossier temporaire
# ----------------------------------------------------------------------------
def run_model(profile_path, workdir):
    shutil.copy(profile_path, workdir / "data" / "profile_example.csv")
    subprocess.run([str(EXE)], cwd=workdir, check=True, stdout=subprocess.DEVNULL)
    return workdir / "results" / "tissues_output.csv"


# ----------------------------------------------------------------------------
# 4. Indicateurs calculés à partir des pressions des 16 compartiments
# ----------------------------------------------------------------------------
def post_process(raw_path, a, b):
    """Lit la sortie de tissues.c et ajoute gf_max, leading_cpt et ceiling_m.

    gf = (p_t - p_amb) / (M - p_amb), avec M = a + p_amb / b  (1 = M-value atteinte).
    plafond : pression ambiante minimale tolérée = max_i (p_t_i - a_i) * b_i.
    """
    rows = []
    with open(raw_path) as f:
        for r in csv.DictReader(f):
            p_amb = float(r["ambient_pressure_bar"])
            pt = [float(r[f"tissue_{i + 1}"]) for i in range(N_CPT)]
            gfs = [(pt[i] - p_amb) / (a[i] + p_amb / b[i] - p_amb) for i in range(N_CPT)]
            gf_max = max(gfs)
            p_ceil = max((pt[i] - a[i]) * b[i] for i in range(N_CPT))
            ceiling = max((p_ceil - P_SURFACE) / BAR_PER_M, 0.0)
            row = {"time_min": r["time_min"], "depth_m": r["depth_m"],
                   "p_amb_bar": r["ambient_pressure_bar"]}
            for i in range(N_CPT):
                row[f"p_t{i + 1}_bar"] = f"{pt[i]:.5f}"
            row["gf_max"] = f"{gf_max:.5f}"
            row["leading_cpt"] = gfs.index(gf_max) + 1
            row["ceiling_m"] = f"{ceiling:.3f}"
            rows.append(row)
    return rows


def write_rows(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def summarize(rows, ascent_start_min):
    """Indicateurs de sursaturation, cherchés à partir du début de la remontée."""
    asc = [r for r in rows if float(r["time_min"]) >= ascent_start_min - 1e-9]
    best = max(asc, key=lambda r: float(r["gf_max"]))
    dt_min = float(rows[1]["time_min"]) - float(rows[0]["time_min"])
    time_super = sum(dt_min for r in rows if float(r["gf_max"]) > 0.0)
    return {
        "gf_max": f"{float(best['gf_max']):.4f}",
        "t_gf_max_min": f"{float(best['time_min']):.3f}",
        "depth_at_gf_max_m": f"{float(best['depth_m']):.2f}",
        "leading_cpt": best["leading_cpt"],
        "ceiling_max_m": f"{max(float(r['ceiling_m']) for r in rows):.2f}",
        "time_supersat_min": f"{time_super:.2f}",
    }


# ----------------------------------------------------------------------------
# 5. Figures
# ----------------------------------------------------------------------------
def make_plots(scenarios):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib n'est pas installé : figures ignorées.")
        return

    fig_dir = RESULTS / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    cmap = plt.get_cmap("viridis")
    colors = {r: cmap(i / max(len(ASCENT_RATES) - 1, 1)) for i, r in enumerate(ASCENT_RATES)}

    for depth in DEPTHS:
        fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
        for ax, stop in zip(axes, STOPS):
            for rate in ASCENT_RATES:
                rows = scenarios[scenario_name(depth, rate, stop)]["rows"]
                t = [float(r["time_min"]) for r in rows]
                gf = [float(r["gf_max"]) for r in rows]
                ax.plot(t, gf, color=colors[rate], label=f"{rate} m/min")
            ax.axhline(1.0, color="red", ls="--", lw=1, label="M-value")
            ax.axhline(0.0, color="grey", ls=":", lw=1)
            ax.set_xlabel("temps [min]")
            ax.set_title("sans palier" if stop is None
                         else f"palier {stop[0]:g} m / {stop[1]:g} min")
            ax.grid(alpha=0.3)
        axes[0].set_ylabel("gf_max (sursaturation / tolérée)")
        axes[1].legend(title="vitesse de remontée", fontsize=8)
        bt = scenarios[scenario_name(depth, ASCENT_RATES[0], STOPS[0])]["params"]["bottom_time_min"]
        fig.suptitle(f"Plongée à {depth} m, {bt} min au fond")
        fig.tight_layout()
        fig.savefig(fig_dir / f"gf_max_d{depth}.png", dpi=150)
        plt.close(fig)
    print(f"Figures écrites dans {fig_dir}/")


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-plots", action="store_true", help="ne pas tracer de figures")
    args = ap.parse_args()

    compile_c()
    import ndl   # importé ici (et non en haut du fichier) car ndl.py importe main.py
    a, b = load_coefficients()
    PROFILES.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)

    scenarios = {}
    combos = list(itertools.product(DEPTHS, ASCENT_RATES, STOPS))

    with tempfile.TemporaryDirectory() as tmp:
        workdir = Path(tmp)
        (workdir / "data").mkdir()
        (workdir / "results").mkdir()
        shutil.copy(COEF, workdir / "data" / "zhl16c_n2.csv")

        for i, (depth, rate, stop) in enumerate(combos, 1):
            name = scenario_name(depth, rate, stop)
            bottom = ndl.bottom_time(depth)   # même fraction de la limite sans palier partout
            pts = build_profile(depth, bottom, rate, stop)
            write_profile(PROFILES / f"{name}.csv", pts)

            raw = run_model(PROFILES / f"{name}.csv", workdir)
            rows = post_process(raw, a, b)
            write_rows(RESULTS / f"{name}.csv", rows)

            scenarios[name] = {
                "rows": rows,
                "params": {
                    "name": name,
                    "depth_m": depth,
                    "bottom_time_min": bottom,
                    "ascent_rate_m_min": rate,
                    "effective_rate_m_min": f"{((depth if stop is None else depth - stop[0]) / (pts[3][0] - pts[2][0])):.2f}",
                    "stop_depth_m": "" if stop is None else stop[0],
                    "stop_duration_min": "" if stop is None else stop[1],
                },
                "summary": summarize(rows, pts[2][0]),  # pts[2] = début de la remontée
            }
            print(f"[{i:2d}/{len(combos)}] {name}  gf_max = {scenarios[name]['summary']['gf_max']}")

    out = RESULTS / "summary.csv"
    first = scenarios[next(iter(scenarios))]
    fields = list(first["params"].keys()) + list(first["summary"].keys())
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for sc in scenarios.values():
            w.writerow({**sc["params"], **sc["summary"]})
    print(f"Récapitulatif écrit dans {out}")

    if not args.no_plots:
        make_plots(scenarios)


if __name__ == "__main__":
    main()
