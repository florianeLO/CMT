#!/usr/bin/env python3
"""Figures of the report, drawn from results that have already been computed.

All figures go to results/figures/. If matplotlib is not installed the figures
are simply skipped and the rest of the results (the CSV tables) is produced
anyway.
"""
from constants import FIGURES
from dive_profiles import ASCENT_RATES, DEPTHS, STOPS, scenario_name

REFERENCE_DEPTH = 30        # depth illustrated in the time-series panels


def _pyplot():
    """Import matplotlib in file mode, or return None if it is missing."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: figures skipped.")
        return None
    return plt


def _rate_colors(plt):
    cmap = plt.get_cmap("viridis")
    return {rate: cmap(i / max(len(ASCENT_RATES) - 1, 1))
            for i, rate in enumerate(ASCENT_RATES)}


def _depth_colors(plt):
    cmap = plt.get_cmap("plasma")
    return {depth: cmap(i / max(len(DEPTHS) - 1, 1))
            for i, depth in enumerate(DEPTHS)}


def _spearman(x, y):
    """Spearman rank correlation, without an external dependency."""
    def ranks(values):
        order = sorted(range(len(values)), key=lambda i: values[i])
        result = [0.0] * len(values)
        for position, index in enumerate(order):
            result[index] = float(position)
        return result

    rx, ry = ranks(x), ranks(y)
    n = len(x)
    mean_x, mean_y = sum(rx) / n, sum(ry) / n
    covariance = sum((a - mean_x) * (b - mean_y) for a, b in zip(rx, ry))
    spread = (sum((a - mean_x) ** 2 for a in rx)
              * sum((b - mean_y) ** 2 for b in ry)) ** 0.5
    return covariance / spread if spread else 0.0


# ---------------------------------------------------------------------------
def plot_synthesis(scenarios, sweep, sensitivity):
    """Six-panel summary figure: the question of the project at a glance."""
    plt = _pyplot()
    if plt is None:
        return None
    FIGURES.mkdir(parents=True, exist_ok=True)
    colors = _rate_colors(plt)
    depth_colors = _depth_colors(plt)

    fig, axes = plt.subplots(2, 3, figsize=(16.5, 9))
    (ax_profile, ax_gf, ax_radius), (ax_rate_gf, ax_scatter, ax_sens) = axes

    # --- (a) the profiles being compared, at the reference depth -------------
    for rate in ASCENT_RATES:
        for stop, style in zip(STOPS, ("-", "--")):
            points = scenarios[scenario_name(REFERENCE_DEPTH, rate, stop)]["points"]
            ax_profile.plot([t for t, _ in points], [-d for _, d in points],
                            style, color=colors[rate], lw=1.6)
    ax_profile.set_title(f"(a) Simulated profiles at {REFERENCE_DEPTH} m\n"
                         "solid = no stop, dashed = 5 m / 3 min safety stop",
                         fontsize=10)
    ax_profile.set_xlabel("time [min]")
    ax_profile.set_ylabel("depth [m]")
    ax_profile.grid(alpha=0.3)

    # --- (b) the dissolved gas indicator over time ---------------------------
    for rate in ASCENT_RATES:
        for stop, style in zip(STOPS, ("-", "--")):
            rows = scenarios[scenario_name(REFERENCE_DEPTH, rate, stop)]["tissues"]
            ax_gf.plot([r["time_min"] for r in rows], [r["gf_max"] for r in rows],
                       style, color=colors[rate], lw=1.4,
                       label=f"{rate} m/min" if stop is None else None)
    ax_gf.axhline(1.0, color="red", ls="--", lw=1)
    ax_gf.text(0.02, 1.02, "M-value (gf = 1)", color="red", fontsize=8,
               transform=ax_gf.get_yaxis_transform())
    ax_gf.axhline(0.0, color="grey", ls=":", lw=1)
    ax_gf.set_title("(b) Supersaturation of the leading compartment", fontsize=10)
    ax_gf.set_xlabel("time [min]")
    ax_gf.set_ylabel("gf_max  [-]")
    ax_gf.legend(fontsize=8, title="ascent rate", title_fontsize=8)
    ax_gf.grid(alpha=0.3)

    # --- (c) the free gas indicator over time --------------------------------
    for rate in ASCENT_RATES:
        for stop, style in zip(STOPS, ("-", "--")):
            rows = scenarios[scenario_name(REFERENCE_DEPTH, rate, stop)]["bubble"]
            ax_radius.plot([r["time_min"] for r in rows],
                           [r["radius_um"] for r in rows],
                           style, color=colors[rate], lw=1.4)
    ax_radius.set_title("(c) Bubble radius", fontsize=10)
    ax_radius.set_xlabel("time [min]")
    ax_radius.set_ylabel("radius [um]")
    ax_radius.grid(alpha=0.3)

    # --- (d) gf_max against ascent rate, all depths --------------------------
    for depth in DEPTHS:
        for label, style in (("none", "-"), ("5m/3min", "--")):
            rows = sorted((r for r in sweep
                           if r["depth_m"] == depth and r["stop"] == label),
                          key=lambda r: r["ascent_rate_m_min"])
            ax_rate_gf.plot([r["ascent_rate_m_min"] for r in rows],
                            [r["gf_max"] for r in rows], style,
                            color=depth_colors[depth], marker="o", ms=3, lw=1.4,
                            label=f"{depth} m" if label == "none" else None)
    ax_rate_gf.axhline(1.0, color="red", ls="--", lw=1)
    ax_rate_gf.axvline(10, color="black", ls=":", lw=1)
    ax_rate_gf.text(10.5, ax_rate_gf.get_ylim()[0], "10 m/min\n(recommended)",
                    fontsize=7, va="bottom")
    ax_rate_gf.set_title("(d) Effect of the ascent rate", fontsize=10)
    ax_rate_gf.set_xlabel("ascent rate [m/min]")
    ax_rate_gf.set_ylabel("gf_max  [-]")
    ax_rate_gf.legend(fontsize=8, title="depth", title_fontsize=8)
    ax_rate_gf.grid(alpha=0.3)

    # --- (e) do the two indicators rank the profiles the same way? -----------
    gf_values = [s["indicators"]["gf_max"] for s in scenarios.values()]
    surface_values = [s["indicators"]["radius_at_surface_um"] for s in scenarios.values()]
    max_values = [s["indicators"]["radius_max_um"] for s in scenarios.values()]
    for scenario in scenarios.values():
        marker = "o" if scenario["params"]["stop_depth_m"] == "" else "^"
        ax_scatter.scatter(scenario["indicators"]["gf_max"],
                           scenario["indicators"]["radius_max_um"],
                           color=depth_colors[scenario["params"]["depth_m"]],
                           marker=marker, s=38, edgecolor="white", linewidth=0.5)
    rho = _spearman(gf_values, max_values)
    rho_surface = _spearman(gf_values, surface_values)
    ax_scatter.set_title("(e) Do the two indicators rank the profiles alike?\n"
                         f"Spearman = {rho:.3f}  (biased surfacing-radius "
                         f"indicator: {rho_surface:.3f})", fontsize=10)
    ax_scatter.set_xlabel("gf_max  [-]   (dissolved gas)")
    ax_scatter.set_ylabel("largest radius [um]   (free gas)")
    ax_scatter.grid(alpha=0.3)
    ax_scatter.scatter([], [], color="grey", marker="o", label="no stop")
    ax_scatter.scatter([], [], color="grey", marker="^", label="safety stop")
    ax_scatter.legend(fontsize=8)

    # --- (f) sensitivity to the initial radius -------------------------------
    radii = sorted({r["initial_radius_um"] for r in sensitivity})
    for depth in DEPTHS:
        rows = [r for r in sensitivity
                if r["depth_m"] == depth and r["stop"] == "none"
                and r["ascent_rate_m_min"] == ASCENT_RATES[-1]]
        by_radius = {r["initial_radius_um"]: r["radius_max_um"] for r in rows}
        ax_sens.plot(radii, [by_radius.get(x, float("nan")) for x in radii],
                     marker="o", ms=4, color=depth_colors[depth], label=f"{depth} m")
    ax_sens.set_xscale("log")
    ax_sens.set_yscale("log")
    ax_sens.set_title(f"(f) Sensitivity to the initial radius\n"
                      f"ascent at {ASCENT_RATES[-1]} m/min, no stop", fontsize=10)
    ax_sens.set_xlabel("initial nucleus radius [um]")
    ax_sens.set_ylabel("largest radius [um]")
    ax_sens.legend(fontsize=8, title="depth", title_fontsize=8)
    ax_sens.grid(alpha=0.3, which="both")

    fig.suptitle("Nitrogen dynamics and bubble growth during the ascent in "
                 "recreational scuba diving\nBuhlmann ZH-L16C model (16 "
                 "compartments) coupled to a spherical Epstein-Plesset bubble",
                 fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIGURES / "synthesis.png", dpi=150)
    plt.close(fig)
    print("  synthesis.png")
    return rho


# ---------------------------------------------------------------------------
def plot_per_depth(scenarios):
    """One figure per depth: gf_max and bubble radius, with and without stop."""
    plt = _pyplot()
    if plt is None:
        return
    FIGURES.mkdir(parents=True, exist_ok=True)
    colors = _rate_colors(plt)

    for depth in DEPTHS:
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex="col")
        for column, stop in enumerate(STOPS):
            for rate in ASCENT_RATES:
                scenario = scenarios[scenario_name(depth, rate, stop)]
                axes[0][column].plot([r["time_min"] for r in scenario["tissues"]],
                                     [r["gf_max"] for r in scenario["tissues"]],
                                     color=colors[rate], lw=1.4, label=f"{rate} m/min")
                axes[1][column].plot([r["time_min"] for r in scenario["bubble"]],
                                     [r["radius_um"] for r in scenario["bubble"]],
                                     color=colors[rate], lw=1.4)
            axes[0][column].axhline(1.0, color="red", ls="--", lw=1)
            axes[0][column].set_title("no stop" if stop is None
                                      else f"safety stop {stop[0]:g} m / {stop[1]:g} min",
                                      fontsize=10)
            axes[1][column].set_xlabel("time [min]")
            for row in (0, 1):
                axes[row][column].grid(alpha=0.3)
        axes[0][0].set_ylabel("gf_max  [-]")
        axes[1][0].set_ylabel("bubble radius [um]")
        axes[0][1].legend(fontsize=8, title="ascent rate", title_fontsize=8)
        bottom = scenarios[scenario_name(depth, ASCENT_RATES[0],
                                         STOPS[0])]["params"]["bottom_time_min"]
        fig.suptitle(f"Dive to {depth} m, {bottom} min at the bottom "
                     f"(80 % of the no-decompression limit of the model)")
        fig.tight_layout()
        fig.savefig(FIGURES / f"scenario_d{depth}.png", dpi=150)
        plt.close(fig)
    print(f"  {len(DEPTHS)} figures scenario_d*.png")


def plot_speed_sweep(sweep):
    """Both indicators against the ascent rate."""
    plt = _pyplot()
    if plt is None:
        return
    FIGURES.mkdir(parents=True, exist_ok=True)
    depth_colors = _depth_colors(plt)

    fig, (ax_gf, ax_radius) = plt.subplots(1, 2, figsize=(12, 4.5))
    for depth in DEPTHS:
        for label, style in (("none", "-"), ("5m/3min", "--")):
            rows = sorted((r for r in sweep
                           if r["depth_m"] == depth and r["stop"] == label),
                          key=lambda r: r["ascent_rate_m_min"])
            rates = [r["ascent_rate_m_min"] for r in rows]
            ax_gf.plot(rates, [r["gf_max"] for r in rows], style,
                       color=depth_colors[depth], marker="o", ms=3,
                       label=f"{depth} m, {'no' if label == 'none' else 'with'} stop")
            ax_radius.plot(rates, [r["radius_max_um"] for r in rows], style,
                           color=depth_colors[depth], marker="o", ms=3)
    ax_gf.axhline(1.0, color="red", ls="--", lw=1)
    ax_gf.set_xlabel("ascent rate [m/min]")
    ax_gf.set_ylabel("gf_max  [-]")
    ax_gf.set_title("Dissolved gas indicator")
    ax_gf.legend(fontsize=7, ncol=2)
    ax_radius.set_xlabel("ascent rate [m/min]")
    ax_radius.set_ylabel("largest radius [um]")
    ax_radius.set_title("Free gas indicator")
    for ax in (ax_gf, ax_radius):
        ax.axvline(10, color="black", ls=":", lw=1)
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIGURES / "gf_max_vs_speed.png", dpi=150)
    plt.close(fig)
    print("  gf_max_vs_speed.png")
