"""Generate updated Figure 1 (with 0 <= t <= 3 correlation inset), new Figure 5
(transferability across initial states, spectra, discretizations, and scaling),
and new Supplementary Figure S5 (bandwidth (Lambda/W)^3 convergence & channel endpoints).
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIG = ROOT / "figures"

BLUE, ORANGE, GREEN, PURPLE, GRAY = "#36648b", "#ba7446", "#54847b", "#84608c", "#666666"
DARK = "#222222"
BANDWIDTH = 16.0

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "lines.linewidth": 1.25,
    "legend.frameon": False,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "axes.labelsize": 9,
})


def read_csv(name: str):
    return np.genfromtxt(DATA / name, delimiter=",", names=True, encoding="utf-8", dtype=None)


def panel(ax, label: str, title: str, y_letter: float = 1.08, pad: float = 10):
    ax.text(-0.14, y_letter, label, transform=ax.transAxes, fontweight="bold", fontsize=10)
    ax.set_title(title, loc="left", fontsize=9.2, pad=pad)
    ax.grid(alpha=0.15, linewidth=0.5)


def save_all(fig, name: str):
    for ext in ("pdf", "svg", "png"):
        kw = {"bbox_inches": "tight"}
        if ext == "png":
            kw["dpi"] = 400
        fig.savefig(FIG / f"{name}.{ext}", **kw)
    plt.close(fig)


def plot_figure1_with_inset():
    """Regenerate Figure 1 keeping all original curves, adding 0<=t<=3 inset in panel (a)."""
    b = read_csv("finite_bath_curves.csv")
    scan = read_csv("finite_bath_benchmark.csv")
    ins = read_csv("fig1_inset_correlation.csv")

    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.15), layout="constrained")
    for ax in axes.flat:
        ax.set_xlabel("Time, $t$")
    for n, color, ls in ((32, BLUE, "-"), (256, ORANGE, "--")):
        axes[0, 0].plot(b["time"], b[f"correlation_abs_N{n}"], color=color, ls=ls, lw=1.1, label=f"$N_B={n}$")
        axes[0, 1].plot(b["time"], b[f"P_N{n}"], color=color, ls=ls, label=f"finite bath, $N_B={n}$")
        axes[1, 0].plot(b["time"], b[f"D_N{n}"], color=color, ls=ls, label=f"$N_B={n}$")
        axes[1, 0].axvline(2 * np.pi * n / BANDWIDTH, ls=":", lw=0.8, color=color)
    axes[0, 1].plot(b["time"], b["P_Markov"], color=GRAY, ls=":", label="Markov")
    axes[1, 0].axhline(0.05, ls="--", lw=0.8, color=GRAY, label=r"$\delta=0.05$")
    axes[1, 1].plot(scan["N_B"], scan["t_recurrence"], color=GRAY, ls="--", label=r"$t_{\mathrm{rec}}$")
    axes[1, 1].plot(scan["N_B"], scan["t_first_D_gt_005"], "o", ms=3.2, color=BLUE, label=r"$t_{0.05}$")

    axes[0, 0].set(xlim=(0, 120), ylim=(-0.03, 1.06), ylabel=r"$|C_N(t)/C_N(0)|$")
    axes[0, 1].set(xlim=(0, 120), ylabel=r"$P_e(t)$")
    axes[1, 0].set(xlim=(0, 120), ylabel=r"Trace distance, $D(t)$")
    axes[1, 1].set(xlabel=r"Bath modes, $N_B$", ylabel="Time")

    titles = [
        "Discrete correlation rephasing",
        "Exact excited-state population",
        "Error at fixed 5% tolerance",
        "First crossing and recurrence scale",
    ]
    for ax, label, title in zip(axes.flat, "abcd", titles):
        panel(ax, label, title, y_letter=1.34, pad=34)
        ax.legend(
            loc="lower left", bbox_to_anchor=(0, 1.01), ncol=2,
            borderaxespad=0, columnspacing=0.7, handlelength=1.6,
            handletextpad=0.35, labelspacing=0.1,
        )

    # Add crisp framed inset for 0 <= t <= 3 in panel (a) showing tau_B = 1/Lambda = 0.5 and Lorentzian envelope.
    # Placed in t ~ [16, 86] (x in [0.135, 0.72]) so BOTH t=0 AND the N_B=256 revival spike at t=100.53 remain 100% visible!
    ax_pad = axes[0, 0].inset_axes([0.135, 0.23, 0.585, 0.745], zorder=5)
    ax_pad.set_facecolor("white")
    ax_pad.patch.set_alpha(0.97)
    ax_pad.set_xticks([]); ax_pad.set_yticks([])
    for sp in ax_pad.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.55)
        sp.set_color("#888888")

    ax_in = axes[0, 0].inset_axes([0.215, 0.405, 0.485, 0.54], zorder=6)
    ax_in.set_facecolor("white")
    for sp in ax_in.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.6)
        sp.set_color("#444444")
    ax_in.plot(ins["time"], ins["corr_N32"], color=BLUE, ls="-", lw=1.15, label=r"$N_B=32$")
    ax_in.plot(ins["time"], ins["corr_N256"], color=ORANGE, ls="--", lw=1.15, label=r"$N_B=256$")
    ax_in.plot(ins["time"], ins["lorentzian_envelope"], color=DARK, ls=":", lw=1.1, label=r"$e^{-\Lambda t}$")
    ax_in.axvline(0.5, color=GRAY, ls="-.", lw=0.75)
    ax_in.annotate(
        r"$\tau_B=\Lambda^{-1}=0.5$",
        xy=(0.5, 0.37), xytext=(0.95, 0.42),
        fontsize=6.5, color="#333333",
        arrowprops=dict(arrowstyle="->", lw=0.6, color="#555555"),
    )
    ax_in.set(xlim=(0, 3.0), ylim=(-0.03, 1.05), xticks=[0, 1, 2, 3], yticks=[0, 0.5, 1.0])
    ax_in.tick_params(labelsize=6.6, length=2.2, pad=1.4)
    ax_in.set_xlabel("Time, $t$", fontsize=6.7, labelpad=1.0)
    ax_in.legend(loc="upper right", fontsize=6.1, handlelength=1.3, borderpad=0.2, labelspacing=0.14)

    save_all(fig, "finite_bath_markov_benchmark")
    print("Saved updated Figure 1 (finite_bath_markov_benchmark)")


def plot_figure5_transferability():
    """New 4-panel Figure 5 showcasing transferability across states, spectra, grids, and scaling."""
    ch = read_csv("channel_baseline_curves.csv")
    chain = read_csv("transfer_chain_semicircular_W16.csv")
    jitt = read_csv("transfer_lorentzian_jittered.csv")
    det_ls = read_csv("transfer_detuned_lorentzian_LS.csv")
    det_nols = read_csv("transfer_detuned_lorentzian_noLS.csv")
    sc = read_csv("universal_ceiling_scaling.csv")

    fig, axes = plt.subplots(2, 2, figsize=(8.0, 6.1), layout="constrained")

    # Panel (a): Arbitrary initial states & worst-case qubit-state certificate (baseline Lorentzian)
    ax = axes[0, 0]
    ax.plot(ch["time"], ch["D_e"], color=BLUE, ls="-", lw=1.2, label=r"$D_{|e\rangle}$ (observed)")
    ax.plot(ch["time"], ch["D_plus"], color=ORANGE, ls="-.", lw=1.15, label=r"$D_{|+\rangle}$ (observed)")
    ax.plot(ch["time"], ch["D_max"], color=DARK, ls="-", lw=1.35, alpha=0.85, label=r"$D_{\max}$ (worst qubit state)")
    ax.plot(ch["time"], ch["B_max"], color=GREEN, ls="--", lw=1.35, label=r"$B_{\max}$ (all-state bound)")
    ax.axhline(0.05, color=GRAY, ls=":", lw=0.85)
    ax.text(55, 0.062, r"$\delta=5\%$", fontsize=7.5, color=GRAY)
    ax.set(xlim=(0, 118), ylim=(1e-4, 1.3), yscale="log",
           xlabel="Time, $t$", ylabel="Trace distance / bound")
    panel(ax, "a", "Initial states and worst-state bound", y_letter=1.24, pad=28)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.01), ncol=2,
              borderaxespad=0, columnspacing=0.55, handlelength=1.5, labelspacing=0.12)

    # Panel (b): Nonuniform 1D tight-binding chain & jittered disordered Lorentzian (showing full range through t_rec=100.53!)
    ax = axes[0, 1]
    ax.plot(chain["time"], chain["D_e"], color=BLUE, ls="-", lw=1.25, label=r"1D chain ($D_{|e\rangle}$)")
    ax.plot(chain["time"], chain["B_e"], color=BLUE, ls="--", lw=1.15, label=r"1D chain ($B_m$ bound)")
    ax.plot(jitt["time"], jitt["D_e"], color=ORANGE, ls="-", lw=1.15, label=r"Jittered Lor. ($D_{|e\rangle}$)")
    ax.plot(jitt["time"], jitt["B_e"], color=ORANGE, ls="--", lw=1.15, label=r"Jittered Lor. ($B_m$ bound)")
    ax.axvline(64.25, color=BLUE, ls=":", lw=0.85, alpha=0.85)
    ax.text(62.5, 0.42, r"$t_{\mathrm{bounce}}$", color=BLUE, fontsize=7.3, ha="right")
    ax.axvline(100.531, color=GRAY, ls="-.", lw=0.8, alpha=0.8)
    ax.text(102.0, 2.2e-4, r"$t_{\mathrm{rec}}$", color=GRAY, fontsize=7.3, ha="left")
    ax.axhline(0.05, color=GRAY, ls=":", lw=0.85)
    ax.text(2.5, 0.06, r"$\delta=5\%$", color=GRAY, fontsize=7.5)
    ax.set(xlim=(0, 118), ylim=(1e-4, 1.3), yscale="log",
           xlabel="Time, $t$", ylabel="Population error / bound")
    panel(ax, "b", "Nonuniform chain and disordered grid", y_letter=1.24, pad=28)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.01), ncol=2,
              borderaxespad=0, columnspacing=0.55, handlelength=1.5, labelspacing=0.12)

    # Panel (c): Detuned Lorentzian (complex kernel & Lamb shift on worst-state distance D_max)
    ax = axes[1, 0]
    ax.plot(det_ls["time"], det_ls["D_max"], color=BLUE, ls="-", lw=1.25, label=r"With Lamb shift ($D_{\max}$)")
    ax.plot(det_ls["time"], det_ls["B_max"], color=GREEN, ls="--", lw=1.25, label=r"With Lamb shift ($B_{\max}$)")
    ax.plot(det_nols["time"], det_nols["D_max"], color=ORANGE, ls="-", lw=1.25, label=r"No Lamb shift ($D_{\max}$)")
    ax.plot(det_nols["time"], det_nols["B_max"], color=PURPLE, ls=":", lw=1.3, label=r"No Lamb shift ($B_{\max}$)")
    ax.axhline(0.05, color=GRAY, ls="-.", lw=0.8)
    ax.text(60, 0.062, r"$\delta=5\%$", fontsize=7.5, color=GRAY)
    ax.set(xlim=(0, 118), ylim=(5e-4, 1.3), yscale="log",
           xlabel="Time, $t$", ylabel="Worst-state distance / bound")
    panel(ax, "c", r"Detuned bath ($\Delta_c/\Lambda=0.5$): Lamb shift", y_letter=1.24, pad=28)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.01), ncol=2,
              borderaxespad=0, columnspacing=0.55, handlelength=1.5, labelspacing=0.12)

    # Panel (d): Weak-coupling ceiling scaling delta* vs eta = gamma * tau_mem across tested spectra (T_0 = 25)
    ax = axes[1, 1]
    styles = [
        ("lorentzian_inf", "Lorentzian (analytic $W\\to\\infty$)", DARK, "-", None),
        ("lorentzian", "Lorentzian ($W/\\Lambda=8$)", BLUE, "None", "o"),
        ("gaussian", "Gaussian ($\\sigma=2$)", GREEN, "--", "s"),
        ("semicircular", "1D chain semicircular", ORANGE, "-.", "^"),
    ]
    eta_line = np.geomspace(0.0018, 0.28, 100)
    ax.plot(eta_line, eta_line, color=GRAY, ls=":", lw=1.15, label=r"Reference scale $\delta^*=\gamma\tau_{\mathrm{mem}}$")
    for key, label, col, ls, mk in styles:
        mask = sc["spectrum"] == key
        x = sc["eta_gamma_tau_mem"][mask]
        y = sc["delta_star"][mask]
        ax.plot(x, y, color=col, ls=ls, marker=mk, ms=3.5 if mk else 0, lw=1.25, label=label)
    ax.set(xscale="log", yscale="log", xlim=(0.0018, 0.28), ylim=(0.0015, 0.25),
           xlabel=r"Dimensionless memory parameter, $\gamma\tau_{\mathrm{mem}}$",
           ylabel=r"Transient ceiling, $\delta_W^*(25)$")
    panel(ax, "d", "Weak-coupling ceiling scale across spectra", y_letter=1.24, pad=28)
    ax.legend(loc="lower right", fontsize=6.9, handlelength=1.45, labelspacing=0.17)

    save_all(fig, "transferability_overview")
    print("Saved new Figure 5 (transferability_overview)")


def plot_figureS5_bandwidth_and_channel():
    """New Supplementary Figure S5: (a) (Lambda/W)^3 band-truncation scaling; (b) channel 5% endpoints."""
    bw = read_csv("bandwidth_scan.csv")
    tr = json.loads((DATA / "transferability_results.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2), layout="constrained")

    # Panel (a): max |P_W - P_inf| vs W/Lambda on log-log
    ax = axes[0]
    colors = (BLUE, GREEN, ORANGE, PURPLE)
    ratios = (0.01, 0.04, 0.10, 0.20)
    for ratio, col, mk in zip(ratios, colors, ("o", "s", "^", "D")):
        xs, ys = [], []
        for row in tr["bandwidth_scan"]:
            if row["gamma_over_Lambda"] == ratio and row["W_over_Lambda"] != "inf":
                xs.append(float(row["W_over_Lambda"]))
                ys.append(float(row["band_truncation_error"]))
        ax.plot(xs, ys, color=col, marker=mk, ms=4, lw=1.2, label=fr"$\gamma/\Lambda={ratio:g}$")
    # Reference slope (W/Lambda)^-3
    w_ref = np.array([4.0, 32.0])
    y_ref = 0.0002136 * (w_ref / 8.0) ** (-3) * 0.55
    ax.plot(w_ref, y_ref, color=GRAY, ls=":", lw=1.1, label=r"$\propto (\Lambda/W)^3$")
    ax.set(xscale="log", yscale="log", xticks=[4, 8, 16, 32],
           xlabel=r"Bandwidth ratio, $W/\Lambda$",
           ylabel=r"$\max_{t\leq 20}|P_W(t)-P_\infty(t)|$")
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    panel(ax, "a", "Band-truncation convergence to $W\\to\\infty$")
    ax.legend(loc="lower left", fontsize=7.2, ncol=2)

    # Panel (b): Channel vs excited-state 5% endpoints across couplings
    ax = axes[1]
    x_pos = np.arange(len(ratios))
    obs_e = [c["states"]["e"]["0.05"]["observed"] for c in tr["channel_certificates"]]
    cert_e = [c["states"]["e"]["0.05"]["certified_fine"] for c in tr["channel_certificates"]]
    obs_max = [c["states"]["max"]["0.05"]["observed"] for c in tr["channel_certificates"]]
    cert_max = [c["states"]["max"]["0.05"]["certified_fine"] for c in tr["channel_certificates"]]
    ax.plot(x_pos - 0.10, obs_e, "o", ms=5.5, color=BLUE, label=r"$|e\rangle$ observed")
    ax.plot(x_pos - 0.10, cert_e, "x", ms=6.5, mew=1.5, color=GREEN, label=r"$|e\rangle$ certified")
    ax.plot(x_pos + 0.10, obs_max, "s", ms=5.0, color=DARK, mfc="none", mew=1.3, label=r"$D_{\max}$ observed")
    ax.plot(x_pos + 0.10, cert_max, "+", ms=7.0, mew=1.5, color=ORANGE, label=r"$B_{\max}$ certified")
    ax.set(yscale="log", xticks=x_pos, xticklabels=["0.01", "0.04", "0.10", "0.20"],
           xlabel=r"Coupling, $\gamma/\Lambda$", ylabel="5% interval endpoint")
    panel(ax, "b", "Excited-state vs channel 5% endpoints")
    ax.legend(loc="lower left", fontsize=7.2, ncol=2)

    save_all(fig, "bandwidth_and_channel_checks")
    print("Saved new Supplementary Figure S5 (bandwidth_and_channel_checks)")


if __name__ == "__main__":
    plot_figure1_with_inset()
    plot_figure5_transferability()
    plot_figureS5_bandwidth_and_channel()
