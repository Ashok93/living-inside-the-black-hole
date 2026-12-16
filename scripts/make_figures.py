#!/usr/bin/env python
"""Figures 2-6 of 'Living Inside the Black Hole' (written to paper/figs/). One axis per figure, no dual axes.
Run (from the repository root):
    uv run python scripts/make_figures.py
Inputs (read as data):
  - published Planck 2018 VI (Table 2) and DESI DR2 (arXiv:2503.14738, Table 5) Omega_m values, as quoted in
    scripts/weight_vs_desi.py;
  - SPARC RAR points (Lelli et al. 2017, data/sparc/RAR.mrt);
  - a0(z)/a0(0) of the feeding parent from scripts/parent_feeding_time_check.py (DESI DR2 Table 5 w0wa fits; our law)."""
import sys
sys.dont_write_bytecode = True
import csv
import time
import warnings
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore", message="findfont")
T0 = time.time()
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FIGS = ROOT / "paper" / "figs"
FIGS.mkdir(exist_ok=True)
BLUE, ORANGE, AQUA, INK, INK2, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#d9d9d9"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Times", "STIXGeneral", "DejaVu Serif"],
                     "mathtext.fontset": "stix", "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 1.5, "pdf.fonttype": 42, "legend.frameon": False, "legend.fontsize": 8})
PRED = 2 / (3 * np.sqrt(3))
WB, WNU = 0.02237, 0.000645


def say(*a):
    print(*a, flush=True)


def ratio_from_om(om, s_om, h0):
    """Omega_c/Omega_DE from a flat fit's Omega_m (Planck omega_b, 0.06 eV neutrinos), error from Omega_m only."""
    h2 = (h0 / 100) ** 2
    ob, onu = WB / h2, WNU / h2
    r = (om - ob - onu) / (1 - om)
    dr = (1 - ob - onu) / (1 - om) ** 2 * s_om
    return r, dr


def fig_ratio():
    t = time.time()
    rows = [("Planck 2018 (TT,TE,EE+lowE+lensing)", 0.3153, 0.0073, 67.36, None),
            ("Planck 2018 + BAO", 0.3111, 0.0056, 67.66, (0.3784, 0.0099)),
            (r"DESI DR2 + CMB, $\Lambda$CDM", 0.3027, 0.0036, 68.17, None),
            (r"DESI DR2 + CMB, $w_0w_a$", 0.353, 0.021, 63.6, None),
            (r"DESI DR2 + CMB + Pantheon+, $w_0w_a$", 0.3114, 0.0057, 67.51, None),
            (r"DESI DR2 + CMB + Union3, $w_0w_a$", 0.3275, 0.0086, 65.91, None),
            (r"DESI DR2 + CMB + DESY5, $w_0w_a$", 0.3191, 0.0056, 66.74, None)]
    fig, ax = plt.subplots(figsize=(6.2, 3.0))
    say("fig_ratio: Omega_c/Omega_DE from each published fit (error propagated from Omega_m only):")
    for i, (name, om, s, h0, over) in enumerate(rows):
        r, dr = ratio_from_om(om, s, h0)
        if i == 0:                                  # the Planck row: Omega_c from omega_c and h
            oc, ol = 0.1200 / (h0 / 100) ** 2, 1 - om
            r = oc / ol
            dr = (s * oc / om) / ol + oc * s / ol**2
        if over is not None:
            r, dr = over
        y = len(rows) - 1 - i
        col = INK if i < 2 else BLUE
        ax.errorbar(r, y, xerr=dr, fmt="o", color=col, ms=4, capsize=2, lw=1.2)
        ax.text(0.525, y, name, va="center", ha="left", fontsize=7.5, color=col)
        say(f"   {name:42s}: {r:.4f} +- {dr:.4f}   pull of 0.3849: {(PRED - r) / dr:+.2f} sigma")
    ax.axvline(PRED, color=ORANGE, lw=1.6)
    ax.text(PRED + 0.002, len(rows) - 0.35, r"$2/(3\sqrt{3})=0.3849$", color=ORANGE, fontsize=8, ha="left")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0.33, 0.74)
    ax.set_ylim(-0.6, len(rows) - 0.1)
    ax.set_xlabel(r"dark matter / dark energy today, $\Omega_c/\Omega_{\rm DE}$")
    fig.savefig(FIGS / "fig_ratio.pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)
    say(f"   [fig_ratio {time.time() - t:.2f} s]")


def read_mrt(path):
    rows = []
    for line in open(path, encoding="utf-8", errors="replace"):
        parts = line.split()
        if len(parts) == 4:
            try:
                rows.append([float(p) for p in parts])
            except ValueError:
                pass
    return np.array(rows)


def law_nu(y, m=0.38):
    x = np.sqrt(y)
    e = np.exp(-m * x) / (1 + (1 - m) * x)
    return 1 / (1 - e)


def fig_rar():
    t = time.time()
    a0 = 1.4928e-10                                   # headline c^2 sqrt(Lambda)/2pi, Planck 2018
    # known case: deep limit and Newtonian limit of the law
    y = np.array([1e-6, 1e6])
    say(f"fig_rar: known cases nu(1e-6)*sqrt(1e-6) = {law_nu(y[0]) * np.sqrt(y[0]):.4f} (deep limit 1),"
        f" nu(1e6) = {law_nu(y[1]):.6f} (Newton 1)")
    dat = read_mrt(ROOT / "data" / "sparc" / "RAR.mrt")
    gb, go = dat[:, 0], dat[:, 2]
    res = go - np.log10(10**gb * law_nu(10**gb / a0))
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.scatter(gb, go, s=1.5, color=INK2, alpha=0.35, lw=0, rasterized=True, label=f"SPARC ({len(gb)} points)")
    xx = np.linspace(-12.6, -8.3, 400)
    g = 10**xx
    ax.plot(xx, np.log10(g * law_nu(g / a0)), color=BLUE, lw=2.0,
            label=r"echo law, $a_0=1.49\times10^{-10}$ m s$^{-2}$, $m=0.38$")
    ax.plot(xx, xx, color=INK, ls=(0, (1, 1.5)), lw=1.0, label="Newton")
    ax.plot(xx, 0.5 * (xx + np.log10(a0)), color=ORANGE, ls="--", lw=1.0, label=r"deep limit $\sqrt{a_0 g_{\rm bar}}$")
    ax.set_xlabel(r"$\log_{10} g_{\rm bar}$ [m s$^{-2}$]")
    ax.set_ylabel(r"$\log_{10} g_{\rm obs}$ [m s$^{-2}$]")
    ax.set_xlim(-12.6, -8.3)
    ax.set_ylim(-12.0, -8.3)
    ax.legend(loc="upper left")
    fig.savefig(FIGS / "fig_rar.pdf", bbox_inches="tight", dpi=300, metadata={"CreationDate": None})
    plt.close(fig)
    say(f"   {len(gb)} SPARC points; median residual {np.median(res):+.3f} dex (SPARC amplitude offset at the headline a0)"
        f"   [fig_rar {time.time() - t:.2f} s]")


def fig_clock():
    """Ratio sqrt(Lambda)/kappa_c (Bousso-Hawking normalised, cosmological horizon) against M/M_N."""
    t = time.time()
    mus = np.linspace(1e-6, 1 - 1e-6, 400)
    fac = []
    for mu in mus:
        mm = mu / 3.0
        rr = np.roots([-1 / 3, 0, 1, -2 * mm])
        rr = np.sort(rr[np.isreal(rr)].real)
        rc = rr[rr > 0][1]
        rg = (3 * mm) ** (1 / 3)
        fg = 1 - 2 * mm / rg - rg**2 / 3
        fac.append(2 * np.sqrt(fg) / abs(2 * mm / rc**2 - 2 * rc / 3))
    fac = np.array(fac)
    say(f"fig_clock: known cases sqrt(Lambda)/kappa_c = {fac[0]:.4f} (empty, sqrt3 = 1.7321), {np.interp(0.5, mus, fac):.4f} (half, 1.3835),"
        f" {fac[-1]:.4f} (largest, 1)")
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    ax.plot(mus, fac, color=BLUE, lw=2.0)
    ax.axhline(np.sqrt(3), color=INK2, ls="--", lw=1.0)
    ax.axhline(1.0, color=ORANGE, ls="--", lw=1.0)
    ax.text(0.02, np.sqrt(3) + 0.02, r"empty de Sitter: $\sqrt{3}$ ($a_0=c^2(\Lambda/3)^{1/2}/2\pi$)", fontsize=7.5, color=INK2)
    ax.text(0.02, 1.02, r"largest hole: 1 ($a_0=c^2\Lambda^{1/2}/2\pi$)", fontsize=7.5, color=ORANGE)
    ax.set_xlabel(r"hole mass / largest mass, $M/M_N$")
    ax.set_ylabel(r"$\sqrt{\Lambda}/\kappa_{\rm BH}$ (cosmological horizon)")
    ax.set_xlim(0, 1)
    ax.set_ylim(0.9, 1.85)
    fig.savefig(FIGS / "fig_clock.pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)
    say(f"   [fig_clock {time.time() - t:.2f} s]")


def fig_a0history():
    """a0(z)/a0(0) of the feeding parent (P2: dark energy is its feeding rate; P1: full size now), read through its own horizon's
    warmth, for our dark-energy law, constant Lambda and the DESI DR2 w0wa fits; MUSE band on its own scale; RC41 best-fit ratios."""
    import importlib.util
    t = time.time()
    spec = importlib.util.spec_from_file_location("pft", HERE / "parent_feeding_time_check.py")
    pft = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pft)
    feeds = {lab: pft.Feeding(mod) for lab, mod in pft.MODELS}
    zz = np.linspace(0, 3, 121)
    curves = {lab: np.array([f.R(z) for z in zz]) for lab, f in feeds.items()}
    zm = np.linspace(0.33, 1.44, 60)
    corners = np.array([[pft.muse(z, a, b) / a for z in zm] for a, b in pft.MUSE_CORNERS])
    ours = pft.MODELS[0][0]
    say(f"fig_a0history: feeding parent, our law a0(1)/a0(0) = {np.interp(1, zz, curves[ours]):.3f},"
        f" a0(2)/a0(0) = {np.interp(2, zz, curves[ours]):.3f}; MUSE band on its own scale (each corner divided by its own a0(0))")
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    ax.fill_between(zm, corners.min(0), corners.max(0), color=ORANGE, alpha=0.30, lw=0,
                    label=r"MUSE-DARK III linear fit (95%), on its own scale $a_0(z)/a_0(0)$")
    style = {pft.MODELS[0][0]: (BLUE, "-", 2.2, r"feeding parent, our dark-energy law"),
             pft.MODELS[1][0]: (INK, ":", 1.4, r"feeding parent, constant $\Lambda$"),
             pft.MODELS[2][0]: (AQUA, "--", 1.2, r"feeding parent, DESI+CMB+Pantheon+"),
             pft.MODELS[3][0]: (AQUA, "-.", 1.2, r"feeding parent, DESI+CMB+DESY5"),
             pft.MODELS[4][0]: (AQUA, (0, (5, 1.5, 1, 1.5, 1, 1.5)), 1.2, r"feeding parent, DESI+CMB+Union3")}
    for lab, (col, ls, lw, txt) in style.items():
        ax.plot(zz, curves[lab], color=col, ls=ls, lw=lw, label=txt)
    for (lo, hi, val) in ((0.6, 1.2, 0.86), (1.2, 2.5, 0.54)):
        ax.errorbar(0.5 * (lo + hi), val, xerr=0.5 * (hi - lo), fmt="s", mfc="white", mec=INK2, ecolor=INK2, ms=4, lw=0.8)
    ax.plot([], [], "s", mfc="white", mec=INK2, ms=4, label="RC41 best-fit ratios")
    from matplotlib.ticker import NullFormatter, NullLocator
    ax.set_yscale("log")
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_yticks([0.5, 1, 2, 3, 5, 10, 20])
    ax.set_yticklabels(["0.5", "1", "2", "3", "5", "10", "20"])
    ax.set_xlim(0, 3)
    ax.set_ylim(0.4, 22)
    ax.set_xlabel("redshift $z$")
    ax.set_ylabel(r"$a_0(z)/a_0(0)$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=6.8)
    fig.savefig(FIGS / "fig_a0history.pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)
    say(f"   [fig_a0history {time.time() - t:.2f} s]")


def main():
    fig_ratio()
    fig_rar()
    fig_clock()
    fig_a0history()
    say(f"total time {time.time() - T0:.2f} s")


if __name__ == "__main__":
    main()
