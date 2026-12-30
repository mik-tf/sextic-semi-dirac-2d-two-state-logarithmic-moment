#!/usr/bin/env python3
"""Generate companion introduction figure for sextic-semi-dirac-2d-two-state-logarithmic-moment."""
import math
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PAPER_DIR = HERE.parent.parent
sys.path.insert(0, str(PAPER_DIR / "code"))
import verify as vmod  # noqa: E402


def main():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10,
        "axes.labelsize": 10.5,
        "axes.titlesize": 10.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
    })

    kx, wkx = vmod.make_split_gl(1e-7, 1.0, 20.0, n_per_dec=3, order=8)
    ky, wky = vmod.make_split_gl(1e-10, 1.0, 15.0, n_per_dec=3, order=8)
    g0 = vmod.eval_gaussian_bs(0.0, D=1.0, kx=kx, wkx=wkx, ky=ky, wky=wky)
    A, C = g0["A"], g0["C"]
    b0_ex, b1_ex = g0["b0_exact"], g0["b1_exact"]
    BW_flat = g0["BW_flat"]
    K_norm2 = g0["K_norm2"]
    KX, KY = g0["KX"], g0["KY"]

    def top_two(eps):
        E = 1.0 - eps
        s = 2.0 * eps - eps**2
        denom = (K_norm2 + s).ravel()
        K00 = BW_flat.conj() @ (((1.0 + E) / denom)[:, None] * BW_flat.T)
        K11 = BW_flat.conj() @ (((-1.0 + E) / denom)[:, None] * BW_flat.T)
        K01 = BW_flat.conj() @ (((KX**3 - 1j * KY).ravel() / denom)[:, None] * BW_flat.T)
        Kf = np.block([[K00, K01], [K01.conj().T, K11]])
        ev = np.linalg.eigvalsh(0.5 * (Kf + Kf.conj().T))[::-1]
        return float(ev[0]), float(ev[1])

    eps1_pts = np.array([1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1])
    v1_pts = np.array([1.0 / top_two(float(e))[0] for e in eps1_pts])

    eps2_pts = np.array([1e-12, 3e-11, 1e-9, 3e-8, 1e-6, 3e-5])
    v2_pts = np.array([1.0 / top_two(float(e))[1] for e in eps2_pts])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.3), dpi=150)
    fig.subplots_adjust(wspace=0.28, bottom=0.15, top=0.89, left=0.075, right=0.98)

    # Panel (a): Ultra-flat sextic-linear band edge and two gap states
    k = np.linspace(-1.28, 1.28, 400)
    ep_x = np.sqrt(1.0 + k**6)
    em_x = -ep_x
    ep_y = np.sqrt(1.0 + k**2)
    em_y = -ep_y

    ax1.axhspan(-1.0, 1.0, color="#64748b", alpha=0.11)
    ax1.axhspan(-1.0, 0.0, color="#ef4444", alpha=0.09)
    ax1.axhline(1.0, color="#334155", lw=1.0, ls=":")
    ax1.axhline(-1.0, color="#334155", lw=1.0, ls=":")
    ax1.axhline(0.0, color="#94a3b8", lw=0.8, ls="-.")
    ax1.plot(k, ep_y, color="#0f766e", lw=1.6, ls="--", label=r"Linear axis ($k_x=0$): $\pm\sqrt{D^2+k_y^2}$")
    ax1.plot(k, em_y, color="#0f766e", lw=1.6, ls="--")
    ax1.plot(k, ep_x, color="#1d4ed8", lw=2.0, label=r"Sextic axis ($k_y=0$): $\pm\sqrt{D^2+k_x^6}$")
    ax1.plot(k, em_x, color="#1d4ed8", lw=2.0)
    ax1.axhline(0.68, color="#d97706", lw=2.0, label=r"Ground state $E_1(v)$ (cubic $\varepsilon_1$)")
    ax1.axhline(0.92, color="#b91c1c", lw=1.9, ls="-.", label=r"Excited state $E_2(v)$ (exponential $\varepsilon_2$)")
    ax1.text(0.0, -0.52, "Lower gap $(-D, 0]$\n(no weak-coupling states)", ha="center", va="center", color="#991b1b", fontsize=8.6)
    ax1.set_xlim(-1.28, 1.28)
    ax1.set_ylim(-2.2, 3.0)
    ax1.set_xlabel(r"Momentum coordinate $k_x$ or $k_y$")
    ax1.set_ylabel(r"Energy $E / D$")
    ax1.set_title("(a) Sextic-linear band edge & two gap states")
    ax1.legend(loc="upper center", frameon=True, framealpha=0.95, fontsize=7.6)

    # Panel (b): Two binding energy scales vs coupling v
    v_s1 = np.linspace(float(v1_pts[0]), float(v1_pts[-1]), 160)
    v_s1c = np.linspace(float(v1_pts[0]), 0.14, 80)
    v_s2 = np.linspace(float(v2_pts[0]) * 0.95, float(v2_pts[-1]) * 1.05, 120)
    ax2.loglog(v_s1, (A * v_s1) ** 3, "--", color="#64748b", lw=1.4, label=r"Leading cubic $A^3 v^3$")
    ax2.loglog(v_s1c, (A * v_s1c) ** 3 * (1.0 - 9.0 * C * v_s1c * np.log(1.0 / (A * v_s1c)) + 3.0 * b0_ex * v_s1c),
               "-", color="#1d4ed8", lw=1.8, label=r"Two-channel ground law")
    ax2.loglog(v1_pts, eps1_pts, "o", color="#1d4ed8", ms=5.0, label=r"Ground $\varepsilon_1(v)$")
    ax2.loglog(v_s2, np.exp(b1_ex / C) * np.exp(-1.0 / (C * v_s2)), "-", color="#b91c1c", lw=1.8, label=r"Exponential law $e^{b_1/C}e^{-1/(Cv)}$")
    ax2.loglog(v2_pts, eps2_pts, "s", color="#b91c1c", ms=5.0, label=r"Excited $\varepsilon_2(v)$")
    ax2.set_xlim(0.018, 1.05)
    ax2.set_ylim(1e-13, 0.5)
    ax2.set_xlabel(r"Attractive coupling $v$")
    ax2.set_ylabel(r"Binding energy $\varepsilon_j(v) = D - E_j(v)$")
    ax2.set_title(r"(b) Two-state cubic and exponential scales")
    ax2.grid(which="both", alpha=0.22, ls=":")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=7.5)

    fig.savefig(HERE / "fig1_sextic_dichotomy.pdf")
    fig.savefig(HERE / "fig1_sextic_dichotomy.png", dpi=180)
    plt.close(fig)
    print("Generated intro/figures/fig1_sextic_dichotomy.")


if __name__ == "__main__":
    main()
