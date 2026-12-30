#!/usr/bin/env python3
"""Generate publication figures for sextic-semi-dirac-2d-two-state-logarithmic-moment."""
import math
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
CODE_DIR = HERE.parent / "code"
sys.path.insert(0, str(CODE_DIR))
import verify as vmod  # noqa: E402


def main():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10,
        "axes.labelsize": 10.5,
        "axes.titlesize": 10.5,
        "legend.fontsize": 8.4,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
    })

    # Dense quadrature for exact closed-form b0, b1 constants (matches verify.py)
    kx_d, wkx_d = vmod.make_split_gl(1e-8, 1.0, 30.0, n_per_dec=5, order=10)
    ky_d, wky_d = vmod.make_split_gl(1e-12, 1.0, 20.0, n_per_dec=5, order=10)
    gd = vmod.eval_gaussian_bs(0.0, D=1.0, kx=kx_d, wkx=wkx_d, ky=ky_d, wky=wky_d)
    asym_d = vmod.check_asymmetric_bs(kx_d, wkx_d, ky_d, wky_d, D=1.0)

    # Fast quadrature grid for dense epsilon sweep
    kx, wkx = vmod.make_split_gl(1e-7, 1.0, 20.0, n_per_dec=3, order=8)
    ky, wky = vmod.make_split_gl(1e-10, 1.0, 15.0, n_per_dec=3, order=8)
    g0 = vmod.eval_gaussian_bs(0.0, D=1.0, kx=kx, wkx=wkx, ky=ky, wky=wky)
    g3 = vmod.eval_gaussian_bs(3.0, D=1.0, kx=kx, wkx=wkx, ky=ky, wky=wky)

    # Build asymmetric basis matrices on fast grid for dense epsilon curve
    xg = np.linspace(-8.0, 7.0, 241)
    yg = np.linspace(-6.0, 6.0, 181)
    wxg = np.ones_like(xg) * (xg[1] - xg[0])
    wxg[0] *= 0.5
    wxg[-1] *= 0.5
    wyg = np.ones_like(yg) * (yg[1] - yg[0])
    wyg[0] *= 0.5
    wyg[-1] *= 0.5
    XG, YG = np.meshgrid(xg, yg, indexing="ij")
    WXY = np.outer(wxg, wyg)
    Uvals = np.exp(-(XG - 1.0) ** 2 - YG**2) + 0.6 * np.exp(-(XG + 2.2) ** 2 - 1.5 * (YG - 0.5) ** 2)
    M_a, m_a, S_a, A_a, C_a = asym_d["M"], asym_d["m"], asym_d["S"], asym_d["A"], asym_d["C"]
    b0_a_ex, b1_a_ex = asym_d["b0_exact"], asym_d["b1_exact"]
    Wroot = np.sqrt(Uvals)
    e1_vec = (Wroot / math.sqrt(M_a)).ravel()
    e2_vec = ((XG - m_a) * Wroot / math.sqrt(S_a)).ravel()
    basis_2d = [e1_vec, e2_vec]
    for cx, cy, sx, sy in [(1.0, 0.0, 1.0, 1.0), (-2.2, 0.5, 1.0, 1.0 / math.sqrt(1.5))]:
        for mx in range(4):
            for my in range(3):
                if mx + my <= 3:
                    cx_p = np.zeros(mx + 1); cx_p[mx] = 1.0
                    cy_p = np.zeros(my + 1); cy_p[my] = 1.0
                    px = np.polynomial.hermite.hermval((xg - cx) / sx, cx_p) * np.exp(-0.5 * ((xg - cx) / sx) ** 2)
                    py = np.polynomial.hermite.hermval((yg - cy) / sy, cy_p) * np.exp(-0.5 * ((yg - cy) / sy) ** 2)
                    basis_2d.append(np.outer(px, py).ravel())
    Phi_list = []
    wflat = WXY.ravel()
    for row in basis_2d:
        v = row.copy()
        for q in Phi_list:
            v = v - np.sum(v * q * wflat) * q
        nrm = math.sqrt(float(np.sum(v * v * wflat)))
        if nrm > 1e-8:
            Phi_list.append(v / nrm)
    Phi = np.array(Phi_list)
    Kdim = Phi.shape[0]
    WPhi = (Phi * Wroot.ravel()[None, :]).reshape(Kdim, len(xg), len(yg))
    KX_f, KY_f = np.meshgrid(kx, ky, indexing="ij")
    WK_f = np.outer(wkx, wky)
    K_norm2_f = KX_f**6 + KY_f**2
    Ex_f = np.exp(-1j * np.outer(xg, kx))
    Ey_f = np.exp(-1j * np.outer(yg, ky))
    BW_a = np.matmul((Ex_f * wxg[:, None]).T[None, :, :], WPhi @ (Ey_f * wyg[:, None])) / (2.0 * math.pi)
    BW_a_flat = (BW_a * np.sqrt(WK_f)[None, :, :]).reshape(Kdim, -1)

    # Extra epsilon points for smooth plateau curves
    eps_grid = np.array([1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 1e-9, 1e-10])
    A, C = gd["A"], gd["C"]
    b0_ex, b1_ex = gd["b0_exact"], gd["b1_exact"]
    BW_flat = g0["BW_flat"]
    K_norm2 = g0["K_norm2"]
    KX, KY = g0["KX"], g0["KY"]

    b0_est, b1_est, mu3_est = [], [], []
    b0_a_est, b1_a_est, mu3_a_est = [], [], []
    for eps in eps_grid:
        e = float(eps)
        E = 1.0 - e
        s = 2.0 * e - e**2
        denom = (K_norm2 + s).ravel()
        K00 = BW_flat.conj() @ (((1.0 + E) / denom)[:, None] * BW_flat.T)
        K11 = BW_flat.conj() @ (((-1.0 + E) / denom)[:, None] * BW_flat.T)
        K01 = BW_flat.conj() @ (((KX**3 - 1j * KY).ravel() / denom)[:, None] * BW_flat.T)
        Kf = np.block([[K00, K01], [K01.conj().T, K11]])
        ev = np.linalg.eigvalsh(0.5 * (Kf + Kf.conj().T))[::-1]
        Lg = math.log(1.0 / e)
        b0_est.append(float(ev[0]) - A * (e ** (-1.0 / 3.0)) + C * Lg)
        b1_est.append(float(ev[1]) - C * Lg)
        mu3_est.append(float(ev[2]))

        denom_a = (K_norm2_f + s).ravel()
        K00_a = BW_a_flat.conj() @ (((1.0 + E) / denom_a)[:, None] * BW_a_flat.T)
        K11_a = BW_a_flat.conj() @ (((-1.0 + E) / denom_a)[:, None] * BW_a_flat.T)
        K01_a = BW_a_flat.conj() @ (((KX_f**3 - 1j * KY_f).ravel() / denom_a)[:, None] * BW_a_flat.T)
        Kf_a = np.block([[K00_a, K01_a], [K01_a.conj().T, K11_a]])
        ev_a = np.linalg.eigvalsh(0.5 * (Kf_a + Kf_a.conj().T))[::-1]
        b0_a_est.append(float(ev_a[0]) - A_a * (e ** (-1.0 / 3.0)) + C_a * Lg)
        b1_a_est.append(float(ev_a[1]) - C_a * Lg)
        mu3_a_est.append(float(ev_a[2]))

    b0_est = np.array(b0_est)
    b1_est = np.array(b1_est)
    mu3_est = np.array(mu3_est)
    b0_a_est = np.array(b0_a_est)
    b1_a_est = np.array(b1_a_est)
    mu3_a_est = np.array(mu3_a_est)

    # Shifted Gaussian markers (exact translation invariance)
    eps_shift = np.array([r[0] for r in g3["rows"]])
    b0_shift = np.array([r[4] for r in g3["rows"]])
    b1_shift = np.array([r[5] for r in g3["rows"]])

    # Figure 1: Three-panel Birman-Schwinger asymptotics and weak-coupling scaling
    fig, (ax1, ax1b, ax2) = plt.subplots(1, 3, figsize=(13.6, 4.25), dpi=150)
    fig.subplots_adjust(wspace=0.30, bottom=0.15, top=0.88, left=0.055, right=0.985)

    Lg_grid = np.log10(1.0 / eps_grid)
    Lg_shift = np.log10(1.0 / eps_shift)
    ax1.axhline(b0_ex, color="#1d4ed8", ls="--", lw=1.2, label=rf"Exact $b_0 = {b0_ex:.4f}$")
    ax1.axhline(b1_ex, color="#b91c1c", ls="--", lw=1.2, label=rf"Exact $b_1 = {b1_ex:.4f}$")
    ax1.plot(Lg_grid, b0_est, "-", color="#1d4ed8", lw=1.7, label=r"$\mu_1 - A\varepsilon^{-1/3} + C\log(1/\varepsilon)$")
    ax1.plot(Lg_shift, b0_shift, "o", color="#1d4ed8", ms=4.5, mfc="white", mew=1.3, label=r"Shifted ($x_0=3$) $\mu_1$ res.")
    ax1.plot(Lg_grid, b1_est, "-", color="#b91c1c", lw=1.7, label=r"$\mu_2 - C\log(1/\varepsilon)$")
    ax1.plot(Lg_shift, b1_shift, "s", color="#b91c1c", ms=4.3, mfc="white", mew=1.3, label=r"Shifted ($x_0=3$) $\mu_2$ res.")
    ax1.plot(Lg_grid, mu3_est, ":", color="#0f766e", lw=1.8, label=r"Bounded $\mu_3(\varepsilon)$")
    ax1.set_xlim(4.0, 10.0)
    ax1.set_ylim(-1.25, 0.72)
    ax1.set_xlabel(r"Edge scale $\log_{10}(1/\varepsilon)$")
    ax1.set_ylabel("Residual / eigenvalue")
    ax1.set_title("(a) Centered vs shifted Gaussian")
    ax1.grid(alpha=0.22, ls=":")
    ax1.legend(loc="center left", bbox_to_anchor=(0.02, 0.37), ncol=1, frameon=True, framealpha=0.94, fontsize=6.6)

    ax1b.axhline(b0_a_ex, color="#1d4ed8", ls="--", lw=1.2, label=rf"Exact $b_0 = {b0_a_ex:.4f}$")
    ax1b.axhline(b1_a_ex, color="#b91c1c", ls="--", lw=1.2, label=rf"Exact $b_1 = {b1_a_ex:.4f}$")
    ax1b.plot(Lg_grid, b0_a_est, "-", color="#1d4ed8", lw=1.7, label=r"$\mu_1 - A\varepsilon^{-1/3} + C\log(1/\varepsilon)$")
    ax1b.plot(Lg_grid, b1_a_est, "-", color="#b91c1c", lw=1.7, label=r"$\mu_2 - C\log(1/\varepsilon)$")
    ax1b.plot(Lg_grid, mu3_a_est, ":", color="#0f766e", lw=1.8, label=r"Bounded $\mu_3(\varepsilon)$")
    ax1b.set_xlim(4.0, 10.0)
    ax1b.set_ylim(-2.45, 0.95)
    ax1b.set_xlabel(r"Edge scale $\log_{10}(1/\varepsilon)$")
    ax1b.set_ylabel("Residual / eigenvalue")
    ax1b.set_title(r"(b) Asymmetric two-bump $U_{\mathrm{asym}}$")
    ax1b.grid(alpha=0.22, ls=":")
    ax1b.legend(loc="center right", bbox_to_anchor=(0.98, 0.50), frameon=True, framealpha=0.94, fontsize=6.8)

    # Panel (b): Ground state eps_1(v) vs excited state eps_2(v) directly from v_j(eps) = 1 / mu_j(eps)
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

    v_s1 = np.linspace(float(v1_pts[0]), float(v1_pts[-1]), 160)
    eps1_lead = (A * v_s1) ** 3
    v_s1c = np.linspace(float(v1_pts[0]), 0.14, 80)
    eps1_corr = (A * v_s1c) ** 3 * (1.0 - 9.0 * C * v_s1c * np.log(1.0 / (A * v_s1c)) + 3.0 * b0_ex * v_s1c)
    v_s2 = np.linspace(float(v2_pts[0]) * 0.95, float(v2_pts[-1]) * 1.05, 120)
    eps2_asymp = np.exp(b1_ex / C) * np.exp(-1.0 / (C * v_s2))

    ax2.loglog(v_s1, eps1_lead, "--", color="#64748b", lw=1.4, label=r"Leading ground law $A^3 v^3$")
    ax2.loglog(v_s1c, eps1_corr, "-", color="#1d4ed8", lw=1.8, label=r"Ground law $A^3 v^3(1 - 9Cv\log\frac{1}{Av} + 3b_0 v)$")
    ax2.loglog(v1_pts, eps1_pts, "o", color="#1d4ed8", ms=4.8, label=r"Numerical $\varepsilon_1(v)$")
    ax2.loglog(v_s2, eps2_asymp, "-", color="#b91c1c", lw=1.8, label=r"Excited law $e^{b_1/C}e^{-1/(Cv)}$")
    ax2.loglog(v2_pts, eps2_pts, "s", color="#b91c1c", ms=4.8, label=r"Numerical $\varepsilon_2(v)$")
    ax2.set_xlim(0.018, 1.05)
    ax2.set_ylim(1e-13, 0.5)
    ax2.set_xlabel(r"Attractive coupling $v$")
    ax2.set_ylabel(r"Binding energy $\varepsilon_j(v) = D - E_j(v)$")
    ax2.set_title("(c) Cubic ground vs exponential binding")
    ax2.grid(which="both", alpha=0.22, ls=":")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=6.6)

    fig.savefig(HERE / "fig1_bs_asymptotics.pdf")
    fig.savefig(HERE / "fig1_bs_asymptotics.png", dpi=180)
    plt.close(fig)

    # Figure 2: Counterexample KMS spectral floor & sharp moment exponent p = 1
    fig2, (ax3, ax4) = plt.subplots(1, 2, figsize=(10.8, 4.2), dpi=150)
    fig2.subplots_adjust(wspace=0.28, bottom=0.15, top=0.89, left=0.075, right=0.98)

    Ns = np.arange(2, 25)
    min_eigs = []
    for N in Ns:
        idx = np.arange(1, N + 1)
        M_mat = np.array([[4.0 ** (-abs(i - j)) for j in idx] for i in idx])
        min_eigs.append(float(np.min(np.linalg.eigvalsh(M_mat))))
    min_eigs = np.array(min_eigs)

    ax3.axhspan(0.0, 1.0 / 3.0, color="#ef4444", alpha=0.10)
    ax3.axhline(1.0 / 3.0, color="#b91c1c", ls="--", lw=1.6, label=r"Proven uniform floor $1/3$")
    ax3.axhline(0.6, color="#64748b", ls=":", lw=1.3, label=r"Toeplitz symbol infimum $3/5$")
    ax3.plot(Ns, min_eigs, "o-", color="#1d4ed8", lw=1.8, ms=4.5, label=r"$\lambda_{\min}([4^{-|i-j|}]_{i,j=1}^N)$")
    ax3.set_xlim(2, 24)
    ax3.set_ylim(0.15, 0.85)
    ax3.set_xlabel(r"Consecutive block dimension $N$")
    ax3.set_ylabel(r"Minimum Gram eigenvalue")
    ax3.set_title("(a) Kac-Murdock-Szego block spectral floor")
    ax3.grid(alpha=0.22, ls=":")
    ax3.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.2)

    Js = np.arange(1, 26)
    colors = ["#0f766e", "#1d4ed8", "#7c3aed", "#b91c1c"]
    for p_val, col in zip([0.70, 0.90, 0.99, 1.00], colors):
        terms = np.array([j * (16.0 ** (j * (p_val - 1.0))) for j in Js])
        psums = np.cumsum(terms)
        lbl = rf"$p = {p_val:.2f}$ (diverges)" if p_val == 1.0 else rf"$p = {p_val:.2f}$ (finite)"
        ls = "--" if p_val == 1.0 else "-"
        ax4.semilogy(Js, psums, ls=ls, color=col, lw=1.8, label=lbl)
    ax4.set_xlim(1, 25)
    ax4.set_ylim(0.35, 1e3)
    ax4.set_xlabel(r"Pair truncation index $J$")
    ax4.set_ylabel(r"Partial moment sum $\sum_{j=1}^J j\,T_j^{\,p-1}$")
    ax4.set_title(r"(b) Sharpness at logarithmic exponent $p = 1$")
    ax4.grid(which="both", alpha=0.22, ls=":")
    ax4.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=8.2)

    fig2.savefig(HERE / "fig2_kms_counterexample.pdf")
    fig2.savefig(HERE / "fig2_kms_counterexample.png", dpi=180)
    plt.close(fig2)
    print("Generated fig1_bs_asymptotics and fig2_kms_counterexample.")


if __name__ == "__main__":
    main()
