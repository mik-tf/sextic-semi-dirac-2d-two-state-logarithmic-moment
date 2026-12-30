#!/usr/bin/env python3
"""Independent analytic-FT crosscheck for the sextic-linear semi-Dirac operator.

Bypasses the 2D Hermite-basis FFT discretization and verifies:
  1. 35-digit mpmath analytic u-integration (erfc/erfcx split) for Gaussian b0 and b1.
  2. Double-precision Cartesian split Gauss-Legendre analytic Fourier transform for asymmetric two-bump U_asym b0 and b1.
  3. 35-digit mpmath cubic-plus-log inversion root matching via mp.findroot at v = 0.01.
  4. Uniform 1/3 eigenvalue lower bound on the Kac-Murdock-Szego matrix 4^{-|i-j|} for N in (4, 8, 16, 24).
"""
import mpmath as mp
import numpy as np


def _gauss_erfcx_u_int(t):
    """Evaluate (t^3 / pi) * int_R exp(-u^2/2)/(t^6+u^2) du safely at all t > 0."""
    t3 = t**3
    if t <= 2:
        return mp.exp(-(t**2) / 2) * mp.exp((t**6) / 2) * mp.erfc(t3 / mp.sqrt(2))
    iu = 2 * mp.exp(-(t**2) / 2) * mp.quad(lambda u: mp.exp(-(u**2) / 2) / (t**6 + u**2), [0, 14])
    return iu * t3 / mp.pi


def check_gaussian_mpmath():
    mp.mp.dps = 35
    D = mp.mpf(1)
    M = mp.pi
    S = mp.pi / 2
    C = D * S / (6 * mp.pi)

    def b0_t(t):
        t = mp.mpf(t)
        corr = _gauss_erfcx_u_int(t)
        sub = mp.mpf(1) - (mp.mpf("0.5") * t**2 if t < 1 else 0)
        return 2 * (mp.pi**3) * (corr - sub) / (t**3)

    def b1_t(t):
        t = mp.mpf(t)
        corr = _gauss_erfcx_u_int(t)
        sub = mp.mpf(1) if t < 1 else 0
        return 2 * (mp.pi**3 / 4) * (t**2) * (corr - sub) / (t**3)

    b0 = -C * mp.log(2 / D) + (2 * D / M) * mp.quad(b0_t, [0, mp.mpf("1e-3"), mp.mpf("1e-1"), 1, 2, 10, mp.inf]) / (4 * mp.pi**2)
    b1 = C * mp.log(2 / D) + (2 * D / S) * mp.quad(b1_t, [0, mp.mpf("1e-3"), mp.mpf("1e-1"), 1, 2, 10, mp.inf]) / (4 * mp.pi**2)
    assert abs(float(b0) - (-1.05404037867)) < 1e-8
    assert abs(float(b1) - (-0.08905629865)) < 1e-8
    print(f"Crosscheck Gaussian (mp35 analytic u): b0={mp.nstr(b0, 10)}, b1={mp.nstr(b1, 10)}")
    return b0, b1


def check_asymmetric_analytic_ft():
    mp.mp.dps = 30
    M1 = mp.pi
    M2 = mp.mpf("0.6") * mp.pi / mp.sqrt(mp.mpf("1.5"))
    M = M1 + M2
    m = (M1 * 1 + M2 * mp.mpf("-2.2")) / M
    z1 = 1 - m
    z2 = mp.mpf("-2.2") - m
    y2 = mp.mpf("0.5")
    S = M1 * (mp.mpf("0.5") + z1**2) + M2 * (mp.mpf("0.5") + z2**2)
    C = S / (6 * mp.pi)

    # Split Gauss-Legendre in (t, u) using exact analytic FT of U_asym (no 2D grid FFT)
    gx_p, gw_p = np.polynomial.legendre.leggauss(12)
    M1f, M2f, Mf, mf, z1f, z2f, y2f, Sf, Cf = map(float, (M1, M2, M, m, z1, z2, y2, S, C))

    def map_gl(lo, hi):
        return 0.5 * (lo + hi) + 0.5 * (hi - lo) * gx_p, 0.5 * (hi - lo) * gw_p

    def split_axis(a_min, mid_pt, a_max, n_per=6):
        n1 = max(2, int(np.ceil(np.log10(mid_pt / a_min) * n_per)) + 1)
        n2 = max(2, int(np.ceil(np.log10(a_max / mid_pt) * n_per)) + 1)
        edges = [0.0] + list(np.geomspace(a_min, mid_pt, n1)) + list(np.geomspace(mid_pt, a_max, n2))[1:]
        ps, ws = zip(*[map_gl(a, b) for a, b in zip(edges[:-1], edges[1:])])
        return np.concatenate(ps), np.concatenate(ws)

    tp_lt, wtp_lt = split_axis(1e-7, 1e-2, 1.0, n_per=6)
    tp_ge, wtp_ge = split_axis(1.0, 4.0, 20.0, n_per=5)
    # split_axis starts at 0.0, so filter tp_ge >= 1.0 strictly:
    edges_ge = np.geomspace(1.0, 20.0, 12)
    tp_ge = np.concatenate([map_gl(a, b)[0] for a, b in zip(edges_ge[:-1], edges_ge[1:])])
    wtp_ge = np.concatenate([map_gl(a, b)[1] for a, b in zip(edges_ge[:-1], edges_ge[1:])])
    U_cut = 20.0
    up, wu = split_axis(1e-12, 1e-2, U_cut, n_per=6)

    def eval_pair(T, U):
        d1 = np.expm1(-0.25 * (T**2 + U**2)) * np.exp(-1j * T * z1f) + (-2 * np.sin(0.5 * T * z1f) ** 2 - 1j * np.sin(T * z1f))
        d2 = np.expm1(-0.25 * T**2 - (1.0 / 6.0) * U**2) * np.exp(-1j * (T * z2f + U * y2f)) + (-2 * np.sin(0.5 * (T * z2f + U * y2f)) ** 2 - 1j * np.sin(T * z2f + U * y2f))
        Delta = M1f * d1 + M2f * d2
        tz1 = T * z1f
        tz2 = T * z2f
        csub1 = np.where(np.abs(tz1) < 1e-3, (1.0 / 24.0) * tz1**4 - (1.0 / 720.0) * tz1**6, -2 * np.sin(0.5 * tz1) ** 2 + 0.5 * tz1**2)
        csub2 = np.where(np.abs(tz2) < 1e-3, (1.0 / 24.0) * tz2**4 - (1.0 / 720.0) * tz2**6, -2 * np.sin(0.5 * tz2) ** 2 + 0.5 * tz2**2)
        dEy1 = -2 * np.sin(0.0 * U) ** 2
        rt1 = np.real(np.expm1(-0.25 * (T**2 + U**2)) * np.exp(-1j * tz1)) + 0.5 * T**2 * 0.5 + csub1
        ey2 = -2 * np.sin(0.5 * (U * y2f)) ** 2 - 1j * np.sin(U * y2f)
        # Re(exp(-0.25*T^2 - U^2/6)*e^{-i T z2}*ey2 + (exp(-0.25*T^2 - U^2/6) - 1)*e^{-i T z2} + csub2) + 0.25*T^2
        rt2 = np.real(np.exp(-0.25 * T**2 - (1.0 / 6.0) * U**2 - 1j * tz2) * ey2 + np.expm1(-0.25 * T**2 - (1.0 / 6.0) * U**2) * np.exp(-1j * tz2)) + 0.5 * T**2 * 0.5 + csub2
        num_b0 = 2.0 * Mf * (M1f * rt1 + M2f * rt2) + np.abs(Delta) ** 2
        # R_zU = (z1 - 0.5j T) U1 + (z2 - 0.5j T) U2 + i T S (cancellation-free!)
        # Note int z_k U_k = M_k z_k, and (z_k - 0.5j T) e^{-a T^2 - b U^2} e^{-i(T z_k + U y_k)} - z_k + i T (0.5 + z_k^2)
        sz1 = np.where(np.abs(tz1) < 1e-3, -(1.0 / 6.0) * tz1**3 + (1.0 / 120.0) * tz1**5, np.sin(tz1) - tz1)
        sz2 = np.where(np.abs(tz2) < 1e-3, -(1.0 / 6.0) * tz2**3 + (1.0 / 120.0) * tz2**5, np.sin(tz2) - tz2)
        # Simpler: R_zU_k / M_k = z_k*(d_k + i T z_k) - 0.5j T * d_k; check z_k*(e^{-...} - 1 + i T z_k) - 0.5j T *(e^{-...} - 1)
        rzu1 = z1f * (np.expm1(-0.25 * (T**2 + U**2)) * np.exp(-1j * tz1) - 2 * np.sin(0.5 * tz1) ** 2 - 1j * sz1) - 0.5j * T * d1
        d2_no_tz = np.exp(-0.25 * T**2 - (1.0 / 6.0) * U**2 - 1j * tz2) * ey2 + np.expm1(-0.25 * T**2 - (1.0 / 6.0) * U**2) * np.exp(-1j * tz2) - 2 * np.sin(0.5 * tz2) ** 2 - 1j * sz2
        rzu2 = z2f * d2_no_tz - 0.5j * T * d2
        R_zU = M1f * rzu1 + M2f * rzu2
        num_b1 = -2.0 * T * Sf * np.imag(R_zU) + np.abs(R_zU) ** 2
        return num_b0, num_b1

    T_lt, U_lt = np.meshgrid(tp_lt, up, indexing="ij")
    WT_lt = np.outer(wtp_lt, wu)
    nb0_p, nb1_p = eval_pair(T_lt, U_lt)
    nb0_m, nb1_m = eval_pair(T_lt, -U_lt)
    denom_lt = T_lt**6 + U_lt**2
    tail_u = np.array([2.0 / (t**3) * np.arctan((t**3) / U_cut) for t in tp_lt])
    b0_acc = 2.0 * float(np.sum(((nb0_p + nb0_m) / denom_lt) * WT_lt)) + 2.0 * float(np.sum((-(Mf**2) + Mf * Sf * tp_lt**2) * tail_u * wtp_lt))
    b1_acc = 2.0 * float(np.sum(((nb1_p + nb1_m) / denom_lt) * WT_lt)) + 2.0 * float(np.sum((-(Sf**2) * tp_lt**2) * tail_u * wtp_lt))

    T_ge, U_ge = np.meshgrid(tp_ge, up, indexing="ij")
    WT_ge = np.outer(wtp_ge, wu)
    denom_ge = T_ge**6 + U_ge**2
    for Us in (U_ge, -U_ge):
        U1 = M1f * np.exp(-0.25 * (T_ge**2 + Us**2) - 1j * T_ge * z1f)
        U2 = M2f * np.exp(-0.25 * T_ge**2 - (1.0 / 6.0) * Us**2 - 1j * (T_ge * z2f + Us * y2f))
        Utot = U1 + U2
        zU = (z1f - 0.5j * T_ge) * U1 + (z2f - 0.5j * T_ge) * U2
        b0_acc += 2.0 * float(np.sum((np.abs(Utot) ** 2 / denom_ge) * WT_ge))
        b1_acc += 2.0 * float(np.sum((np.abs(zU) ** 2 / denom_ge) * WT_ge))
    b0_acc -= (Mf**2) * np.pi

    b0_asym = -Cf * np.log(2.0) + (2.0 / Mf) * b0_acc / (4 * np.pi**2)
    b1_asym = Cf * np.log(2.0) + (2.0 / Sf) * b1_acc / (4 * np.pi**2)
    assert abs(b0_asym - 0.04590715) < 1e-6
    assert abs(b1_asym - (-2.24523116)) < 1e-6
    print(f"Crosscheck U_asym (analytic FT quad): b0={b0_asym:.6f}, b1={b1_asym:.6f}")


def check_inversion_and_kms(b0, b1):
    mp.mp.dps = 35
    M = mp.pi
    S = mp.pi / 2
    B16_13 = mp.beta(mp.mpf(1) / 6, mp.mpf(1) / 3)
    A = M * (mp.mpf(2) ** (-mp.mpf(1) / 3)) * B16_13 / (6 * mp.pi)
    C = S / (6 * mp.pi)
    v = mp.mpf("0.01")
    eps_root = mp.findroot(
        lambda e: A * (e ** (-mp.mpf(1) / 3)) - C * mp.log(1 / e) + b0 - 1 / v,
        (mp.mpf("1e-7"), mp.mpf("1e-4")),
        solver="anderson",
    )
    eps_3term = (A * v) ** 3 * (1 - 9 * C * v * mp.log(1 / (A * v)) + 3 * b0 * v)
    rel_err = abs(eps_root - eps_3term) / eps_root
    assert rel_err < mp.mpf("3e-3")
    print(f"Crosscheck cubic-log root v=0.01: eps={mp.nstr(eps_root, 8)}, 3-term rel_err={mp.nstr(rel_err, 4)}")

    min_eigs = []
    for N in (4, 8, 16, 24):
        idx = np.arange(1, N + 1)
        mat = np.array([[4.0 ** (-abs(i - j)) for j in idx] for i in idx])
        min_eigs.append(float(np.min(np.linalg.eigvalsh(mat))))
    assert min(min_eigs) >= 1.0 / 3.0
    print(f"Crosscheck KMS min_eigs N=(4,8,16,24): {[round(x, 6) for x in min_eigs]} >= 0.333333")


def main():
    b0, b1 = check_gaussian_mpmath()
    check_asymmetric_analytic_ft()
    check_inversion_and_kms(b0, b1)
    print("CROSSCHECK PASS")


if __name__ == "__main__":
    main()
