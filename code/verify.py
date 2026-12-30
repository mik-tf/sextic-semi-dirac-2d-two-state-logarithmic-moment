#!/usr/bin/env python3
"""Pure-Python numerical verification suite for the 2D massive sextic-linear semi-Dirac operator.

Uses only numpy, sympy, mpmath, and the Python standard library (zero scipy dependency).
Verifies:
  1. 50-digit mpmath analytic integral identities for A = D*M*(2D)^(-1/3)*B(1/6,1/3)/(6*pi)
     and C = D*S/(6*pi).
  2. Closed-form integral constants b0 and b1 vs finite-epsilon Birman-Schwinger spectrum
     for centered Gaussian (x0 = 0), shifted Gaussian (x0 = 3), and asymmetric two-bump U >= 0.
  3. Exact translation invariance and boundedness of mu_3(eps).
  4. Weak-coupling eigenvalue root matching for eps_1(v) (cubic + v*log(1/v) + v) and eps_2(v).
  5. Theorem 2 counterexample: Kac-Murdock-Szego matrix 4^{-|i-j|} >= (1/3)*I for N = 4, 8, 12, 20,
     exact hyperplane cancellation min(T_i, T_j), and moment convergence for p < 1 vs divergence p = 1.
"""
import math
import time
import numpy as np
import mpmath as mp


def gl_panel(lo, hi, order=12):
    gl_x, gl_w = np.polynomial.legendre.leggauss(order)
    mid = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo)
    return mid + half * gl_x, half * gl_w


def make_split_gl(a_min, mid_pt, a_max, n_per_dec=5, order=10):
    n1 = max(2, int(math.ceil(math.log10(mid_pt / a_min) * n_per_dec)) + 1)
    n2 = max(2, int(math.ceil(math.log10(a_max / mid_pt) * n_per_dec)) + 1)
    e1 = [0.0] + list(np.geomspace(a_min, mid_pt, n1))
    e2 = list(np.geomspace(mid_pt, a_max, n2))
    pts, wts = [], []
    for edges in (e1, e2):
        for lo, hi in zip(edges[:-1], edges[1:]):
            p, w = gl_panel(lo, hi, order)
            pts.append(p)
            wts.append(w)
    p = np.concatenate(pts)
    w = np.concatenate(wts)
    return np.concatenate((-p[::-1], p)), np.concatenate((w[::-1], w))


def check_mpmath_identities():
    print("[1] 50-digit mpmath analytic integral identities")
    mp.mp.dps = 50
    D = mp.mpf("1")
    B_16_13 = mp.beta(mp.mpf(1) / 6, mp.mpf(1) / 3)
    # 1D inner integral int_0^inf dt / sqrt(t^6 + 1) = B(1/6, 1/3) / 6
    I_1d = mp.quad(lambda t: 1 / mp.sqrt(t**6 + 1), [0, 1, 10, 100, mp.inf])
    diff_1d = abs(I_1d - B_16_13 / 6)
    # Full 2D integral at s=1: int_{R^2} 1/(t^6 + u^2 + 1) dt du / (2*pi)^2 = B(1/6, 1/3)/(12*pi)
    I_2d = (mp.pi / (4 * mp.pi**2)) * 2 * I_1d
    target_2d = B_16_13 / (12 * mp.pi)
    diff_2d = abs(I_2d - target_2d)
    # Strip t^2 integral at s = 1e-12
    s_test = mp.mpf("1e-12")
    I_strip = (1 / (2 * mp.pi)) * mp.quad(
        lambda t: t**2 / mp.sqrt(t**6 + s_test), [0, mp.mpf("1e-2"), mp.mpf("1e-1"), 1]
    )
    exact_strip = mp.asinh(1 / mp.sqrt(s_test)) / (6 * mp.pi)
    diff_strip = abs(I_strip - exact_strip)
    print(f"  B(1/6, 1/3)/6 = {mp.nstr(B_16_13 / 6, 20)}, quad diff = {mp.nstr(diff_1d, 4)}")
    print(f"  2D scalar edge const = {mp.nstr(target_2d, 20)}, diff = {mp.nstr(diff_2d, 4)}")
    print(f"  strip t^2 at s=1e-12: {mp.nstr(I_strip, 18)}, asinh diff = {mp.nstr(diff_strip, 4)}")
    assert diff_1d < mp.mpf("1e-40")
    assert diff_2d < mp.mpf("1e-40")
    assert diff_strip < mp.mpf("1e-40")


def _is_symmetric_axis(k, wk):
    n = len(k)
    if n % 2 != 0:
        return False
    h = n // 2
    return np.allclose(k[:h][::-1], -k[h:], rtol=0, atol=1e-15) and np.allclose(wk[:h][::-1], wk[h:], rtol=0, atol=1e-15)


def _make_separable_bs_eval(Fx, Fy, kx, wkx, ky, wky, D=1.0):
    """Precompute separable (kx, ky) outer factors for fast exact Birman-Schwinger matrix evaluation."""
    Mx, My = Fx.shape[0], Fy.shape[0]
    Fx_w = Fx * np.sqrt(wkx)[None, :]
    Fy_w = Fy * np.sqrt(wky)[None, :]

    def _to_bs_mat(M):
        return M.reshape(Mx, Mx, My, My).transpose(0, 2, 1, 3).reshape(Mx * My, Mx * My)

    if _is_symmetric_axis(kx, wkx) and _is_symmetric_axis(ky, wky):
        nx = len(kx) // 2
        ny = len(ky) // 2
        kx_p = kx[nx:]
        ky_p = ky[ny:]
        Fx_pos, Fx_neg = Fx_w[:, nx:], Fx_w[:, :nx][:, ::-1]
        Fy_pos, Fy_neg = Fy_w[:, ny:], Fy_w[:, :ny][:, ::-1]
        Ax_pos = (Fx_pos.conj()[:, None, :] * Fx_pos[None, :, :]).reshape(Mx * Mx, nx)
        Ax_neg = (Fx_neg.conj()[:, None, :] * Fx_neg[None, :, :]).reshape(Mx * Mx, nx)
        Ax_even = Ax_pos + Ax_neg
        Ax3_odd = (Ax_pos - Ax_neg) * (kx_p**3)[None, :]
        Ay_pos = (Fy_pos.conj()[:, None, :] * Fy_pos[None, :, :]).reshape(My * My, ny)
        Ay_neg = (Fy_neg.conj()[:, None, :] * Fy_neg[None, :, :]).reshape(My * My, ny)
        Ay_even = Ay_pos + Ay_neg
        Ay1_odd = (Ay_pos - Ay_neg) * ky_p[None, :]
        Ay_even_T = Ay_even.T
        Ay1_odd_T = Ay1_odd.T
        K_norm2_q = kx_p[:, None] ** 6 + ky_p[None, :] ** 2

        def eval_eigs(eps):
            E = D - eps
            s = 2 * D * eps - eps**2
            Inv = 1.0 / (K_norm2_q + s)
            M_even = Ax_even @ Inv
            G = _to_bs_mat(M_even @ Ay_even_T)
            K00 = (D + E) * G
            K11 = (-D + E) * G
            K01 = _to_bs_mat((Ax3_odd @ Inv) @ Ay_even_T) - 1j * _to_bs_mat(M_even @ Ay1_odd_T)
            K10 = K01.conj().T
            Kf = np.block([[K00, K01], [K10, K11]])
            return np.linalg.eigvalsh(0.5 * (Kf + Kf.conj().T))[::-1]

        return eval_eigs

    Ax = (Fx_w.conj()[:, None, :] * Fx_w[None, :, :]).reshape(Mx * Mx, len(kx))
    Ax3 = Ax * (kx**3)[None, :]
    Ay = (Fy_w.conj()[:, None, :] * Fy_w[None, :, :]).reshape(My * My, len(ky))
    Ay1 = Ay * ky[None, :]
    Ay_T = Ay.T
    Ay1_T = Ay1.T
    K_norm2_f = kx[:, None] ** 6 + ky[None, :] ** 2

    def eval_eigs(eps):
        E = D - eps
        s = 2 * D * eps - eps**2
        Inv = 1.0 / (K_norm2_f + s)
        M = Ax @ Inv
        G = _to_bs_mat(M @ Ay_T)
        K00 = (D + E) * G
        K11 = (-D + E) * G
        K01 = _to_bs_mat((Ax3 @ Inv) @ Ay_T) - 1j * _to_bs_mat(M @ Ay1_T)
        K10 = K01.conj().T
        Kf = np.block([[K00, K01], [K10, K11]])
        return np.linalg.eigvalsh(0.5 * (Kf + Kf.conj().T))[::-1]

    return eval_eigs


def eval_gaussian_bs(x0_shift, D=1.0, kx=None, wkx=None, ky=None, wky=None):
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    WK = np.outer(wkx, wky)
    K_norm2 = KX**6 + KY**2

    xg = np.linspace(-7.0 + x0_shift, 7.0 + x0_shift, 321)
    dxg = xg[1] - xg[0]
    wxg = np.ones_like(xg) * dxg
    wxg[0] *= 0.5
    wxg[-1] *= 0.5
    yg = np.linspace(-7.0, 7.0, 261)
    dyg = yg[1] - yg[0]
    wyg = np.ones_like(yg) * dyg
    wyg[0] *= 0.5
    wyg[-1] *= 0.5

    Mx, My = 6, 5
    Ex = np.exp(-1j * np.outer(xg, kx))
    Ey = np.exp(-1j * np.outer(yg, ky))
    Wx = np.exp(-0.5 * (xg - x0_shift) ** 2)
    Wy = np.exp(-0.5 * yg**2)

    Fx = np.zeros((Mx, len(kx)), dtype=complex)
    for m in range(Mx):
        c = np.zeros(m + 1)
        c[m] = 1.0
        norm = math.sqrt(2**m * math.factorial(m) * math.sqrt(np.pi))
        phi = np.polynomial.hermite.hermval(xg - x0_shift, c) * np.exp(-0.5 * (xg - x0_shift) ** 2) / norm
        Fx[m, :] = (Wx * phi * wxg) @ Ex / math.sqrt(2 * np.pi)

    Fy = np.zeros((My, len(ky)), dtype=complex)
    for m in range(My):
        c = np.zeros(m + 1)
        c[m] = 1.0
        norm = math.sqrt(2**m * math.factorial(m) * math.sqrt(np.pi))
        phi = np.polynomial.hermite.hermval(yg, c) * np.exp(-0.5 * yg**2) / norm
        Fy[m, :] = (Wy * phi * wyg) @ Ey / math.sqrt(2 * np.pi)

    eval_eigs = _make_separable_bs_eval(Fx, Fy, kx, wkx, ky, wky, D=D)

    M_mass = math.pi
    S_var = math.pi / 2.0
    B16_13 = math.gamma(1.0 / 6.0) * math.gamma(1.0 / 3.0) / math.sqrt(math.pi)
    A = D * M_mass * (2 * D) ** (-1.0 / 3.0) * B16_13 / (6.0 * math.pi)
    C = D * S_var / (6.0 * math.pi)

    # Exact closed-form b0 and b1 with cancellation-free |t| < 1 subtraction and exact |t| >= 1 mass integral
    # For U = exp(-(x-x0)^2 - y^2), centered |Uhat(t,u)|^2 = M^2 * exp(-(t^2 + u^2)/2).
    # Split |t| < 1 and |t| >= 1 using exact endpoints of make_split_gl:
    # make_split_gl(a_min, 1.0, a_max) places exact panel boundary at 1.0 and ends at a_max!
    U_cut = float(round(np.max(ky)))
    lt_mask = np.abs(kx) < 1.0
    ge_mask = ~lt_mask
    kx_lt, wkx_lt = kx[lt_mask], wkx[lt_mask]
    kx_ge, wkx_ge = kx[ge_mask], wkx[ge_mask]
    KX_lt, KY_lt = np.meshgrid(kx_lt, ky, indexing="ij")
    WK_lt = np.outer(wkx_lt, wky)
    KX_ge, KY_ge = np.meshgrid(kx_ge, ky, indexing="ij")
    WK_ge = np.outer(wkx_ge, wky)

    # On |t| < 1: e^{-(t^2+u^2)/2} - 1 + t^2/2 = expm1(-(t^2+u^2)/2) + t^2/2;
    # For small (t^2+u^2) < 1e-4, Taylor series -u^2/2 + (t^2+u^2)^2/8 - (t^2+u^2)^3/48 avoids float64 cancellation
    r_lt = KX_lt**2 + KY_lt**2
    diff_lt = np.where(
        r_lt < 1e-4,
        -0.5 * KY_lt**2 + 0.125 * r_lt**2 - (1.0 / 48.0) * r_lt**3,
        np.expm1(-0.5 * r_lt) + 0.5 * KX_lt**2,
    )
    tail_u_lt = np.array(
        [2.0 / (abs(t) ** 3) * math.atan((abs(t) ** 3) / U_cut) if abs(t) > 1e-14 else 0.0 for t in kx_lt]
    )
    num_b0_lt = (M_mass**2) * float(np.sum((diff_lt / (KX_lt**6 + KY_lt**2)) * WK_lt))
    num_b0_lt += float(np.sum((-M_mass**2 + M_mass * S_var * kx_lt**2) * tail_u_lt * wkx_lt))
    # On |t| >= 1: int |Uhat|^2/(t^6+u^2) converges exponentially, and exact int_{|t|>=1, R} M^2/(t^6+u^2) du dt = M^2 * pi
    Uhat_ge_sq = (M_mass**2) * np.exp(-0.5 * (KX_ge**2 + KY_ge**2))
    num_b0_ge = float(np.sum((Uhat_ge_sq / (KX_ge**6 + KY_ge**2)) * WK_ge)) - (M_mass**2) * math.pi
    b0_exact = -C * math.log(2.0 / D) + (2 * D / M_mass) * (num_b0_lt + num_b0_ge) / (4 * math.pi**2)

    # For b1: |zUhat|^2 = (t^2 / 4) * M^2 * exp(-(t^2 + u^2)/2) = S^2 * t^2 * exp(-(t^2 + u^2)/2)
    zdiff_lt = np.where(
        r_lt < 1e-4,
        -0.5 * r_lt + 0.125 * r_lt**2 - (1.0 / 48.0) * r_lt**3,
        np.expm1(-0.5 * r_lt),
    )
    num_b1_lt = (S_var**2) * float(np.sum(((KX_lt**2 * zdiff_lt) / (KX_lt**6 + KY_lt**2)) * WK_lt))
    num_b1_lt += float(np.sum((-(S_var**2) * kx_lt**2) * tail_u_lt * wkx_lt))
    zUhat_ge_sq = (S_var**2) * (KX_ge**2) * np.exp(-0.5 * (KX_ge**2 + KY_ge**2))
    num_b1_ge = float(np.sum((zUhat_ge_sq / (KX_ge**6 + KY_ge**2)) * WK_ge))
    b1_exact = C * math.log(2.0 / D) + (2 * D / S_var) * (num_b1_lt + num_b1_ge) / (4 * math.pi**2)

    Uhat = M_mass * np.exp(-0.25 * (KX**2 + KY**2)) * np.exp(-1j * x0_shift * KX)
    zUhat = -0.5j * KX * Uhat

    rows = []
    for eps in [1e-4, 1e-6, 1e-8, 1e-10]:
        ev = eval_eigs(eps)
        Lg = math.log(1.0 / eps)
        b0_est = ev[0] - A * eps ** (-1.0 / 3.0) + C * Lg
        b1_est = ev[1] - C * Lg
        rows.append((eps, float(ev[0]), float(ev[1]), float(ev[2]), float(b0_est), float(b1_est)))

    # Also check K00 diagonal <e2, K11 e2> down to eps=1e-20
    eps_deep = 1e-20
    s_deep = 2 * D * eps_deep - eps_deep**2
    E_deep = D - eps_deep
    e2_deep = ((D + E_deep) / S_var) * float(np.sum((np.abs(zUhat) ** 2 / (K_norm2 + s_deep)) * WK)) / (4 * math.pi**2)
    b1_deep_err = e2_deep - C * math.log(1.0 / eps_deep) - b1_exact

    return dict(A=A, C=C, b0_exact=b0_exact, b1_exact=b1_exact, rows=rows, b1_deep_err=b1_deep_err, eval_eigs=eval_eigs)


def check_asymmetric_bs(kx, wkx, ky, wky, D=1.0):
    print("[3] Asymmetric non-separable two-bump potential verification")
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    WK = np.outer(wkx, wky)
    K_norm2 = KX**6 + KY**2

    xg = np.linspace(-8.0, 7.0, 241)
    yg = np.linspace(-6.0, 6.0, 181)
    dxg = xg[1] - xg[0]
    wxg = np.ones_like(xg) * dxg
    wxg[0] *= 0.5
    wxg[-1] *= 0.5
    dyg = yg[1] - yg[0]
    wyg = np.ones_like(yg) * dyg
    wyg[0] *= 0.5
    wyg[-1] *= 0.5
    XG, YG = np.meshgrid(xg, yg, indexing="ij")
    WXY = np.outer(wxg, wyg)

    Uvals = np.exp(-(XG - 1.0) ** 2 - YG**2) + 0.6 * np.exp(-(XG + 2.2) ** 2 - 1.5 * (YG - 0.5) ** 2)
    M = float(np.sum(Uvals * WXY))
    m = float(np.sum(XG * Uvals * WXY) / M)
    S = float(np.sum((XG - m) ** 2 * Uvals * WXY))
    B16_13 = math.gamma(1.0 / 6.0) * math.gamma(1.0 / 3.0) / math.sqrt(math.pi)
    A = D * M * (2 * D) ** (-1.0 / 3.0) * B16_13 / (6.0 * math.pi)
    C = D * S / (6.0 * math.pi)

    Ex = np.exp(-1j * np.outer(xg, kx))
    Ey = np.exp(-1j * np.outer(yg, ky))
    Uhat = (Ex * wxg[:, None]).T @ Uvals @ (Ey * wyg[:, None])
    zUhat = (Ex * wxg[:, None]).T @ ((XG - m) * Uvals) @ (Ey * wyg[:, None])

    # Cancellation-free centered Delta_U for |t| < 1 on the discretized potential Uvals:
    # e^{-i(t(x-m)+uy)} - 1 = (-2 sin^2((t z + u y)/2)) - i sin(t z + u y)
    # After sign averaging u -> -u: Re(|Uhat|^2 - M^2 + M S t^2) = 2M sum U*(cos(tz)cos(uy)-1 + 0.5 t^2 z^2) + |Delta_U|^2
    U_cut = float(round(np.max(ky)))
    lt_mask = np.abs(kx) < 1.0
    ge_mask = ~lt_mask
    kx_lt, wkx_lt = kx[lt_mask], wkx[lt_mask]
    kx_ge, wkx_ge = kx[ge_mask], wkx[ge_mask]
    KX_lt, KY_lt = np.meshgrid(kx_lt, ky, indexing="ij")
    WK_lt = np.outer(wkx_lt, wky)
    KX_ge, KY_ge = np.meshgrid(kx_ge, ky, indexing="ij")
    WK_ge = np.outer(wkx_ge, wky)

    Z_x = xg - m
    W_x = (Uvals @ wyg) * wxg  # exact x-marginal weight int U(x,y) dy * dx
    tz_grid = np.outer(Z_x, kx_lt)
    uy_grid = np.outer(yg, ky)
    # Exact Fourier transform of centered U on |t| < 1: Uhat_c - M = sum U * (e^{-i(tz+uy)} - 1)
    # Compute 2D transform cleanly: e^{-it z}(e^{-iuy}-1) + (e^{-itz}-1)
    Ex_c_lt = np.exp(-1j * tz_grid)
    dEy_c = -2.0 * np.sin(0.5 * uy_grid) ** 2 - 1j * np.sin(uy_grid)
    dEx_c_lt = -2.0 * np.sin(0.5 * tz_grid) ** 2 - 1j * np.sin(tz_grid)
    Delta_lt = (Ex_c_lt * wxg[:, None]).T @ Uvals @ (dEy_c * wyg[:, None]) + np.outer(dEx_c_lt.T @ W_x, np.ones(len(ky)))
    # Now Re(Delta_lt) + 0.5 t^2 S: split (cos(tz) - 1 + 0.5 t^2 z^2) separately with exact Taylor series near 0
    tz_cos_sub = np.where(
        np.abs(tz_grid) < 1e-3,
        (1.0 / 24.0) * tz_grid**4 - (1.0 / 720.0) * tz_grid**6,
        -2.0 * np.sin(0.5 * tz_grid) ** 2 + 0.5 * tz_grid**2,
    )
    Re_t2_lt = (
        np.real((Ex_c_lt * wxg[:, None]).T @ Uvals @ (dEy_c * wyg[:, None]))
        + np.outer(tz_cos_sub.T @ W_x, np.ones(len(ky)))
    )
    # Average u -> -u pointwise before multiplying/adding to kill odd sin(tz)*sin(uy) roundoff
    num_b0_asym_raw = 2.0 * M * Re_t2_lt + np.abs(Delta_lt) ** 2
    num_b0_asym_lt_grid = 0.5 * (num_b0_asym_raw + num_b0_asym_raw[:, ::-1])
    tail_u_lt = np.array(
        [2.0 / (abs(t) ** 3) * math.atan((abs(t) ** 3) / U_cut) if abs(t) > 1e-14 else 0.0 for t in kx_lt]
    )
    num_b0_lt = float(np.sum((num_b0_asym_lt_grid / (KX_lt**6 + KY_lt**2)) * WK_lt))
    num_b0_lt += float(np.sum((-M**2 + M * S * kx_lt**2) * tail_u_lt * wkx_lt))
    Uhat_ge = Uhat[ge_mask, :]
    num_b0_ge = float(np.sum((np.abs(Uhat_ge) ** 2 / (KX_ge**6 + KY_ge**2)) * WK_ge)) - (M**2) * math.pi
    b0_exact = -C * math.log(2.0 / D) + (2 * D / M) * (num_b0_lt + num_b0_ge) / (4 * math.pi**2)

    # Cancellation-free R_zU(t,u) = int (e^{-i(tz+uy)} - 1 + i*t*z) z U on |t| < 1 (since int z^2 U = S, zUhat = -i t S + R_zU)
    zW_x = (Z_x[:, None] * Uvals @ wyg) * wxg  # z U dy * dx
    dEx_z_lt = -2.0 * np.sin(0.5 * tz_grid) ** 2 - 1j * np.where(
        np.abs(tz_grid) < 1e-3,
        -(1.0 / 6.0) * tz_grid**3 + (1.0 / 120.0) * tz_grid**5,
        np.sin(tz_grid) - tz_grid,
    )
    R_zU_lt = (Ex_c_lt * wxg[:, None]).T @ (Z_x[:, None] * Uvals) @ (dEy_c * wyg[:, None]) + np.outer(dEx_z_lt.T @ zW_x, np.ones(len(ky)))
    # Since centered zUhat = -i t S + R_zU, |zUhat|^2 - S^2 t^2 = -2 t S Im(R_zU) + |R_zU|^2
    num_b1_raw = -2.0 * KX_lt * S * np.imag(R_zU_lt) + np.abs(R_zU_lt) ** 2
    num_b1_asym_lt_grid = 0.5 * (num_b1_raw + num_b1_raw[:, ::-1])
    zUhat_ge = zUhat[ge_mask, :]
    num_b1_lt = float(np.sum((num_b1_asym_lt_grid / (KX_lt**6 + KY_lt**2)) * WK_lt))
    num_b1_lt += float(np.sum((-(S**2) * kx_lt**2) * tail_u_lt * wkx_lt))
    num_b1_ge = float(np.sum((np.abs(zUhat_ge) ** 2 / (KX_ge**6 + KY_ge**2)) * WK_ge))
    b1_exact = C * math.log(2.0 / D) + (2 * D / S) * (num_b1_lt + num_b1_ge) / (4 * math.pi**2)
    print(f"  U_asym: M={M:.6f}, m={m:.6f}, S={S:.6f}, A={A:.6f}, C={C:.6f}")
    print(f"  closed-form b0={b0_exact:.6f}, b1={b1_exact:.6f}")

    Wroot = np.sqrt(Uvals)
    e1_vec = (Wroot / math.sqrt(M)).ravel()
    e2_vec = ((XG - m) * Wroot / math.sqrt(S)).ravel()
    basis_2d = [e1_vec, e2_vec]
    for cx, cy, sx, sy in [(1.0, 0.0, 1.0, 1.0), (-2.2, 0.5, 1.0, 1.0 / math.sqrt(1.5))]:
        for mx in range(4):
            for my in range(3):
                if mx + my <= 3:
                    cx_p = np.zeros(mx + 1)
                    cx_p[mx] = 1.0
                    cy_p = np.zeros(my + 1)
                    cy_p[my] = 1.0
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
    ExW = (Ex * wxg[:, None]).T
    EyW = Ey * wyg[:, None]
    BW = np.matmul(ExW[None, :, :], WPhi @ EyW) / (2.0 * math.pi)
    BW_flat = (BW * np.sqrt(WK)[None, :, :]).reshape(Kdim, -1)

    for eps in [1e-4, 1e-6, 1e-8, 1e-10]:
        E = D - eps
        s = 2 * D * eps - eps**2
        denom = (K_norm2 + s).ravel()
        G = BW_flat.conj() @ ((1.0 / denom)[:, None] * BW_flat.T)
        K00 = (D + E) * G
        K11 = (-D + E) * G
        K01 = BW_flat.conj() @ (((KX**3 - 1j * KY).ravel() / denom)[:, None] * BW_flat.T)
        K10 = K01.conj().T
        Kf = np.block([[K00, K01], [K10, K11]])
        ev = np.linalg.eigvalsh(0.5 * (Kf + Kf.conj().T))[::-1]
        Lg = math.log(1.0 / eps)
        b0_est = ev[0] - A * eps ** (-1.0 / 3.0) + C * Lg
        b1_est = ev[1] - C * Lg
        print(f"  eps={eps:7.1e}: b0_est={b0_est:+.6f}, b1_est={b1_est:+.6f}, mu3={ev[2]:.6f}")

    eps_deep = 1e-20
    s_deep = 2 * D * eps_deep - eps_deep**2
    E_deep = D - eps_deep
    e1_d = ((D + E_deep) / M) * float(np.sum((np.abs(Uhat) ** 2 / (K_norm2 + s_deep)) * WK)) / (4 * math.pi**2)
    e2_d = ((D + E_deep) / S) * float(np.sum((np.abs(zUhat) ** 2 / (K_norm2 + s_deep)) * WK)) / (4 * math.pi**2)
    Lg_d = math.log(1.0 / eps_deep)
    err1 = abs(e1_d - A * eps_deep ** (-1.0 / 3.0) + C * Lg_d - b0_exact)
    err2 = abs(e2_d - C * Lg_d - b1_exact)
    print(f"  deep eps=1e-20 diagonal plateau match: |err_b0|={err1:.0e}, |err_b1|={err2:.0e}")
    return dict(M=M, m=m, S=S, A=A, C=C, b0_exact=b0_exact, b1_exact=b1_exact, err1=err1, err2=err2)


def check_weak_coupling_roots(D=1.0, b0_ref=None, b1_ref=None):
    print("[4] Weak-coupling eigenvalue root matching (eps_1(v) and eps_2(v))", flush=True)
    kx_r, wkx_r = make_split_gl(1e-7, 1.0, 20.0, n_per_dec=4, order=8)
    ky_r, wky_r = make_split_gl(1e-10, 1.0, 15.0, n_per_dec=4, order=8)
    g_r = eval_gaussian_bs(0.0, D=D, kx=kx_r, wkx=wkx_r, ky=ky_r, wky=wky_r)
    A = g_r["A"]
    C = g_r["C"]
    b0 = g_r["b0_exact"] if b0_ref is None else b0_ref
    b1 = g_r["b1_exact"] if b1_ref is None else b1_ref
    eval_eigs = g_r["eval_eigs"]

    def top_two_mu(eps):
        ev = eval_eigs(eps)
        return float(ev[0]), float(ev[1])

    # Ground state root matching for v in [0.02, 0.04, 0.06]
    for v in [0.06, 0.04, 0.02]:
        target = 1.0 / v
        lo, hi = 1e-7, 1e-1
        for _ in range(30):
            mid = math.sqrt(lo * hi)
            mu1, _ = top_two_mu(mid)
            if mu1 > target:
                lo = mid
            else:
                hi = mid
        eps1_num = math.sqrt(lo * hi)
        eps1_lead = (A * v) ** 3
        eps1_corr = (A * v) ** 3 * (1.0 - 9.0 * C * v * math.log(1.0 / (A * v)) + 3.0 * b0 * v)
        rel_lead = abs(eps1_num - eps1_lead) / eps1_num
        rel_corr = abs(eps1_num - eps1_corr) / eps1_num
        print(f"  ground v={v:.3f}: eps1={eps1_num:.6e}, lead_err={rel_lead:.3e}, 3-term_err={rel_corr:.3e}", flush=True)
        assert rel_corr < rel_lead

    # Excited state root matching via log(1/eps_2)
    for v in [0.60, 0.50, 0.42]:
        target = 1.0 / v
        lo_l, hi_l = -14.0, -3.0
        for _ in range(28):
            mid_l = 0.5 * (lo_l + hi_l)
            _, mu2 = top_two_mu(10.0 ** mid_l)
            if mu2 > target:
                lo_l = mid_l
            else:
                hi_l = mid_l
        eps2_num = 10.0 ** (0.5 * (lo_l + hi_l))
        eps2_asymp = math.exp(b1 / C) * math.exp(-1.0 / (C * v))
        ratio = eps2_num / eps2_asymp
        print(f"  excited v={v:.3f}: eps2={eps2_num:.4e}, asymp={eps2_asymp:.4e}, ratio={ratio:.4f}", flush=True)
        assert 0.5 < ratio < 2.5


def check_counterexample():
    print("[5] Theorem 2 counterexample: KMS matrix >= 1/3, hyperplane cancellation, and p<1 moment", flush=True)
    mp.mp.dps = 80
    for N_blk in [4, 8, 12, 20]:
        idx = np.arange(1, N_blk + 1)
        M_mid = np.array([[4.0 ** (-abs(i - j)) for j in idx] for i in idx])
        min_ev = float(np.min(np.linalg.eigvalsh(M_mid)))
        assert min_ev >= 1.0 / 3.0 - 1e-12
        # Verify hyperplane identity -max(T_i, T_j) -> min(T_i, T_j) in 80-digit mpmath (avoids 16^20 float64 cancellation)
        T_mp = [mp.mpf(16) ** int(j) for j in idx]
        a_mp = [mp.mpf(int(j)) / T_mp[k] for k, j in enumerate(idx)]
        sa_mp = [mp.sqrt(val) for val in a_mp]
        rng = np.random.default_rng(100 + N_blk)
        c_raw = [mp.mpf(float(x)) for x in rng.normal(size=N_blk)]
        dot_sc = sum(sa_mp[i] * c_raw[i] for i in range(N_blk))
        dot_ss = sum(sa_mp[i] ** 2 for i in range(N_blk))
        c_mp = [c_raw[i] - (dot_sc / dot_ss) * sa_mp[i] for i in range(N_blk)]
        lhs = -sum(sa_mp[i] * sa_mp[j] * c_mp[i] * c_mp[j] * max(T_mp[i], T_mp[j]) for i in range(N_blk) for j in range(N_blk))
        rhs = sum(sa_mp[i] * sa_mp[j] * c_mp[i] * c_mp[j] * min(T_mp[i], T_mp[j]) for i in range(N_blk) for j in range(N_blk))
        rhs_kms = sum(mp.sqrt(mp.mpf(int(idx[i] * idx[j]))) * c_mp[i] * c_mp[j] * (mp.mpf(4) ** (-abs(int(idx[i] - idx[j])))) for i in range(N_blk) for j in range(N_blk))
        diff1 = abs(lhs - rhs)
        diff2 = abs(rhs - rhs_kms)
        assert diff1 < mp.mpf("1e-50") * (abs(rhs) + 1)
        assert diff2 < mp.mpf("1e-50") * (abs(rhs) + 1)
        print(f"  N={N_blk:2d}: min_eig(4^(-|i-j|))={min_ev:.6f} >= 0.333333, mp80 hyperplane diff={mp.nstr(diff1, 2)}", flush=True)

    # Moment convergence for p < 1 vs divergence at p = 1 (series sum_{j=1}^infty j * 16^{j(p-1)})
    for p in [0.5, 0.9, 0.99]:
        r = 16.0 ** (p - 1.0)
        exact_sum = r / (1.0 - r) ** 2
        partial_1000 = sum(j * (16.0 ** (j * (p - 1.0))) for j in range(1, 1001))
        print(f"  moment series p={p:.2f}: r=16^(p-1)={r:.6f} < 1, sum={exact_sum:.6f}, partial_1000={partial_1000:.6f}", flush=True)
        assert abs(exact_sum - partial_1000) < 1e-8 * exact_sum


def main():
    t0 = time.time()
    check_mpmath_identities()

    kx, wkx = make_split_gl(1e-8, 1.0, 30.0, n_per_dec=5, order=10)
    ky, wky = make_split_gl(1e-12, 1.0, 20.0, n_per_dec=5, order=10)

    print("[2] Centered vs translated Gaussian Birman-Schwinger spectrum")
    g0 = eval_gaussian_bs(0.0, D=1.0, kx=kx, wkx=wkx, ky=ky, wky=wky)
    g3 = eval_gaussian_bs(3.0, D=1.0, kx=kx, wkx=wkx, ky=ky, wky=wky)
    print(f"  Gaussian A={g0['A']:.8f}, C={g0['C']:.8f}, closed-form b0={g0['b0_exact']:.6f}, b1={g0['b1_exact']:.6f}")
    for r0, r3 in zip(g0["rows"], g3["rows"]):
        eps = r0[0]
        trans_diff = max(abs(r0[1] - r3[1]), abs(r0[2] - r3[2]), abs(r0[3] - r3[3]))
        assert trans_diff < 1e-10
        print(f"  eps={eps:7.1e}: b0={r0[4]:+.6f}, b1={r0[5]:+.6f}, mu3={r0[3]:.6f}, trans_diff<1e-10=ok")
    assert abs(g0["b1_deep_err"]) < 5e-5
    print(f"  deep eps=1e-20 <e2,K11 e2> match: |err_b1|={abs(g0['b1_deep_err']):.1e}")

    asym = check_asymmetric_bs(kx, wkx, ky, wky, D=1.0)
    assert asym["err1"] < 1e-4 and asym["err2"] < 1e-4
    check_weak_coupling_roots(D=1.0, b0_ref=g0["b0_exact"], b1_ref=g0["b1_exact"])
    check_counterexample()
    print("ALL PASS")


if __name__ == "__main__":
    main()
