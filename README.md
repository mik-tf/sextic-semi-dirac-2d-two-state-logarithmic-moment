# Two-state weak-coupling dichotomy, centered asymptotic law, and sharp logarithmic moment threshold for two-dimensional massive sextic-linear semi-Dirac operators

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25822447.svg)](https://doi.org/10.5281/zenodo.25822447)

Prerelease snapshot; target public repository `https://github.com/mik-tf/sextic-semi-dirac-2d-two-state-logarithmic-moment` (DOI to be added on release).

An analytic proof (with Lean 4 formalization of seven core algebraic, Kac-Murdock-Szegő, Schur-gap, and asymptotic inversion lemmas plus pure-Python numerical verification) of an exact two-state weak-coupling dichotomy, centered two-term Birman-Schwinger asymptotics, and sharpness of the logarithmic moment exponent $1$ for the two-dimensional massive sextic-linear semi-Dirac operator $H(v) = (-i\partial_x)^3\sigma_x - i\partial_y\sigma_y + D\sigma_z - v U(x, y) I$ ($D > 0$, $v > 0$).

## Main results

- **Exact two-state dichotomy and centered two-term law (Theorem 1.1):** For every bounded, nonnegative, nonzero potential $U \in L^\infty(\mathbb{R}^2)$ satisfying $\iint_{\mathbb{R}^2} (1 + x^2\log(2 + |x|) + y^2) U(x, y)\,dx\,dy < \infty$ (without any spatial symmetry assumption), define the translation-invariant center $m = M^{-1}\iint x U$, centered variance $S = \iint (x - m)^2 U > 0$, $A = D M (2D)^{-1/3} B(1/6, 1/3)/(6\pi)$, and $C = D S/(6\pi)$. As $\varepsilon = D - E \to 0^+$, the upper-edge Birman-Schwinger eigenvalues satisfy
  $$\mu_1(\varepsilon) = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0 + o(1), \qquad \mu_2(\varepsilon) = C\log(1/\varepsilon) + b_1 + o(1), \qquad \sup_{\varepsilon > 0} \mu_3(\varepsilon) < \infty,$$
  with explicit translation-invariant closed-form constants $b_0, b_1$. For all sufficiently small $v > 0$, $H(v)$ has no eigenvalues in $(-D, 0]$ and exactly two simple eigenvalues in $(0, D)$ with binding energies $\varepsilon_1(v) = A^3 v^3 (1 - 9 C v \log(1/(A v)) + 3 b_0 v + o(v))$ and $\varepsilon_2(v) = e^{b_1/C} e^{-1/(Cv)}(1 + o(1))$.
- **Sharpness of logarithmic moment exponent $1$ (Theorem 1.2):** For $T_j = 16^j$, $R_j = \exp(T_j)$, $a_j = j/T_j$, placing total mass $a_j/R_j^2$ equally on unit squares centered at $(\pm R_j, 0)$ defines a bounded $y$-compactly supported potential $U \ge 0$ satisfying $\iint x^2(\log(2+|x|))^p U < \infty$ for every $p < 1$ (diverging at $p = 1$). Imposing the single constraint $\sum \sqrt{a_j} c_j = 0$ on odd-difference pair vectors reduces the Birman-Schwinger block to the rescaled Kac-Murdock-Szegő matrix $[4^{-|i-j|}] \ge \frac{1}{3} I$, driving every $\mu_n(\varepsilon) \to +\infty$ and producing infinitely many gap bound states for every sufficiently small $v > 0$.

## Contents

- `sextic-semi-dirac-2d-two-state-logarithmic-moment.pdf` and `paper.md`: the research paper.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/make_intro_figure.py`).
- `figures/`: the manuscript figures (`figures/fig1_bs_asymptotics.pdf`, `figures/fig2_kms_counterexample.pdf`) and `figures/make_figures.py`.
- `lean/`: Lean 4 formalization (`lean/SexticSemiDirac.lean`, `lean/SexticSemiDirac/VarianceIdentity.lean`, `lean/SexticSemiDirac/KacMurdockSzego.lean`, `lean/SexticSemiDirac/SchurAndAsymptotics.lean`, `lean/AxiomsCheck.lean`, and `lean/Challenge.lean`).
- `code/`: pure-Python verification suite (`code/verify.py`, `code/run_all.py`) using `numpy` and `mpmath`.
- `results/`: verification logs (`results/verify.txt`, `results/boundary_scan.txt`, `results/lean_verify.txt`) and `results/SHA256SUMS`.
- `PROVENANCE.md`: timeline, authorship, and verification record.

## Verification

On Linux with Python 3 (`numpy` and `mpmath`):

```bash
OMP_NUM_THREADS=1 nice -n 19 python3 code/run_all.py
```

For the Lean 4 formalization (Lean 4.36.0 and Mathlib v4.36.0):

```bash
cd lean && lake build && lake env lean AxiomsCheck.lean
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean 4 formalization are under the MIT license (`LICENSE`).
