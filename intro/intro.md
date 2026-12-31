---
title: "Two Weak-Coupling Bound States at a Massive Sextic-Linear Semi-Dirac Edge"
author: "Michaël Perreault"
description: "A plain-English companion to the proof of the exact two-state weak-coupling dichotomy, centered two-term asymptotic law, and sharp logarithmic moment threshold for 2D massive sextic-linear semi-Dirac operators."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Two bound states at a sextic-linear semi-Dirac edge"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** When a planar quasiparticle combines cubic kinetic behavior along one axis with linear Dirac dispersion along the perpendicular axis around a mass gap $(-D, D)$, flattening the band edge produces a two-channel infrared singularity. Under a centered logarithmic second-moment bound on a bounded, nonnegative, nonzero attractive potential well $U$, arbitrarily weak attraction traps not one but exactly two discrete states inside $(0, D)$: a ground state whose binding energy shrinks cubically as $v^3$ with a centered logarithmic variance shift, and a first excited state whose binding energy shrinks exponentially as $e^{-1/(Cv)}$, while the lower half-gap stays empty. Dropping the logarithmic factor in the moment condition breaks finiteness completely, allowing infinitely many bound states at arbitrarily weak coupling. It accompanies the research paper *Two-state weak-coupling dichotomy, centered asymptotic law, and sharp logarithmic moment threshold for two-dimensional massive sextic-linear semi-Dirac operators*.

**Keywords.** semi-Dirac operator, sextic-linear dispersion, weak coupling, bound states, logarithmic moment threshold, Birman-Schwinger operator.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822447](https://doi.org/10.5281/zenodo.25822447). Preprint. CC BY 4.0.*

# From one bound state to an exact two-state dichotomy {#sec.intro}

In ordinary two-dimensional quantum mechanics, Simon [Sim76] showed that any localized nonzero attractive well traps at least one bound state at arbitrarily weak coupling, with an exponentially small binding energy. If the planar dispersion is deformed into a semi-Dirac band edge, as studied in strained honeycomb and oxide heterostructure models by Dietl, Piéchon, and Montambaux [DPM08] and Banerjee, Singh, Pardo, and Pickett [BSPP09] and analyzed for bound states by Krejčiřík and Antunes [KA21], the density of states near the gap edge $+D$ grows much flatter along one axis than the other.

For the massive sextic-linear semi-Dirac operator $H(v) = (-i\partial_x)^3 \sigma_x - i\partial_y \sigma_y + D\sigma_z - v U(x, y) I$ ($D > 0$) on $L^2(\mathbb{R}^2; \mathbb{C}^2)$, the unperturbed energy bands follow $\pm \sqrt{D^2 + k_x^6 + k_y^2}$. Near the upper edge $+D$, the dispersion expands as $D + (k_x^6 + k_y^2)/(2D)$: sextic in $k_x$ and quadratic in $k_y$. That sixth-power flattening is strong enough to open **two** divergent channels in the Birman-Schwinger operator $K(D - \varepsilon) = \sqrt{U}(H_0 - (D-\varepsilon))^{-1}\sqrt{U}$ simultaneously: an algebraic $\varepsilon^{-1/3}$ channel carried by $\sqrt{U}$ and a logarithmic $\log(1/\varepsilon)$ channel carried by the centered dipole $(x - m)\sqrt{U}$.

# Centered variance and the two binding scales {#sec.scales}

Because both divergent channels sit in the upper spinor component and couple through spatial shifts, an uncentered expansion breaks down as soon as the well $U$ is translated or asymmetric. Centering at the equivariant mean $m = (\iint x U)/M$ makes both the mass $M = \iint U$ and the variance $S = \iint (x - m)^2 U > 0$ translation-invariant. At energy $E = D - \varepsilon$ ($\varepsilon \to 0^+$), the leading eigenvalues $\mu_j(D - \varepsilon)$ of $K(D - \varepsilon)$ satisfy $\mu_1(D-\varepsilon) = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0 + o(1)$ and $\mu_2(D-\varepsilon) = C\log(1/\varepsilon) + b_1 + o(1)$, while all remaining branches $\mu_j(D-\varepsilon)$ ($j \ge 3$) remain uniformly bounded for $0 < \varepsilon < D$. Solving $\mu_j(D - \varepsilon) = 1/v$ gives exactly two simple bound states in $(0, D)$ at small $v > 0$: a cubic ground state $\varepsilon_1(v) \approx A^3 v^3 (1 - 9Cv\log(1/(Av)) + 3b_0 v)$ and an exponential excited state $\varepsilon_2(v) \approx e^{b_1/C} e^{-1/(Cv)}$, while $(-D, 0]$ stays empty.

![Sextic-linear band edge geometry and the two weak-coupling binding energy scales.](figures/fig1_sextic_dichotomy.pdf){#fig.intro width="95%"}

<!-- audio-description
Two-panel illustration: panel (a) compares the flat sextic band edge along k_x with the linear-hyperbolic band edge along k_y around mass gap (-D, D), showing the two discrete weak-coupling bound states inside (0, D) and the empty lower half-gap (-D, 0]; panel (b) contrasts the cubic ground-state scale eps_1(v) against the exponential excited-state scale eps_2(v) versus coupling v.
-->

Figure \ref{fig.intro} shows both the flat sextic band edge along $k_x$ hosting the two gap levels inside $(0, D)$ and the clear separation between the cubic ground-state scale and the exponential excited-state scale.

# Why the logarithmic moment factor is sharp {#sec.sharpness}

To bound the remaining orthogonal directions uniformly as $\varepsilon \to 0^+$, Theorem 1 requires the finite logarithmic moment $\iint (1 + x^2 \log(2 + |x|) + y^2) U < \infty$, rather than just a finite second moment $\iint x^2 U < \infty$. Pushing the logarithmic exponent even slightly below $1$ allows pairs of tiny unit-square wells placed at exponentially growing radii $R_j = \exp(16^j)$ with weights $a_j = j / 16^j$ to build an infinite tower of bound states. On the odd-difference pair subspace subject to a single cancellation $\sum \sqrt{a_j} c_j = 0$, the logarithmic singularity trades $-\max(16^i, 16^j)$ for the rescaled Kac-Murdock-Szegő matrix $[4^{-|i-j|}] \ge \frac{1}{3} I$ [KMS53], forcing every Birman-Schwinger eigenvalue $\mu_n(\varepsilon)$ to diverge and creating infinitely many bound states at arbitrarily weak coupling.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Barry Simon, whose weak-coupling framework in *The bound state of weakly coupled Schrödinger operators in one and two dimensions* [Sim76], together with Mark Kac, William L. Murdock, and Gabor Szegő's *On the Eigen-Values of Certain Hermitian Forms* [KMS53] and David Krejčiřík and Pedro R. S. Antunes's *Bound states in semi-Dirac semi-metals* [KA21], led to the results on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

ChatGPT (OpenAI), Gemini (Google) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full proofs, Lean 4 formalization, and pure-Python verification suite are given in the accompanying research paper *Two-state weak-coupling dichotomy, centered asymptotic law, and sharp logarithmic moment threshold for two-dimensional massive sextic-linear semi-Dirac operators*.

# References {#sec.refs .unnumbered}

**[BSPP09]** S. Banerjee, R. R. P. Singh, V. Pardo, and W. E. Pickett, *Tight-Binding Modeling and Low-Energy Behavior of the Semi-Dirac Point*, Phys. Rev. Lett. **103** (2009), 016402, doi:10.1103/PhysRevLett.103.016402.

**[DPM08]** P. Dietl, F. Piéchon, and G. Montambaux, *New Magnetic Field Dependence of Landau Levels in a Graphenelike Structure*, Phys. Rev. Lett. **100** (2008), 236405, doi:10.1103/PhysRevLett.100.236405.

**[KA21]** D. Krejčiřík and P. R. S. Antunes, *Bound states in semi-Dirac semi-metals*, Phys. Lett. A **386** (2021), 126991, doi:10.1016/j.physleta.2020.126991, arXiv:2007.01643.

**[KMS53]** M. Kac, W. L. Murdock, and G. Szegő, *On the Eigen-Values of Certain Hermitian Forms*, J. Rational Mech. Anal. **2** (1953), 767-800, doi:10.1512/iumj.1953.2.52034.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Phys. **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.
