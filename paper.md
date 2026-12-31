---
title: "Two-state weak-coupling dichotomy, centered asymptotic law, and sharp logarithmic moment threshold for two-dimensional massive sextic-linear semi-Dirac operators"
author: "Michaël Perreault"
description: "Unconditional two-state weak-coupling dichotomy and centered two-term Birman-Schwinger asymptotics for 2D massive sextic-linear semi-Dirac operators under a finite x^2 log(2+|x|) + y^2 moment, plus an explicit counterexample proving sharpness of the logarithmic exponent 1, with Lean 4 formalization and pure-Python verification."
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
header_title: "Two-state sextic-linear semi-Dirac edge"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove an exact weak-coupling spectral dichotomy for the two-dimensional massive sextic-linear semi-Dirac operator $H(v) = (-i\partial_x)^3 \sigma_x - i\partial_y \sigma_y + D\sigma_z - v U(x, y) I$ on $L^2(\mathbb{R}^2; \mathbb{C}^2)$ with $D > 0$. For any bounded, nonnegative, nonzero potential $U$ satisfying $\iint_{\mathbb{R}^2} (1 + x^2 \log(2 + |x|) + y^2) U(x, y)\,dx\,dy < \infty$ with no spatial symmetry assumed, the upper-edge Birman-Schwinger eigenvalues satisfy $\mu_1(\varepsilon) = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0 + o(1)$, $\mu_2(\varepsilon) = C\log(1/\varepsilon) + b_1 + o(1)$, and $\sup_{0 < \varepsilon < D} \mu_3(\varepsilon) < \infty$, with translation-invariant closed-form constants $A, C, b_0, b_1$ driven by mass $M$ and centered variance $S = \iint (x-m)^2 U > 0$. For small $v > 0$, $(-D, 0]$ is empty and $(0, D)$ holds exactly two simple bound states: $\varepsilon_1(v) = A^3 v^3 (1 - 9Cv\log(1/(Av)) + 3b_0 v + o(v))$ and $\varepsilon_2(v) = e^{b_1/C} e^{-1/(Cv)}(1 + o(1))$. We further construct a bounded $y$-compactly supported counterexample satisfying $\iint x^2 (\log(2 + |x|))^p U < \infty$ for all $p < 1$ whose odd-pair Kac-Murdock-Szegő block drives every $\mu_n(\varepsilon) \to \infty$, proving sharpness of the logarithmic exponent $1$. Core algebraic, matrix, and inversion lemmas are formalized in Lean 4 without `sorry`, with pure-Python verification.

**Keywords.** semi-Dirac operator, sextic-linear dispersion, weak coupling, Birman-Schwinger principle, logarithmic moment threshold, Kac-Murdock-Szegő matrix, Lean 4.

**MSC 2020.** 81Q10, 35P15, 47A55.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822447](https://doi.org/10.5281/zenodo.25822447). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

In nonrelativistic quantum mechanics, Simon [Sim76] established that a weak attractive scalar potential $-v U$ ($v > 0$) binds at least one state at the bottom of the continuous spectrum in dimensions one and two, with quadratic scaling $v^2$ in one dimension and exponential scaling $e^{-1/(c v)}$ in two dimensions, refined to exact expansions and coupling thresholds by Klaus [Kla77] and Klaus and Simon [KS80]. When the kinetic symbol becomes anisotropic, as in two-dimensional semi-Dirac quasiparticles discovered in merged honeycomb lattices and $\mathrm{TiO}_2/\mathrm{VO}_2$ heterostructures by Dietl, Piéchon, and Montambaux [DPM08] and Banerjee, Singh, Pardo, and Pickett [BSPP09], the threshold density of states changes fundamentally. Related semi-Dirac bound-state models with a gap parameter inside $\sigma_x$ were studied by Krejčiřík and Antunes [KA21], while quantitative scalar kinetic-energy integrability criteria were developed by Hoang, Hundertmark, Richter, and Vugalter [HHRV23] and higher-order virtual-level mechanisms were analyzed by Arazy and Zelenko [AZ05].

Here we investigate the two-dimensional massive sextic-linear semi-Dirac Hamiltonian on $L^2(\mathbb{R}^2; \mathbb{C}^2)$:
$$H(v) = H_0 - v U(x, y) I, \qquad H_0 = (-i\partial_x)^3 \sigma_x - i\partial_y \sigma_y + D\sigma_z, \qquad D > 0,$$
where $\sigma_x, \sigma_y, \sigma_z$ are the Pauli matrices, $I$ is the $2 \times 2$ identity matrix, and $H_0$ is self-adjoint on the domain $\mathcal{D}(H_0) = \{f \in L^2(\mathbb{R}^2; \mathbb{C}^2) : k_x^3 \hat{f}, k_y \hat{f} \in L^2(\mathbb{R}^2; \mathbb{C}^2)\}$. In momentum space $k = (t, u) \equiv (k_x, k_y)$, the symbol $H_0(k) = t^3 \sigma_x + u \sigma_y + D \sigma_z$ squares to $(D^2 + t^6 + u^2) I$, giving energy bands $\pm\sqrt{D^2 + k_x^6 + k_y^2}$ and essential spectrum $\sigma_{\mathrm{ess}}(H_0) = (-\infty, -D] \cup [D, \infty)$ with spectral gap $(-D, D)$.

Unlike the massive quadratic-linear semi-Dirac operator ($k_x^4 + k_y^2$), where only the rank-one constant channel diverges at the upper band edge $+D$ ($s^{-1/4}$), flattening the $x$-dispersion to $k_x^6$ elevates the Birman-Schwinger kernel at $E = D - \varepsilon$ ($\varepsilon \to 0^+$) to **two distinct divergent channels**: an algebraic channel of order $\varepsilon^{-1/3}$ along the mass vector $g = \sqrt{U}$ and a logarithmic channel of order $\log(1/\varepsilon)$ along the centered dipole vector $h = (x - m)\sqrt{U}$. Remarkably, these two channels interact at subleading order through the exact centered variance $S = \iint (x - m)^2 U$, so an uncentered naive expansion fails under spatial translation $x \mapsto x + x_0$. Moreover, isolating the bounded remainder of the second channel requires a finite logarithmic spatial moment $\iint x^2 \log(2 + |x|) U < \infty$ beyond the standard finite second moment.

```{=latex}
\needspace{6\baselineskip}
\begin{theorem}[Exact two-state dichotomy and centered two-term law]\label{thm.dichotomy}
Let $D > 0$ and let $U \in L^\infty(\mathbb{R}^2)$ be real-valued, nonnegative, and nonzero, with $0 < M := \iint_{\mathbb{R}^2} U(x, y)\,dx\,dy < \infty$ and finite centered moment
\[\iint_{\mathbb{R}^2} \bigl(1 + x^2 \log(2 + |x|) + y^2\bigr) U(x, y)\,dx\,dy < \infty,\]
without any spatial symmetry assumption on $U$. Define the equivariant center $m$ (which transforms as $m \mapsto m + x_0$ under spatial translation $x \mapsto x + x_0$), the translation-invariant centered variance $S$, and the translation-invariant leading constants $A, C$ by
\[m := \frac{1}{M} \iint_{\mathbb{R}^2} x U(x, y)\,dx\,dy, \qquad S := \iint_{\mathbb{R}^2} (x - m)^2 U(x, y)\,dx\,dy > 0,\]
\[A := \frac{D M (2D)^{-1/3} B(1/6, 1/3)}{6\pi}, \qquad C := \frac{D S}{6\pi}.\]
Let $z := x - m$ and define the translation-invariant finite constants
\[b_0 := -C \log\Bigl(\frac{2}{D}\Bigr) + \frac{2D}{M} \iint_{\mathbb{R}^2} \frac{|\hat{U}(t, u)|^2 - M^2 + M S t^2 \mathbf{1}_{|t| < 1}}{t^6 + u^2}\,\frac{dt\,du}{(2\pi)^2},\]
\[b_1 := C \log\Bigl(\frac{2}{D}\Bigr) + \frac{2D}{S} \iint_{\mathbb{R}^2} \frac{|\widehat{z U}(t, u)|^2 - S^2 t^2 \mathbf{1}_{|t| < 1}}{t^6 + u^2}\,\frac{dt\,du}{(2\pi)^2},\]
where both momentum integrals converge absolutely after sign averaging $(t, u) \mapsto (\pm t, \pm u)$. For $E = D - \varepsilon$ ($\varepsilon \in (0, D)$), the descending positive eigenvalues $\mu_1(\varepsilon) \ge \mu_2(\varepsilon) \ge \mu_3(\varepsilon) \ge \cdots$ of the Birman-Schwinger operator $K(E) := \sqrt{U}(H_0 - E)^{-1}\sqrt{U}$ obey, as $\varepsilon \to 0^+$,
\[\begin{gathered}
\mu_1(\varepsilon) = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0 + o(1), \qquad \mu_2(\varepsilon) = C\log(1/\varepsilon) + b_1 + o(1), \\
\sup_{\varepsilon \in (0, D)} \mu_3(\varepsilon) < \infty.
\end{gathered}\]
Consequently, for all sufficiently small $v > 0$, $H(v)$ has no eigenvalues in $(-D, 0]$ and possesses exactly two simple discrete eigenvalues $E_1(v) < E_2(v)$ in $(0, D)$, whose binding energies $\varepsilon_j(v) := D - E_j(v)$ satisfy as $v \to 0^+$:
\[\varepsilon_1(v) = A^3 v^3 \Bigl(1 - 9 C v \log\frac{1}{A v} + 3 b_0 v + o(v)\Bigr), \qquad \varepsilon_2(v) = e^{b_1 / C} e^{-1 / (C v)} (1 + o(1)),\]
while every higher state $j \ge 3$ has a strictly positive coupling threshold $v_{c,j} > 0$.
\end{theorem}
```

<!-- statement
id: thm-dichotomy
label: PROVED
-->

Our second theorem proves that the logarithmic factor $\log(2 + |x|)$ in the moment hypothesis of Theorem \ref{thm.dichotomy} cannot be weakened to $(\log(2 + |x|))^p$ for any $p < 1$, even when $U$ is bounded and compactly supported in $y$.

```{=latex}
\begin{theorem}[Sharpness of logarithmic moment exponent $1$]\label{thm.sharpness}
For $j \ge 1$, set $T_j := 16^j$, $R_j := \exp(T_j)$, and $a_j := j / T_j$. Define the bounded potential
\[\begin{gathered}
U(x, y) := \sum_{j=1}^\infty \frac{a_j}{2 R_j^2} \bigl(\mathbf{1}_{Q_j^+}(x, y) + \mathbf{1}_{Q_j^-}(x, y)\bigr), \\
Q_j^\pm := [\pm R_j - 1/2, \pm R_j + 1/2] \times [-1/2, 1/2].
\end{gathered}\]
Then $U \in L^\infty(\mathbb{R}^2)$, $U \ge 0$, $U$ is supported in $\{|y| \le 1/2\}$ with $0 < \iint U < \infty$, and
\[\iint_{\mathbb{R}^2} x^2 \bigl(\log(2 + |x|)\bigr)^p U(x, y)\,dx\,dy < \infty \quad \text{for every } p < 1,\]
while the integral diverges at $p = 1$. Yet for every $n \ge 1$, the $n$-th Birman-Schwinger eigenvalue satisfies $\lim_{\varepsilon \to 0^+} \mu_n(\varepsilon) = +\infty$. Consequently, for every sufficiently small $v > 0$, $H(v)$ possesses infinitely many discrete eigenvalues inside $(0, D)$.
\end{theorem}
```

<!-- statement
id: thm-sharpness
label: PROVED
-->

Sections 2 and 3 prove Theorem \ref{thm.dichotomy} via momentum-space compactness, Birman-Schwinger monotonicity, and a centered rank-two Schur complement reduction. Section 4 proves Theorem \ref{thm.sharpness} by reducing the odd-difference pair subspace on a single linear hyperplane to the Kac-Murdock-Szegő matrix $[4^{-|i-j|}] \ge \frac{1}{3} I$. Section 5 summarizes the pure-Python verification and the Lean 4 formalization of the finite algebraic, matrix, and asymptotic inversion cores.

# Birman-Schwinger Reduction and Compactness {#sec.bs}

Throughout, we normalize the two-dimensional Fourier transform by
$$\hat{f}(t, u) := \iint_{\mathbb{R}^2} e^{-i(t x + u y)} f(x, y)\,dx\,dy, \qquad \langle f, g \rangle_{L^2(\mathbb{R}^2)} = \iint_{\mathbb{R}^2} \overline{\hat{f}(t, u)} \hat{g}(t, u)\,\frac{dt\,du}{(2\pi)^2}.$$
Set $W := \sqrt{U} \in L^2(\mathbb{R}^2) \cap L^\infty(\mathbb{R}^2)$ and $q(t, u) := t^6 + u^2$. For any $E \in (-D, D)$, put $s := D^2 - E^2 > 0$. In Fourier space, $(H_0 - E)^{-1}$ acts as multiplication by the Hermitian matrix symbol
$$(H_0(t, u) - E I)^{-1} = \frac{1}{q(t, u) + s} \begin{pmatrix} D + E & t^3 - i u \\ t^3 + i u & -D + E \end{pmatrix}.$$
Accordingly, the Birman-Schwinger operator $K(E) := W (H_0 - E)^{-1} W$ on $L^2(\mathbb{R}^2; \mathbb{C}^2)$ decomposes into $2 \times 2$ blocks $K(E) = (K_{ab}(E))_{a,b \in \{1,2\}}$.

```{=latex}
\begin{lemma}[Essential spectrum and compactness]\label{lem.compact}
Under the hypotheses of Theorem \ref{thm.dichotomy}:
\begin{enumerate}[label=(\arabic*)]
\item $\sigma_{\mathrm{ess}}(H(v)) = (-\infty, -D] \cup [D, \infty)$ for every $v \in \mathbb{R}$.
\item For every $E \in (-D, D)$, $K(E)$ is a compact self-adjoint operator on $L^2(\mathbb{R}^2; \mathbb{C}^2)$.
\item As $\varepsilon = D - E \to 0^+$, the off-diagonal blocks $K_{12}(E), K_{21}(E)$ converge in Hilbert-Schmidt norm to compact operators $K_{12}(D), K_{21}(D)$, while $\|K_{22}(E)\| = O(\varepsilon^{2/3}) \to 0$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-compact
label: PROVED
-->

*Proof of Lemma \ref{lem.compact}.* For any $E \in (-D, D)$ and $k = (t, u)$, $|(H_0(k) - E I)^{-1}| \to 0$ as $|k| \to \infty$ because $(H_0(k) + E I)/(t^6 + u^2 + s) = (t^3 \sigma_x + u\sigma_y + D\sigma_z + E I)/(t^6+u^2+s) = O((|t|^3+|u|)^{-1})$. Since $U \in L^1(\mathbb{R}^2) \cap L^\infty(\mathbb{R}^2)$, decomposing the resolvent multiplier into $|k| \le R$ and $|k| > R$ shows that $W (H_0 - E)^{-1}$ is the operator-norm limit of finite-measure Hilbert-Schmidt cutoffs, hence compact. Thus $v U (H_0 - E)^{-1}$ is compact for every $v \in \mathbb{R}$, so $\sigma_{\mathrm{ess}}(H(v)) = \sigma_{\mathrm{ess}}(H_0) = (-\infty, -D] \cup [D, \infty)$ by Weyl's theorem. Self-adjointness of $K(E)$ follows from the symmetry of $(H_0(k) - E I)^{-1}$ for real $E \in (-D, D)$.

For part (3), write the off-diagonal multiplier $m_{12}(t, u; s) := (t^3 - iu)/(t^6 + u^2 + s)$ as $m_{\mathrm{low}} + m_{\mathrm{high}}$, supported on $\{q(t, u) < 1\}$ and $\{q(t, u) \ge 1\}$ respectively. Using the anisotropic radial variable $r = \max(|t|, |u|^{1/3})$, we have $r^6 \le q(t, u) \le 2r^6$, so $\{q < 1\} \subset \{r < 1\}$ and $\{q \ge 1\} \subset \{r \ge 2^{-1/6}\}$; moreover the Jacobian obeys $dt\,du \lesssim r^3\,dr$ and $|m_{12}| \le (|t|^3 + |u|)/r^6 \le 2 r^{-3}$. Thus $\iint_{q < 1} |m_{\mathrm{low}}| \lesssim \int_0^1 r^{-3} r^3\,dr < \infty$ uniformly in $s \ge 0$, so its inverse Fourier transform $\check{m}_{\mathrm{low}}$ satisfies $\|\check{m}_{\mathrm{low}}\|_{L^\infty} \le (2\pi)^{-2} \|m_{\mathrm{low}}\|_{L^1}$, making $\|W m_{\mathrm{low}}(D) W\|_{\mathrm{HS}} \le M \|\check{m}_{\mathrm{low}}\|_{L^\infty} < \infty$. On $\{q \ge 1\}$, $\iint_{q \ge 1} |m_{\mathrm{high}}|^2 \lesssim \int_{2^{-1/6}}^\infty r^{-6} r^3\,dr < \infty$ uniformly in $s \ge 0$, so $\|W m_{\mathrm{high}}(D) W\|_{\mathrm{HS}} \le (2\pi)^{-1} \|U\|_{L^\infty}^{1/2} M^{1/2} \|m_{\mathrm{high}}\|_{L^2} < \infty$. By dominated convergence as $s \to 0^+$, $K_{12}(E)$ and $K_{21}(E) = K_{12}(E)^*$ converge in Hilbert-Schmidt norm. Finally, $K_{22}(E) = (-D + E) W (q + s)^{-1} W = -\varepsilon W (q + s)^{-1} W$. Since $\|(q + s)^{-1}\|_{L^1(\mathbb{R}^2)} = O(s^{-1/3}) = O(\varepsilon^{-1/3})$, the $L^1$ multiplier estimate yields $\|W (q+s)^{-1} W\|_{\mathrm{HS}} \le M (2\pi)^{-2} \|(q+s)^{-1}\|_{L^1} = O(\varepsilon^{-1/3})$. Multiplying by $\varepsilon$ gives $\|K_{22}(E)\| = O(\varepsilon^{2/3}) \to 0$. $\square$

Next we connect the eigenvalues of $H(v)$ in $(-D, D)$ to the positive spectrum of $K(E)$ and exclude the lower half-gap $(-D, 0]$ at weak coupling.

```{=latex}
\begin{lemma}[Birman-Schwinger equivalence, monotonicity, and lower-gap exclusion]\label{lem.bs_flow}
Let $v > 0$ and $E \in (-D, D)$.
\begin{enumerate}[label=(\arabic*)]
\item $E$ is an eigenvalue of $H(v)$ of multiplicity $m$ if and only if $1/v$ is an eigenvalue of $K(E)$ of multiplicity $m$.
\item On the orthogonal complement of $\ker W \oplus \ker W$, $E \mapsto K(E)$ is strictly increasing in operator sense on $(-D, D)$, and every positive eigenvalue branch $\mu_j(E)$ of $K(E)$ is continuous and strictly increasing in $E \in (-D, D)$.
\item For all $E \in (-D, 0]$, the positive part $K_+(E)$ satisfies $\|K_+(E)\| \le \|U\|_{L^\infty} / D$. Consequently, if $0 < v < D / \|U\|_{L^\infty}$, $H(v)$ has no eigenvalues in $(-D, 0]$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-bs-flow
label: PROVED
-->

*Proof of Lemma \ref{lem.bs_flow}.* Part (1) is the standard Birman-Schwinger principle for bounded relatively compact perturbations $-v W^2$. For part (2), differentiating $K(E) = W(H_0 - E)^{-1}W$ in $E \in (-D, D)$ gives
$$\langle \Phi, K'(E) \Phi \rangle = \|(H_0 - E)^{-1} W \Phi\|_{L^2}^2 > 0$$
whenever $W\Phi \ne 0$, which yields strict monotonicity of each positive eigenvalue $\mu_j(E)$ by the Courant-Fischer min-max principle. For part (3), when $E \le 0$, the negative spectral projection $\Pi_-$ of $H_0$ satisfies $H_0 \Pi_- \le -D \Pi_-$, so $(H_0 - E)^{-1} \Pi_- \le 0$, whereas the positive projection $\Pi_+$ satisfies $H_0 \Pi_+ \ge D \Pi_+$, so $0 \le (H_0 - E)^{-1} \Pi_+ \le (D - E)^{-1} \Pi_+ \le D^{-1} \Pi_+$. Sandwiching by $W$ yields $K(E) \le D^{-1} W^2 \le (\|U\|_{L^\infty} / D) I$. Hence for $v \|U\|_{L^\infty} < D$, $1/v > \mu_1(E)$ for all $E \in (-D, 0]$, leaving $(-D, 0]$ free of discrete spectrum. $\square$

# Centered Rank-Two Schur Analysis and Proof of Theorem 1.1 {#sec.thm1}

We first evaluate the exact leading infrared integrals for $q(t, u) = t^6 + u^2$ and $s = D^2 - E^2 = 2D\varepsilon - \varepsilon^2$.

```{=latex}
\begin{lemma}[Anisotropic infrared integrals]\label{lem.integrals}
For every $s > 0$,
\[\iint_{\mathbb{R}^2} \frac{1}{t^6 + u^2 + s}\,\frac{dt\,du}{(2\pi)^2} = \frac{B(1/6, 1/3)}{12\pi} s^{-1/3},\]
\[\int_{-1}^{1} \int_{-\infty}^{\infty} \frac{t^2}{t^6 + u^2 + s}\,\frac{dt\,du}{(2\pi)^2} = \frac{1}{6\pi} \mathrm{asinh}(s^{-1/2}) = \frac{1}{12\pi} \log\Bigl(\frac{4}{s}\Bigr) + O(s) \qquad (s \to 0^+).\]
\end{lemma}
```

<!-- statement
id: lem-integrals
label: PROVED
-->

*Proof of Lemma \ref{lem.integrals}.* Integrating $u \in \mathbb{R}$ first gives $\int_{\mathbb{R}} (t^6 + u^2 + s)^{-1}\,du = \pi (t^6 + s)^{-1/2}$. For the first integral, scaling $t = s^{1/6}\tau$ and substituting $w = \tau^6$ ($d\tau = \frac{1}{6} w^{-5/6}\,dw$) yields
$$\frac{\pi}{4\pi^2} \cdot 2 s^{-1/3} \int_0^\infty \frac{d\tau}{\sqrt{\tau^6 + 1}} = \frac{s^{-1/3}}{2\pi} \cdot \frac{1}{6} \int_0^\infty w^{-5/6} (1 + w)^{-1/2}\,dw = \frac{B(1/6, 1/3)}{12\pi} s^{-1/3}.$$
For the second integral, substituting $w = t^3 / \sqrt{s}$ ($dw = 3 t^2 s^{-1/2}\,dt$) gives
$$\frac{1}{2\pi} \int_0^1 \frac{t^2}{\sqrt{t^6 + s}}\,dt = \frac{1}{6\pi} \int_0^{s^{-1/2}} \frac{dw}{\sqrt{w^2 + 1}} = \frac{1}{6\pi} \mathrm{asinh}(s^{-1/2}).$$
Since $\mathrm{asinh}(x) = \log(x + \sqrt{x^2 + 1}) = \log(2x) + O(x^{-2})$ as $x \to \infty$, we obtain $\frac{1}{12\pi}\log(4/s) + O(s)$. $\square$

Let $g := W = \sqrt{U}$ and note $S = \iint (x - m)^2 U > 0$: indeed, if $S = 0$, then $U = 0$ almost everywhere on $\mathbb{R}^2 \setminus \{x = m\}$, contradicting $M > 0$ since $\{x = m\}$ has Lebesgue measure zero. Define the orthonormal upper-spinor vectors in $L^2(\mathbb{R}^2)$:
$$e_1 := \frac{g}{\sqrt{M}}, \qquad e_2 := \frac{z g}{\sqrt{S}} \quad (z := x - m), \qquad \langle e_1, e_2 \rangle = \frac{1}{\sqrt{MS}} \iint_{\mathbb{R}^2} (x - m) U = 0.$$
Let $P := |e_1\rangle\langle e_1|$, $Q := I - P$, $P_2 := |e_2\rangle\langle e_2|$, and $Q' := I - P - P_2$ on the upper spinor component $L^2(\mathbb{R}^2)$. Let $T_{x_0, y_0} f(x, y) := f(x - x_0, y - y_0)$ be spatial translation. Under $U \mapsto T_{x_0, y_0} U$ and simultaneous translation of test vectors $(\phi, \psi) \mapsto (T_{x_0, y_0}\phi, T_{x_0, y_0}\psi)$, $[H_0, T_{x_0, y_0}] = 0$ yields $T_{x_0, y_0} K_U(E) T_{x_0, y_0}^* = K_{T_{x_0, y_0} U}(E)$, while $m \mapsto m + x_0$. Writing $z := x - m$ and $z' := x' - m$, and defining the centered Fourier amplitude $\tilde{\Phi}_\phi(t, u) := \iint e^{-i(t z + u y)} W(x, y)\phi(x, y)\,dx\,dy$ (so $\widehat{W\phi}(t, u) = e^{-i t m} \tilde{\Phi}_\phi(t, u)$), all matrix elements $\langle \phi, K_{11}(E) \psi \rangle$ depend only on $(z, y)$ and are manifestly translation-invariant.

```{=latex}
\begin{lemma}[Centered rank-two asymptotics and Schur stability]\label{lem.rank2_decomp}
Under the moment hypothesis $\iint_{\mathbb{R}^2} (1 + x^2\log(2+|x|) + y^2) U < \infty$, as $\varepsilon = D - E \to 0^+$ ($s = 2D\varepsilon - \varepsilon^2$):
\begin{enumerate}[label=(\arabic*)]
\item Diagonal limits: $\langle e_1, K_{11}(E) e_1 \rangle = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0 + o(1)$ and $\langle e_2, K_{11}(E) e_2 \rangle = C\log(1/\varepsilon) + b_1 + o(1)$, with $b_0, b_1$ finite.
\item Channel decoupling: $\|Q K_{11}(E) e_1\| = o(\varepsilon^{-1/6})$ and $\|Q' K_{11}(E) e_2\| = o(\sqrt{\log(1/\varepsilon)})$.
\item Bounded complement: $\sup_{\varepsilon \in (0, D)} \|Q' K_{11}(E) Q'\| < \infty$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-rank2-decomp
label: PROVED
-->

*Proof of Lemma \ref{lem.rank2_decomp}.* **Step 1: Diagonal $e_1$.** By Plancherel and Lemma \ref{lem.integrals}, using $D + E = 2D - \varepsilon$ and $s^{-1/3} = (2D\varepsilon)^{-1/3}(1 + O(\varepsilon))$,
$$(D + E) M \iint_{\mathbb{R}^2} \frac{1}{t^6 + u^2 + s}\,\frac{dt\,du}{(2\pi)^2} = A\varepsilon^{-1/3} + O(\varepsilon^{2/3}).$$
Subtracting this from $\langle e_1, K_{11}(E) e_1 \rangle = \frac{D+E}{M} \iint \frac{|\hat{U}(t, u)|^2}{t^6 + u^2 + s}\,\frac{dt\,du}{(2\pi)^2}$ and adding back the strip subtraction $(D+E)S \iint_{|t|<1} \frac{t^2}{t^6+u^2+s}\,\frac{dt\,du}{(2\pi)^2} = C\log(1/\varepsilon) + C\log(2/D) + O(\varepsilon\log(1/\varepsilon))$ (by Lemma \ref{lem.integrals} with $4/s = 2/(D\varepsilon)(1+O(\varepsilon))$) leaves
$$\frac{D+E}{M} \iint_{\mathbb{R}^2} \frac{|\hat{U}(t, u)|^2 - M^2 + M S t^2 \mathbf{1}_{|t| < 1}}{t^6 + u^2 + s}\,\frac{dt\,du}{(2\pi)^2}.$$
By the discrete-sum identity generalized to integrals (formalized in finite form by Lemma \ref{lem.lean_core}(1)), $\iint\iint (z - z')^2 U(x,y) U(x',y') = 2 M S$. Since $(t^6 + u^2 + s)^{-1}$ is separately even in $t$ and in $u$, averaging $(t, u) \mapsto (\pm t, \pm u)$ replaces $|\hat{U}(t,u)|^2 - M^2 + M S t^2 \mathbf{1}_{|t|<1}$ by
$$\begin{aligned}\iint_{\mathbb{R}^4} U(x,y) U(x',y') \Bigl[&\cos\bigl(t(z - z')\bigr)\cos\bigl(u(y - y')\bigr) - 1 \\ &+ \frac{1}{2} t^2 (z - z')^2 \mathbf{1}_{|t|<1}\Bigr]\,dx\,dy\,dx'\,dy'.\end{aligned}$$
Put $d := z - z'$ and $\Delta y := y - y'$. Split the bracket into $(\cos(td) - 1 + \frac{1}{2} t^2 d^2 \mathbf{1}_{|t|<1}) + \cos(td)(\cos(u \Delta y) - 1)$. Using $|\cos(td) - 1 + \frac{1}{2}t^2 d^2| \le \min(2 + \frac{1}{2} t^2 d^2, \frac{1}{24} t^4 d^4)$ on $|t| < 1$ and integrating $u \in \mathbb{R}$ gives $\int_{|t|<1} |t|^{-3} \min(t^4 d^4, t^2 d^2)\,dt \lesssim 1 + d^2 \log(2 + |d|)$, while $|t| \ge 1$ integrates to $O(1)$. For the $y$-part, $\int_{\mathbb{R}} (1 - \cos(u \Delta y))(t^6 + u^2)^{-1}\,du = \pi |t|^{-3}(1 - e^{-|t|^3 |\Delta y|})$, whose $t$-integral scales as $|\Delta y|^{2/3} \le 1 + |\Delta y|^2$. Thus dominated convergence applies as $s \to 0^+$ under $\iint (1 + x^2\log(2+|x|) + y^2) U < \infty$, giving $\langle e_1, K_{11}(E) e_1 \rangle = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0 + o(1)$.

**Step 2: Diagonal $e_2$.** Since $\iint z U = 0$, the centered transform $\widetilde{zU}(t, u) := \iint e^{-i(tz+uy)} z U = e^{i t m} \widehat{zU}(t, u)$ obeys $|\widetilde{zU}| = |\widehat{zU}|$ and $\widetilde{zU}(t, u) = -i t S + R_1(t, u) - i R_2(t, u)$, where $R_1(t, u) = \iint (\cos(tz+uy) - 1) z U$ and $R_2(t, u) = \iint (\sin(tz+uy) - t z) z U$. Expanding $|\widetilde{zU}|^2 - S^2 t^2 \mathbf{1}_{|t|<1}$ and separating the strip integral $(D+E)S \iint_{|t|<1} \frac{t^2}{t^6+u^2+s} = C\log(1/\varepsilon) + C\log(2/D) + o(1)$, we bound each piece at $s = 0$ on $|t| < 1$ (since $|\widetilde{zU}|^2 \le (\iint U)(\iint z^2 U) = M S$ bounds the $|t| \ge 1$ strip by $M S (t^6 + u^2)^{-1} \in L^1(|t| \ge 1)$). The cross term $2 t S R_2(t, u)$ after $u$-even averaging retains only $2 t S \iint (\sin(tz)\cos(uy) - t z) z U$. Retaining the outer factor $z$, using $|\sin(tz) - tz| \le c |tz|\min(1, t^2 z^2)$ yields $\int_0^1 t^{-1} z^2 \min(1, t^2 z^2)\,dt \lesssim z^2\log(2+|z|)$, while $|t z \sin(tz)| (1 - \cos(uy)) \le t^2 z^2 (1 - \cos(uy))$ integrates in $u$ and $t$ to $z^2 \log(2 + |y|)$. Splitting $|y| \le (2+|z|)^2$ and $|y| > (2+|z|)^2$ gives $z^2 \log(2+|y|) \lesssim z^2\log(2+|z|) + y^2$, integrable against $U$. For $R_1^2 + R_2^2$, Cauchy-Schwarz against $z^2 U$ combined with $\min(1, t^2 z^2)(1 - e^{-2|t|^3|y|}) |t|^{-3}$ cut at $|t| = |y|^{-1/3}$ bounds the $(z, y)$ cross-loss by $z^2 \log(2+|y|) + 1 + y^2$. Hence dominated convergence yields $\langle e_2, K_{11}(E) e_2 \rangle = C\log(1/\varepsilon) + b_1 + o(1)$.

**Step 3: Decoupling $Q K_{11}(E) e_1 = o(\varepsilon^{-1/6})$.** For any $\psi \in Q L^2(\mathbb{R}^2)$ with $\|\psi\| = 1$, $\langle g, \psi \rangle = 0$ gives $\tilde{\Phi}_\psi(t, u) = \iint (e^{-i(tz+uy)} - 1) g\psi$. Split $\tilde{\Phi}_g(t, u) = M + (\tilde{\Phi}_g(t, u) - M)$. For the $\tilde{\Phi}_g - M$ term, Cauchy-Schwarz gives $|\tilde{\Phi}_g - M|^2 \le M \iint U |e^{-i(tz+uy)} - 1|^2$ and $|\tilde{\Phi}_\psi|^2 \le \iint U |e^{-i(tz+uy)} - 1|^2$, whose integrals against $(t^6 + u^2 + s)^{-1}$ are both $O(\log(1/s))$ since $|e^{-i(tz+uy)} - 1|^2 \lesssim \min(1, t^2 z^2 + u^2 y^2)$; hence this contribution is $O(\log(1/s)) = o(s^{-1/6})$. For the $M$ term, separate evenness in $t$ and $u$ of $(t^6 + u^2 + s)^{-1}$ replaces $\overline{e^{-i(tz+uy)} - 1} = e^{i(tz+uy)} - 1$ by $\cos(tz)\cos(uy) - 1$. Put $G_{\mathrm{cos}}(t, u) := (\iint U(x,y) |\cos(tz)\cos(uy) - 1|^2\,dx\,dy)^{1/2}$. Because $|\cos(tz)\cos(uy) - 1|^2 \le 4\min(1, t^4 z^4) + 4\min(1, u^4 y^4)$, integrating against $(t^6+u^2)^{-1}$ yields $\iint G_{\mathrm{cos}}^2 (t^6+u^2)^{-1}\,dt\,du \lesssim \iint (1 + z^2 + y^2) U < \infty$. Splitting $\mathbb{R}^2$ into $\{q < r^6\}$ and $\{q \ge r^6\}$ and applying Cauchy-Schwarz on $\{q < r^6\}$ gives
$$\bigl|\langle \psi, K_{11}(E) e_1 \rangle\bigr| \le C_0 s^{-1/6} \Bigl(\iint_{q < r^6} \frac{G_{\mathrm{cos}}^2}{q}\,\frac{dt\,du}{(2\pi)^2}\Bigr)^{1/2} + O\bigl(\log(1/s)\bigr) + O_r(1),$$
so sending $s \to 0^+$ and then $r \to 0^+$ proves $\|Q K_{11}(E) e_1\| = o(\varepsilon^{-1/6})$.

**Step 4: Bounded complement $Q' K_{11}(E) Q'$ and $Q' K_{11}(E) e_2 = o(\sqrt{\log(1/\varepsilon)})$.** Split the $(t, u)$ momentum integral of $Q' K_{11}(E) Q'$ into $\{|t| \ge 1\}$ and $\{|t| < 1\}$. On $\{|t| \ge 1\}$, using the unsubtracted amplitude $\tilde{\Phi}_\psi(t, u) = \iint e^{-i(tz+uy)} g\psi$ and $\iint_{|t|\ge 1} (t^6 + u^2)^{-1}\,dt\,du = \pi$, Cauchy-Schwarz gives $\|Q' K_{11}(E) Q'|_{\{|t|\ge 1\}}\|_{\mathrm{HS}} \le 2DM$. On $\{|t| < 1\}$, for any $\psi \in Q' L^2(\mathbb{R}^2)$, both $\langle g, \psi \rangle = 0$ and $\langle z g, \psi \rangle = 0$ allow us to subtract $1 - i t z$:
$$\begin{aligned}\tilde{\Phi}_\psi(t, u) = \iint \bigl[&\bigl(\cos(tz)\cos(uy) - 1\bigr) - \sin(tz)\sin(uy) \\ &- i\bigl(\sin(tz)\cos(uy) - t z\bigr) - i\cos(tz)\sin(uy)\bigr] g\psi.\end{aligned}$$
All four bracketed kernels are square-integrable against $U(x, y) (t^6 + u^2)^{-1}\,dt\,du\,dx\,dy$ over $\{|t| < 1\}$: specifically, $\cos(tz)\cos(uy) - 1$ is bounded by $O(1 + z^2 + y^2)$ as in Step 3; for $|\sin(tz)\sin(uy)|^2 \le t^2 z^2 \min(1, u^2 y^2)$, integrating $u$ gives $\int_{\mathbb{R}} \min(1, u^2 y^2)(t^6 + u^2)^{-1}\,du \lesssim \min(|y|, |t|^{-3})$, whose integral against $t^2\,dt$ on $\{|t| < 1\}$ (split at $|t| = |y|^{-1/3}$) is $\lesssim 1 + \log(2 + |y|)$, contributing $\lesssim z^2(1 + \log(2+|y|)) \lesssim 1 + z^2\log(2+|z|) + y^2$; for $|\sin(tz)\cos(uy) - t z|^2 \le 2|\sin(tz) - tz|^2 + 2 t^2 z^2 (1 - \cos(uy))^2$, the bound $|\sin(tz) - tz|^2 \le c t^2 z^2 \min(1, t^4 z^4)$ integrates on $\{|t| < 1\}$ to $\lesssim z^2 \log(2 + |z|)$, while $(1 - \cos(uy))^2 \le 2(1 - \cos(uy))$ integrates against $t^2 z^2(t^6+u^2)^{-1}$ to $\lesssim z^2 \log(2 + |y|)$; and $|\cos(tz)\sin(uy)|^2 \le \min(1, u^2 y^2)$ integrates against $(t^6 + u^2)^{-1}$ on $\{|t| < 1\}$ to $\lesssim |y|^{2/3} \le 1 + y^2$. Combining $\{|t| < 1\}$ and $\{|t| \ge 1\}$ proves that $Q' K_{11}(E) Q'$ is uniformly bounded in Hilbert-Schmidt norm (and thus operator norm) by a constant $L_0 < \infty$ independent of $E \in (-D, D)$, and that $\sup_{\|\psi\|=1} \|\tilde{\Phi}_\psi\|_{L^2(\{|t|<1\}, q^{-1})} \le C_1 < \infty$. Finally, for $\psi \in Q' L^2$ with $\|\psi\| = 1$, the $\{|t| \ge 1\}$ part of $\langle \psi, K_{11}(E) e_2 \rangle$ is $O(1)$, while on $\{|t| < 1\}$ writing $\tilde{\Phi}_{e_2}(t, u) = -i t \sqrt{S} + R_{\mathrm{rem}}(t, u)/\sqrt{S}$ shows that the cross-term with $R_{\mathrm{rem}}$ is $O(1)$ by Cauchy-Schwarz (Step 2). On $\{|t| < 1\}$, pairing $-i t \sqrt{S}$ against $\tilde{\Phi}_\psi(t, u)$ in $L^2(\{|t| < 1\}, (q+s)^{-1})$ yields $O(1)$ from $\{q \ge r^6\} \cap \{|t| < 1\}$, while on $\{q < r^6\}$ the tail $\|\tilde{\Phi}_\psi\|_{L^2(\{q < r^6\}, q^{-1})}$ tends to $0$ uniformly in $\|\psi\| = 1$ as $r \to 0^+$ (by absolute integrability of the four majorants above) and $\iint_{q < r^6} t^2(q + s)^{-1}\,dt\,du = O(\log(1/\varepsilon))$. Applying Cauchy-Schwarz and sending $\varepsilon \to 0^+$ then $r \to 0^+$ proves $\|Q' K_{11}(E) e_2\| = o(\sqrt{\log(1/\varepsilon)})$. $\square$

*Proof of Theorem \ref{thm.dichotomy}.* Decompose $\mathcal{H} := \mathbb{C}^2 \otimes L^2(\mathbb{R}^2) = \mathcal{H}_2 \oplus \mathcal{H}_\perp$ with $\mathcal{H}_2 := \mathrm{span}(E_1, E_2)$, $E_1 = (e_1, 0)^T$, $E_2 = (e_2, 0)^T$, and $\mathcal{H}_\perp := (Q' L^2) \oplus L^2_{\mathrm{lower}}$. Let $P_{\mathcal{H}_2}$ and $\Pi_\perp := I - P_{\mathcal{H}_2}$ be the orthogonal projections. By Lemma \ref{lem.compact}(3) and Lemma \ref{lem.rank2_decomp}(3), $L_1 := \sup_{0 < \varepsilon < D} \|\Pi_\perp K(E) \Pi_\perp\| < \infty$. Since $\dim \mathcal{H}_2 = 2$, Courant-Fischer min-max yields $\mu_3(\varepsilon) \le \|\Pi_\perp K(E) \Pi_\perp\| \le L_1$ for all $\varepsilon \in (0, D)$.

Next, note that the direct coupling $K_{12}^{\mathrm{ch}}(E) := \langle E_1, K(E) E_2 \rangle = \langle e_2, Q K_{11}(E) e_1 \rangle^*$ satisfies $|K_{12}^{\mathrm{ch}}(E)| \le \|Q K_{11}(E) e_1\| = o(\varepsilon^{-1/6})$ by Lemma \ref{lem.rank2_decomp}(2) (indeed, when skewness $T = \iint z^3 U \ne 0$, $|K_{12}^{\mathrm{ch}}(E)|$ can grow logarithmically as $\log(1/\varepsilon)$). Put $k_1(\varepsilon) := \|\Pi_\perp K(E) E_1\| = o(\varepsilon^{-1/6})$ and $k_2(\varepsilon) := \|\Pi_\perp K(E) E_2\| = o(\sqrt{\log(1/\varepsilon)})$ (since $\|K_{21}(E)\| = O(1)$). Let $\alpha_1(\varepsilon) \ge \alpha_2(\varepsilon)$ be the eigenvalues of the $2 \times 2$ Ritz compression $P_{\mathcal{H}_2} K(E) P_{\mathcal{H}_2}$, and write $d_1(\varepsilon) := \langle E_1, K(E) E_1 \rangle$, $d_2(\varepsilon) := \langle E_2, K(E) E_2 \rangle$. Because $|K_{12}^{\mathrm{ch}}(E)|^2 = o(\varepsilon^{-1/3})$ while the diagonal gap $d_1(\varepsilon) - d_2(\varepsilon) \sim A\varepsilon^{-1/3}$, `schur_gap_bound` (Lemma \ref{lem.lean_core}(4)) gives $\alpha_1(\varepsilon) = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0 + o(1)$ and $\alpha_2(\varepsilon) = C\log(1/\varepsilon) + b_1 + o(1)$, and Courant-Fischer min-max on $\mathcal{H}_2$ gives the lower bounds $\mu_1(\varepsilon) \ge \alpha_1(\varepsilon)$ and $\mu_2(\varepsilon) \ge \alpha_2(\varepsilon)$.

For the matching upper bounds, for any $\mu > L_1$, Schur elimination of $\mathcal{H}_\perp$ reduces $(K(E) - \mu I)\Phi = 0$ (preserving eigenspace dimension) to $M_{\mathrm{eff}}(\mu; E) u = \mu u$ on $\mathcal{H}_2$, where
$$M_{\mathrm{eff}}(\mu; E) := P_{\mathcal{H}_2} K(E) P_{\mathcal{H}_2} + P_{\mathcal{H}_2} K(E) \Pi_\perp \bigl(\mu - \Pi_\perp K(E) \Pi_\perp\bigr)^{-1} \Pi_\perp K(E) P_{\mathcal{H}_2}.$$
Here the remainder $R_{\mathrm{eff}}(\mu; E) := M_{\mathrm{eff}}(\mu; E) - P_{\mathcal{H}_2} K(E) P_{\mathcal{H}_2}$ obeys the norm bound $\|R_{\mathrm{eff}}(\mu; E)\| \le (k_1^2 + k_2^2) / (\mu - L_1)$ and the entrywise bounds $|R_{\mathrm{eff}}(\mu; E)_{ab}| \le k_a k_b / (\mu - L_1)$ ($a, b \in \{1, 2\}$). At $\mu = \mu_1(\varepsilon) \ge \alpha_1(\varepsilon) \sim A\varepsilon^{-1/3}$, we have $\|R_{\mathrm{eff}}(\mu_1; E)\| = o(1)$, so the second eigenvalue of $M_{\mathrm{eff}}(\mu_1; E)$ is $\alpha_2(\varepsilon) + o(1) < \mu_1(\varepsilon)$; hence $\mu_1(\varepsilon)$ equals the simple top eigenvalue $\lambda_1(M_{\mathrm{eff}}(\mu_1; E))$, and `schur_gap_bound` gives $\mu_1(\varepsilon) = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0 + o(1)$. For the upper bound on $\mu_2(\varepsilon)$, restrict $K(E)$ to $E_1^\perp = \mathrm{span}(E_2) \oplus \mathcal{H}_\perp$: by codimension-one Courant-Fischer min-max, $\mu_2(\varepsilon) \le \lambda := \lambda_{\max}(K(E)|_{E_1^\perp})$. Since $\lambda \ge \mu_2(\varepsilon) \ge \alpha_2(\varepsilon) > L_1 + 1$ for small $\varepsilon > 0$, 1D Schur elimination of $\mathcal{H}_\perp$ gives
$$\lambda = d_2(\varepsilon) + \langle E_2, K(E) \Pi_\perp (\lambda - \Pi_\perp K(E) \Pi_\perp)^{-1} \Pi_\perp K(E) E_2 \rangle \le d_2(\varepsilon) + \frac{k_2(\varepsilon)^2}{\lambda - L_1} = C\log(1/\varepsilon) + b_1 + o(1)$$
because $k_2(\varepsilon)^2 / \log(1/\varepsilon) = o(1)$. Together with $\mu_2(\varepsilon) \ge \alpha_2(\varepsilon)$, this establishes $\mu_2(\varepsilon) = C\log(1/\varepsilon) + b_1 + o(1)$.

Since $\mu_1(D - \varepsilon) > \mu_2(D - \varepsilon) > L_1 \ge \mu_3(D - \varepsilon)$ holds strictly for all $\varepsilon \in (0, \varepsilon_0)$ (for $\varepsilon_0 > 0$ small enough), and $\mu_j(D - \varepsilon) \to +\infty$ ($j=1,2$), Lemma \ref{lem.bs_flow} shows that for all sufficiently small $v > 0$, $(-D, 0]$ is eigenvalue-free, $1/v$ lies strictly above $\sup_{0 < \varepsilon < D} \mu_3(\varepsilon)$ and crosses $\mu_1, \mu_2$ uniquely inside $(D - \varepsilon_0, D)$ where $\mu_1 > \mu_2$, yielding exactly two simple eigenvalues $E_1(v) < E_2(v)$ in $(0, D)$ and positive thresholds $v_{c,j} > 0$ for $j \ge 3$. Applying `cubic_log_inversion` and `exponential_inversion` (Lemma \ref{lem.lean_core}(5)-(6)) finishes the proof. $\square$

Figure \ref{fig.bs} illustrates both the translation-invariant convergence to $b_0, b_1$ (with bounded $\mu_3$) and the separation between the cubic ground state $\varepsilon_1(v)$ and the exponential excited state $\varepsilon_2(v)$.

![Birman-Schwinger plateau convergence and weak-coupling binding laws for centered, shifted, and asymmetric potentials.](figures/fig1_bs_asymptotics.pdf){#fig.bs width="96%"}

<!-- audio-description
Three-panel plot: panel (a) shows centered and shifted Gaussian Birman-Schwinger subleading residuals mu_1 - A eps^{-1/3} + C log(1/eps) and mu_2 - C log(1/eps) converging to b_0 = -1.0540 and b_1 = -0.0891 while mu_3 remains bounded; panel (b) shows the analogous plateau convergence to b_0 = 0.0459 and b_1 = -2.2452 for the asymmetric two-bump potential U_asym; panel (c) compares the cubic ground-state binding energy eps_1(v) against the exponential excited-state law eps_2(v) on a log-log scale.
-->

In panel (a) of Figure \ref{fig.bs} (centered and shifted Gaussian) and panel (b) (asymmetric two-bump $U_{\mathrm{asym}}$), the residual $\mu_2(\varepsilon) - C\log(1/\varepsilon)$ of the finite Hermite-basis discretization approaches $b_1$ slowly at rate $O(1/\log(1/\varepsilon))$ due to the $O(1)$ lower-spinor coupling $K_{12}$, while the upper-diagonal expectation $\langle e_2, K_{11}(D-\varepsilon) e_2 \rangle - C\log(1/\varepsilon)$ matches $b_1$ to $2.9 \times 10^{-8}$ (Gaussian) and $7.9 \times 10^{-7}$ ($U_{\mathrm{asym}}$) by $\varepsilon = 10^{-20}$; panel (c) contrasts the finite-basis cubic ground state $\varepsilon_1(v)$ with the exponential excited state $\varepsilon_2(v)$.

# Sharpness Counterexample and Proof of Theorem 1.2 {#sec.thm2}

Let $T_j = 16^j$, $R_j = \exp(T_j)$, $a_j = j / T_j$ ($j \ge 1$), and $Q_j^\pm = [\pm R_j - 1/2, \pm R_j + 1/2] \times [-1/2, 1/2]$. Since $R_1 = e^{16} > 8.8 \times 10^6$ and $R_{j+1} - R_j > 1$, the squares $Q_j^\pm$ are pairwise disjoint, $U$ is supported in $\{|y| \le 1/2\}$, and $\|U\|_{L^\infty} = a_1 / (2 R_1^2) < \infty$. On $Q_j^\pm$, $|x| \in [R_j - 1/2, R_j + 1/2]$, so $\log(2 + |x|) = T_j + O(1)$ and each pair contributes $a_j R_j^{-2} \cdot R_j^2 T_j^p (1 + o(1)) = j \cdot 16^{j(p-1)} (1 + o(1))$. For every $p < 1$, $16^{p-1} < 1$, so the series converges; at $p = 1$, $\sum_{j=1}^\infty j = \infty$, so the $p = 1$ moment diverges.

```{=latex}
\begin{lemma}[Counterexample Fourier matrix and Kac-Murdock-Szegő lower bound]\label{lem.kms_gram}
Define the orthonormal upper-spinor vectors $\Phi_j := (\phi_j, 0)^T$ with $\phi_j := 2^{-1/2}(\mathbf{1}_{Q_j^+} - \mathbf{1}_{Q_j^-})$. Put $R_{\max} := \max(R_i, R_j) = \exp(\max(T_i, T_j))$. There exists a constant $\tilde{K}_0 > 0$ independent of $i, j \ge 1$ and $s \in (0, 1)$ such that
\[\langle \Phi_i, K(E) \Phi_j \rangle = \frac{D + E}{6\pi} \sqrt{a_i a_j}\,\mathrm{asinh}\bigl(R_{\max}^{-3} s^{-1/2}\bigr) + \sqrt{a_i a_j} \tilde{E}_{ij}(s), \qquad |\tilde{E}_{ij}(s)| \le \tilde{K}_0.\]
Moreover, for any block $B = \{m + 1, \dots, m + N + 1\}$ of $N + 1$ consecutive indices and any real vector $c \in \mathbb{R}^{N+1}$ satisfying $\sum_{j \in B} \sqrt{a_j} c_j = 0$,
\[-\sum_{i,j \in B} \sqrt{a_i a_j} c_i c_j \max(T_i, T_j) = \sum_{i,j \in B} c_i c_j \sqrt{i j}\,4^{-|i-j|} \ge \frac{m + 1}{3} \sum_{j \in B} c_j^2.\]
\end{lemma}
```

<!-- statement
id: lem-kms-gram
label: PROVED
-->

*Proof of Lemma \ref{lem.kms_gram}.* Note $\sqrt{U} \phi_j = \frac{\sqrt{a_j}}{2 R_j} (\mathbf{1}_{Q_j^+} - \mathbf{1}_{Q_j^-})$, whose Fourier transform is $\widehat{W\phi_j}(t, u) = -i \sqrt{a_j} \frac{\sin(t R_j)}{R_j} \mathrm{sinc}_0(t/2) \mathrm{sinc}_0(u/2)$ with $\mathrm{sinc}_0(\xi) := \sin\xi / \xi$. Since $\Phi_j$ sits purely in the upper spinor component,
$$\begin{aligned}\langle \Phi_i, K(E) \Phi_j \rangle &= (D + E) \sqrt{a_i a_j} \\ &\quad \times \iint_{\mathbb{R}^2} \frac{\sin(t R_i)}{R_i} \frac{\sin(t R_j)}{R_j} \frac{\mathrm{sinc}_0^2(t/2)\mathrm{sinc}_0^2(u/2)}{t^6 + u^2 + s}\,\frac{dt\,du}{(2\pi)^2}.\end{aligned}$$
Because $R_i, R_j > 1$, we have $|\frac{\sin(t R_i)}{R_i} \frac{\sin(t R_j)}{R_j}| \le \min(t^2, 1)$ and $1 - \mathrm{sinc}_0^2(t/2)\mathrm{sinc}_0^2(u/2) \lesssim \min(1, t^2) + \min(1, u^2)$. Splitting into $\{|t| < 1\}$ and $\{|t| \ge 1\}$ gives: on $\{|t| < 1\}$, $t^2\min(1, t^2)/(t^6+u^2) = t^4/(t^6+u^2)$ integrates to $O(1)$ while $\int_{\mathbb{R}} \frac{\min(1, u^2)}{t^6 + u^2}\,du \le 4$ leaves $\int_{|t|<1} 4 t^2\,dt = O(1)$; on $\{|t| \ge 1\}$, using the bound $1$ gives $\iint_{|t|\ge 1} 2 (t^6 + u^2)^{-1}\,dt\,du = 2\pi$. Hence replacing the sinc product by $1$ incurs an error bounded uniformly in $i, j$ and $s > 0$ by $O(\sqrt{a_i a_j})$. Next split the $t$-integral into $|t| < 1/R_{\max}$ and $|t| \ge 1/R_{\max}$:
1. On $|t| \ge 1/R_{\max}$, bounding the $R_{\max}$ factor by $|\sin(t R_{\max})| / R_{\max} \le 1 / R_{\max}$ and the other by $|t|$ gives $\int_{1/R_{\max}}^\infty \frac{|t|}{R_{\max}} \cdot \pi |t|^{-3}\,dt = \pi$, uniformly in $i, j, s$.
2. On $0 < |t| < 1/R_{\max}$, using $|\sin(t R_k)/R_k - t| \le \frac{1}{6} R_k^2 |t|^3$ gives $|\frac{\sin(t R_i)}{R_i}\frac{\sin(t R_j)}{R_j} - t^2| \lesssim R_{\max}^2 t^4$, whose integral against $\pi |t|^{-3}\,dt$ over $(0, 1/R_{\max})$ is $O(1)$ uniformly in $i, j, s$.

Evaluating the remaining integral over $|t| < 1/R_{\max}$ yields
$$(D + E)\sqrt{a_i a_j} \int_{|t| < 1/R_{\max}} \int_{\mathbb{R}} \frac{t^2}{t^6+u^2+s}\,\frac{dt\,du}{(2\pi)^2} = \frac{D+E}{6\pi}\sqrt{a_i a_j}\,\mathrm{asinh}\bigl(R_{\max}^{-3} s^{-1/2}\bigr),$$
giving the uniform representation with $\tilde{K}_0$.

For the quadratic form on $\sum_{j \in B} \sqrt{a_j} c_j = 0$, the Lean-certified hyperplane identity `max_to_min_hyperplane` (Lemma \ref{lem.lean_core}(2)) replaces $-\max(T_i, T_j)$ by $+\min(T_i, T_j)$. Because $\sqrt{a_i a_j} = \sqrt{i j} / (4^i 4^j)$, `kms_rescaled_kernel` (Lemma \ref{lem.lean_core}(3a)) gives $\sqrt{a_i a_j} \min(16^i, 16^j) = \sqrt{i j}\,4^{-|i-j|}$. Setting $x_j := \sqrt{j} c_j$ and applying `kms_diagonal_dominance` (Lemma \ref{lem.lean_core}(3b)) yields
$$\sum_{i,j \in B} c_i c_j \sqrt{i j}\,4^{-|i-j|} \ge \frac{1}{3} \sum_{j \in B} j c_j^2 \ge \frac{m + 1}{3} \sum_{j \in B} c_j^2. \qquad \square$$

*Proof of Theorem \ref{thm.sharpness}.* Fix any integer $n \ge 1$ and let $N = n$. For any starting index $m \ge 1$, the complex hyperplane $V_m := \{\sum_{j=m+1}^{m+n+1} c_j \Phi_j : c \in \mathbb{C}^{n+1},\ \sum_{j=m+1}^{m+n+1} \sqrt{a_j} c_j = 0\}$ has complex dimension $n$ in $L^2(\mathbb{R}^2; \mathbb{C}^2)$ because $\{\Phi_j\}$ is orthonormal. Keeping $m$ fixed while sending $s \to 0^+$ makes $R_{\max}^{-3} s^{-1/2} \to +\infty$ uniformly over the finite set $(i, j) \in B \times B$ ($B = \{m+1, \dots, m+n+1\}$), so
$$\frac{D+E}{6\pi}\mathrm{asinh}(R_{\max}^{-3} s^{-1/2}) = \frac{D}{\pi}\Bigl[\frac{1}{6}\log\Bigl(\frac{1}{s}\Bigr) - \max(T_i, T_j) + \frac{\log 2}{3}\Bigr] + o_B(1).$$
On $V_m$, decomposing $c = c_{\mathrm{Re}} + i c_{\mathrm{Im}}$ into real and imaginary parts gives $\sum_{j \in B} \sqrt{a_j} c_{\mathrm{Re}, j} = \sum_{j \in B} \sqrt{a_j} c_{\mathrm{Im}, j} = 0$, so the $\frac{1}{6}\log(1/s)$ and $\frac{1}{3}\log 2$ rank-one terms vanish identically and applying Lemma \ref{lem.kms_gram} separately to $c_{\mathrm{Re}}$ and $c_{\mathrm{Im}}$ yields $-\sum_{i,j \in B} \sqrt{a_i a_j}\,\overline{c_i} c_j \max(T_i, T_j) \ge \frac{m+1}{3}\|c\|^2$. Moreover, the remainder satisfies $|c^* (\sqrt{a_i a_j} \tilde{E}_{ij}(s)) c| \le K_0 \bigl(\sum_{j=m+1}^{m+n+1} a_j\bigr) \|c\|^2$ by Cauchy-Schwarz (with $K_0 := \tilde{K}_0$). Taking $\liminf_{\varepsilon \to 0^+}$ for fixed $m$ via Courant-Fischer min-max on $K(D-\varepsilon)$ gives
$$\liminf_{\varepsilon \to 0^+} \mu_n(\varepsilon) \ge \frac{D}{\pi}\frac{m+1}{3} - K_0 \sum_{j=m+1}^\infty \frac{j}{16^j}.$$
Since $\sum_{j=m+1}^\infty j 16^{-j} < \infty$, sending $m \to \infty$ yields $\lim_{\varepsilon \to 0^+} \mu_n(\varepsilon) = +\infty$ for every fixed $n \ge 1$. For any $v \in (0, D / \|U\|_{L^\infty})$, each positive branch $\mu_n(E)$ crosses $1/v$ strictly inside $(0, D)$ by Lemma \ref{lem.bs_flow}, producing infinitely many discrete eigenvalues in $(0, D)$. $\square$

Figure \ref{fig.kms} displays the uniform $1/3$ eigenvalue floor of the finite Kac-Murdock-Szegő block $[4^{-|i-j|}]_{i,j=1}^N$ alongside the convergence of the partial moment sums for $p < 1$ versus quadratic growth at $p = 1$.

![Kac-Murdock-Szegő block spectral floor and sharpness of the logarithmic moment exponent p = 1.](figures/fig2_kms_counterexample.pdf){#fig.kms width="96%"}

<!-- audio-description
Two-panel plot: panel (a) shows minimum eigenvalues of the Kac-Murdock-Szego matrix [4^{-|i-j|}]_{i,j=1}^N for N = 2..24 staying strictly above the proven uniform floor 1/3 and the Toeplitz symbol infimum 3/5; panel (b) plots partial logarithmic moment sums on a semilog scale, converging to finite limits for p = 0.70, 0.90, 0.99 while growing quadratically at p = 1.00.
-->

In Figure \ref{fig.kms}(a), the finite block minimum eigenvalues remain strictly above the Toeplitz symbol infimum $3/5 = 0.6 > 1/3$, confirming the algebraic lower bound used in Lemma \ref{lem.kms_gram}.

# Numerical Verification and Lean 4 Formalization {#sec.verify}

All numerical constants and asymptotic regimes of Theorems \ref{thm.dichotomy} and \ref{thm.sharpness} were verified independently in pure Python (`numpy` and `mpmath` at 50-digit and 80-digit working precision, without `scipy`) via `code/run_all.py`, using finite Hermite-basis discretizations for the operator spectra $\mu_j(\varepsilon)$ and numerical binding-energy roots $\varepsilon_j(v)$. Table 1 summarizes the 50-digit quadrature checks, Birman-Schwinger plateau comparisons across centered ($x_0 = 0$), translated ($x_0 = 3$), and non-symmetric two-bump potentials $U_{\mathrm{asym}}(x,y) = e^{-(x-1)^2-y^2} + 0.6 e^{-(x+2.2)^2 - 1.5(y-0.5)^2}$ at $D = 1$, finite-basis weak-coupling root matching, and counterexample checks.

: Summary of numerical verification (`D = 1`, finite Hermite-basis operator spectra and roots in `code/run_all.py`).

| Test case | Verified parameter | Observed value | Reference target |
|--------------|-----------------|-----------------|--------------------|
| Scalar edge (50-dig.) | Integral $I_0$ | $0.223164213178$ | $3.341 \times 10^{-52}$ err vs $B(1/6, 1/3)/(12\pi)$ |
| Centered Gaussian ($x_0 = 0$) | $(b_0, b_1)$ | $b_0 = -1.054040$, $b_1 = -0.089056$ | $A = 1.112913$, $C = 0.083333$, $\mu_3(10^{-10}) = 0.459266$ |
| Translated Gaussian ($x_0 = 3$) | Shift discrepancy on $\mu_1, \mu_2, \mu_3$ | $1.82 \times 10^{-12}$ | Max discrepancy across $\varepsilon \in [10^{-10}, 10^{-4}]$ |
| Asymmetric two-bump $U_{\mathrm{asym}}$ | $(b_0, b_1)$ at $\varepsilon = 10^{-20}$ | $b_0 = 0.045907$, $b_1 = -2.245231$ | Diag match within $8.0 \times 10^{-7}$, $m = -0.052202$ |
| Ground-state root ($v = 0.02$) | 3-term rel. err. of $\varepsilon_1(v)$ | $1.012 \times 10^{-2}$ | $\varepsilon_1 = 9.800 \times 10^{-6}$ $^a$ |
| Excited-state root ($v = 0.42$) | Ratio $\varepsilon_2(v) / \varepsilon_{2,\mathrm{as}}(v)$ | $1.1871$ | $\varepsilon_2 = 1.592 \times 10^{-13}$ $^b$ |
| KMS block ($N = 20$) | $\lambda_{\min}([4^{-|i-j|}]_{i,j=1}^{20})$ | $0.602237^*$ | Uniform floor $1/3 = 0.333333$ |

Note: In Table 1, $I_0 := \iint (k_x^6 + k_y^2 + 1)^{-1}\,dk/(2\pi)^2$ evaluates to $0.22316421317754666476$ at 50-digit precision, $^a$ improves upon the 1-term leading relative error $0.1253$, $\varepsilon_{2,\mathrm{as}}(v) := e^{b_1/C} e^{-1/(Cv)}$ with $^b$ decreasing monotonically toward $1$ ($1.2843 \to 1.2285 \to 1.1871$ as $v = 0.60 \to 0.50 \to 0.42$), and $^*$ denotes the $N = 20$ Kac-Murdock-Szegő block eigenvalue, whose `mpmath` 80-digit hyperplane identity agrees to $1.7 \times 10^{-69}$.

Seven core algebraic, Kac-Murdock-Szegő, Schur, and asymptotic inversion lemmas were formalized in Lean 4.36.0 with Mathlib `v4.36.0` under `lean/SexticSemiDirac/`, compiled with zero `sorry`, verified against `lean/Challenge.lean` via `lean-challenge-check`, and checked by `lake env leanchecker` on every module using only standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`).

```{=latex}
\begin{lemma}[Lean 4 verified algebraic, KMS, and inversion core]\label{lem.lean_core}
The following seven theorems are machine-checked in \texttt{SexticSemiDirac} without \texttt{sorry} or nonstandard axioms:
\begin{enumerate}[label=(\arabic*)]
\item \texttt{centered\_variance\_identity}: $\frac{1}{2} \sum_{i,j} w_i w_j (x_i - x_j)^2 = M \sum_i w_i (x_i - m)^2$ for $M = \sum_i w_i \ne 0$ and $m = (\sum_i w_i x_i)/M$.
\item \texttt{max\_to\_min\_hyperplane}: on $\sum_i \sqrt{a_i} c_i = 0$ with $a_i \ge 0$, $-\sum_{i,j} \sqrt{a_i a_j} c_i c_j \max(T_i, T_j) = \sum_{i,j} \sqrt{a_i a_j} c_i c_j \min(T_i, T_j)$.
\item \texttt{kms\_rescaled\_kernel} and \texttt{kms\_diagonal\_dominance}: $\min(16^i, 16^j)/(4^i 4^j) = (1/4)^{|i-j|}$, and $\sum_{i,j} x_i x_j (1/4)^{|i-j|} \ge \frac{1}{3} \sum_i x_i^2$ for all finite real vectors $x$.
\item \texttt{schur\_gap\_bound}: $\delta (\mathrm{gap} + \delta) = b^2$ with $\mathrm{gap} > 0, \delta \ge 0$ implies $\delta \le b^2 / \mathrm{gap}$.
\item \texttt{cubic\_log\_inversion}: if $0 < \varepsilon(v) \le M$ and $1/v = A \varepsilon(v)^{-1/3} - C \log(1/\varepsilon(v)) + b_0 + r(v)$ with $r(v) \to 0$ as $v \to 0^+$, then $\varepsilon(v)/(A^3 v^3) \to 1$ and
\[\frac{\varepsilon(v)/(A^3 v^3) - 1 + 9 C v \log\bigl(1/(Av)\bigr)}{v} \longrightarrow 3 b_0 \qquad (v \to 0^+).\]
\item \texttt{exponential\_inversion}: if $\varepsilon(v) > 0$ and $1/v = C \log(1/\varepsilon(v)) + b_1 + r(v)$ with $C > 0$ and $r(v) \to 0$, then $\varepsilon(v) e^{1/(Cv)} \to e^{b_1/C}$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-lean-core
label: PROVED
-->

Notice that in `cubic_log_inversion`, the boundedness hypothesis $\varepsilon(v) \le M$ is mathematically essential: without it, the equation $1/v = A\varepsilon^{-1/3} - C\log(1/\varepsilon) + b_0$ with $C > 0$ also admits the spurious large-$\varepsilon$ branch $\varepsilon(v) \sim e^{-b_0/C} e^{1/(Cv)} \to +\infty$, which lies outside the spectral gap $(-D, D)$.

*Proof of Lemma \ref{lem.lean_core}.* Checked by Lean 4.36.0 (`SexticSemiDirac.VarianceIdentity`, `SexticSemiDirac.KacMurdockSzego`, and `SexticSemiDirac.SchurAndAsymptotics`) with zero `sorry`, matched against `lean/Challenge.lean`, and verified per module by `lake env leanchecker` using only the standard axioms `propext`, `Classical.choice`, and `Quot.sound` (`results/lean_verify.txt`). $\square$

# Concluding remarks {#sec.concluding}

For any positive mass $D > 0$ and any bounded, nonnegative, nonzero potential $U$ satisfying the centered logarithmic moment condition $\iint_{\mathbb{R}^2} (1 + x^2\log(2+|x|) + y^2) U(x,y)\,dx\,dy < \infty$ with no spatial symmetry assumed, the two-dimensional massive sextic-linear semi-Dirac operator $H(v) = (-i\partial_x)^3\sigma_x - i\partial_y\sigma_y + D\sigma_z - v U I$ traps exactly two simple discrete eigenvalues inside $(0, D)$ at weak coupling while leaving $(-D, 0]$ empty. The ground state obeys cubic scaling $\varepsilon_1(v) = A^3 v^3 (1 - 9Cv\log(1/(Av)) + 3b_0 v + o(v))$ governed by total mass $M$ and centered variance $S$, while the first excited state obeys exponential scaling $\varepsilon_2(v) = e^{b_1/C} e^{-1/(Cv)}(1 + o(1))$ with translation-invariant closed-form constants $b_0, b_1$.

The logarithmic factor $\log(2 + |x|)$ in the moment hypothesis is sharp: the explicit bounded $y$-compactly supported counterexample of Theorem \ref{thm.sharpness} satisfies $\iint x^2 (\log(2+|x|))^p U < \infty$ for every $p < 1$ yet produces infinitely many gap bound states for every sufficiently small $v > 0$. All statements of Theorems \ref{thm.dichotomy} and \ref{thm.sharpness} are established unconditionally for nonnegative bounded potentials in their respective moment classes.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/sextic-semi-dirac-2d-two-state-logarithmic-moment (DOI: 10.5281/zenodo.25822447):
the pure-Python verification suite (`code/verify.py`, `code/run_all.py`, and `code/crosscheck.py`), the Lean 4 formalization in `lean/` (`SexticSemiDirac.lean`, modules `VarianceIdentity.lean`, `KacMurdockSzego.lean`, and `SchurAndAsymptotics.lean` under `lean/SexticSemiDirac/`, plus `AxiomsCheck.lean` and `Challenge.lean`), the figure scripts (`make_figures.py` under `figures/` and `make_intro_figure.py` under `intro/figures/`), and the recorded verification logs (`verify.txt`, `crosscheck.txt`, `boundary_scan.txt`, `lean_verify.txt`, and `SHA256SUMS` under `results/`). To reproduce the numerical checks in Python with `numpy` and `mpmath`, run:

```bash
OMP_NUM_THREADS=1 nice -n 19 python3 code/run_all.py
python3 code/crosscheck.py
```

To verify the Lean 4 proofs, kernel axioms, and `lean/Challenge.lean` contract under Lean 4.36.0 and Mathlib `v4.36.0`, run `lake build`, `lake env lean AxiomsCheck.lean`, per-module `lake env leanchecker`, and `lean-challenge-check Challenge.lean` inside `lean/`.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Barry Simon, whose Birman-Schwinger weak-coupling analysis in *The bound state of weakly coupled Schrödinger operators in one and two dimensions* [Sim76], together with Mark Kac, William L. Murdock, and Gabor Szegő's Toeplitz eigenvalue theory in *On the Eigen-Values of Certain Hermitian Forms* [KMS53] and David Krejčiřík and Pedro R. S. Antunes's semi-Dirac bound-state study in *Bound states in semi-Dirac semi-metals* [KA21], provided the analytical starting points for the present work.

# Use of AI {#sec.ai .unnumbered}

ChatGPT (OpenAI), Gemini (Google) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

**[AZ05]** J. Arazy and L. Zelenko, *Virtual Eigenvalues of the High Order Schrödinger Operator I*, Integr. Equ. Oper. Theory **55** (2006), 189-231, doi:10.1007/s00020-005-1389-x.

**[BSPP09]** S. Banerjee, R. R. P. Singh, V. Pardo, and W. E. Pickett, *Tight-Binding Modeling and Low-Energy Behavior of the Semi-Dirac Point*, Phys. Rev. Lett. **103** (2009), 016402, doi:10.1103/PhysRevLett.103.016402.

**[DPM08]** P. Dietl, F. Piéchon, and G. Montambaux, *New Magnetic Field Dependence of Landau Levels in a Graphenelike Structure*, Phys. Rev. Lett. **100** (2008), 236405, doi:10.1103/PhysRevLett.100.236405.

**[HHRV23]** V. Hoang, D. Hundertmark, J. Richter, and S. Vugalter, *Quantitative bounds versus existence of weakly coupled bound states for Schrödinger type operators*, Ann. Henri Poincaré **24** (2023), 783-842, arXiv:1610.09891.

**[KA21]** D. Krejčiřík and P. R. S. Antunes, *Bound states in semi-Dirac semi-metals*, Phys. Lett. A **386** (2021), 126991, doi:10.1016/j.physleta.2020.126991, arXiv:2007.01643.

**[Kla77]** M. Klaus, *On the bound state of Schrödinger operators in one dimension*, Ann. Phys. **108** (1977), 288-300, doi:10.1016/0003-4916(77)90015-X.

**[KMS53]** M. Kac, W. L. Murdock, and G. Szegő, *On the Eigen-Values of Certain Hermitian Forms*, J. Rational Mech. Anal. **2** (1953), 767-800, doi:10.1512/iumj.1953.2.52034.

**[KS80]** M. Klaus and B. Simon, *Coupling constant thresholds in nonrelativistic quantum mechanics. I. Short-range two-body case*, Ann. Phys. **130** (1980), 251-281, doi:10.1016/0003-4916(80)90338-3.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Phys. **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.
