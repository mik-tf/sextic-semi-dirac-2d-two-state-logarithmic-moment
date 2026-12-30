# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI)
Priority auditor model family: ChatGPT (OpenAI)

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | `296588c6f493` | Initial manuscript (`paper.md`), companion introduction (`intro/intro.md`), figures (`figures/fig1_bs_asymptotics.pdf`, `figures/fig2_kms_counterexample.pdf`, `intro/figures/fig1_sextic_dichotomy.pdf`), pure-Python verification (`code/verify.py`, `code/run_all.py`), Lean 4 formalization (`lean/SexticSemiDirac.lean`, `lean/Challenge.lean`), and boundary scan (`results/boundary_scan.txt`). |
| 2026-12-30 | `8318339b296f` | Round 1 referee revisions: `|t| < 1` cutoff in Step 4, Feshbach-Schur reduction in Theorem 1.1, uniform `asinh` and fixed-block limit in Lemma 4.1 / Theorem 1.2, cancellation-free closed-form `b0`/`b1` in `code/verify.py`, and three-panel `figures/fig1_bs_asymptotics.pdf`. |
| 2026-12-30 | `e187c38b8980` | Round 2 referee resolution: Lemma 3.2(2) direct-coupling bound, norm/entrywise Feshbach-Schur bounds and codimension-one min-max separation, `atan` tail and `R_zU` cancellation-free `b1` for `U_asym`, updated Table 1, `intro/intro.md`, and `results/boundary_scan.txt`. |
| 2026-12-30 | `57f0c0660571` | `MT-13` lemma proof anchors in `paper.md`, `Use of AI` alignment, independent `code/crosscheck.py` (`results/crosscheck.txt`), deterministic `code/verify.py` formatting, and complete manifest rungs schema. |
| 2026-12-30 | `24e5172d524d` | Closing Round 4 minor refinements: strict `trans_diff < 1e-10` assertion in `code/verify.py`, accurate `code/crosscheck.py` docstring, `8.0e-7` Table 1 diagonal bound, `code/crosscheck.py` reproduction command in Section 7, and updated `results/SHA256SUMS`. |
| 2026-12-30 | `926eb82f0f39` | Round 6 revisions: figure `audio-description` accessibility blocks in `paper.md` and `intro/intro.md`, `Step 4` `(t^6+u^2)^{-1}` notation refinement avoiding page-8/9 overlap, and manifest cleanup (`public_repo: null`). |
| 2026-12-30 | `203a875da0f9` | Round 7 delta review: separable quadrant-folded Birman-Schwinger vectorization in `code/verify.py` (byte-identical `results/verify.txt`, runtime `< 10 s`) and updated `results/SHA256SUMS`. |

## Authorship

- Idea and mathematical direction: Michaël Perreault, ORCID 0009-0003-0017-7658 (with consent of all named authors).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`ChatGPT (OpenAI)`, `Gemini (Google)`, and `Qwen (Alibaba)`), checked by an independent cross-family referee.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Lemma 2.1 (Essential spectrum and Hilbert-Schmidt resolvent) | new (uses cited Weyl theorem) | Infinite-dimensional Fourier multiplier, $L^1$/$L^2$ splitting, and Weyl essential spectrum beyond current Mathlib scope | ChatGPT (OpenAI) |
| Lemma 2.2 (Birman-Schwinger equivalence, monotonicity, and lower half-gap exclusion) | new (uses standard Birman-Schwinger principle) | Unbounded self-adjoint resolvent derivative on Hilbert space domain beyond current Mathlib scope | ChatGPT (OpenAI) |
| Lemma 3.1 (Anisotropic infrared Beta and asinh integrals) | new (standard Beta/asinh integral evaluations) | Improper 2D Fourier integral evaluation; checked independently to 50 digits in `mpmath` | ChatGPT (OpenAI) |
| Lemma 3.2 (Centered rank-two asymptotics and Schur decoupling under logarithmic moment) | new | Separate $t, u$ sign-averaging, $L^2$ dominated convergence under $x^2 \log(2+\|x\|) + y^2$, and uniform complement Hilbert-Schmidt bound beyond current Mathlib scope | ChatGPT (OpenAI) |
| Theorem 1.1 prose assembly (spectral min-max crossing, simplicity, and passage to Lean lemmas) | new | Compact self-adjoint spectral flow and Courant-Fischer min-max beyond current Mathlib scope | ChatGPT (OpenAI) |
| Lemma 4.1 and Theorem 1.2 prose assembly (counterexample Fourier remainder bounds and min-max divergence) | new | Uniform sinc/sine Fourier remainder bounds and infinite-dimensional Courant-Fischer min-max beyond current Mathlib scope | ChatGPT (OpenAI) |

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent proof bodies audited directly: `arXiv:2007.01643` / `doi:10.1016/j.physleta.2020.126991` (Krejčiřík & Antunes 2021, Eq. (1) and Eqs. (5)-(9) inspected) and `arXiv:1610.09891` (Hoang, Hundertmark, Richter & Vugalter 2023, Theorem 1.1 inspected). Abstract and publisher metadata verified for `doi:10.1007/s00020-005-1389-x` (Arazy & Zelenko 2006), `doi:10.1512/iumj.1953.2.52034` (Kac, Murdock & Szegő 1953), `doi:10.1103/PhysRevLett.103.016402` (Banerjee et al. 2009), `doi:10.1103/PhysRevLett.100.236405` (Dietl et al. 2008), `doi:10.1016/0003-4916(76)90038-5` (Simon 1976), `doi:10.1016/0003-4916(77)90015-X` (Klaus 1977), and `doi:10.1016/0003-4916(80)90338-3` (Klaus & Simon 1980).
- Scope note: Proof bodies and intermediate estimates of the closest semi-Dirac (`KA21` Eq. (1) and Eqs. (5)-(9) with gap inside $\sigma_x$) and weak-binding (`HHRV23` Theorem 1.1 on scalar kinetic-energy integrability) works were inspected directly. Automated OpenAlex queries returned HTTP 429 rate-limit errors during the 2026-12-30 sweep (arXiv, Crossref, Zenodo, GitHub, and Hexagon searched directly; Google Scholar, MathSciNet, and zbMATH were not separately queried).
- Status: NO PRIOR PROOF IDENTIFIED IN SEARCHED SOURCES (partial-coverage audit; no prior proof of the combined Theorem 1.1-1.2 centered two-state law and sharp $x^2 \log(2+\|x\|)$ counterexample found in the inspected proof bodies or searched records under the disclosed OpenAlex 429 and unqueried-database limits).
