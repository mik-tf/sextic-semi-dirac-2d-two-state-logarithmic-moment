import Mathlib

namespace SexticSemiDirac

/-- Algebraic Schur complement eigenvalue-shift bound: if a nonnegative eigenvalue shift `delta`
satisfies `delta * (gap + delta) = b ^ 2` with `gap > 0`, then `delta ≤ b ^ 2 / gap`. -/
theorem schur_gap_bound
    (delta gap b : ℝ) (hgap : 0 < gap) (hdelta : 0 ≤ delta)
    (heq : delta * (gap + delta) = b ^ 2) :
    delta ≤ b ^ 2 / gap := by
  have h1 : delta * gap ≤ delta * (gap + delta) :=
    mul_le_mul_of_nonneg_left (le_add_of_nonneg_right hdelta) hdelta
  have h2 : delta * gap ≤ b ^ 2 := h1.trans_eq heq
  exact (le_div_iff₀ hgap).2 h2

private lemma tendsto_mul_log_zero_right :
    Filter.Tendsto (fun x : ℝ => x * Real.log x) (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds 0) := by
  let F := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hx_pos : ∀ᶠ x in F, 0 < x := eventually_mem_nhdsWithin
  have hx_le1 : ∀ᶠ x in F, x ≤ 1 :=
    (tendsto_nhdsWithin_of_tendsto_nhds Filter.tendsto_id).eventually (ge_mem_nhds zero_lt_one)
  have h_squeeze : ∀ᶠ x in F, -(2 * Real.sqrt x) ≤ x * Real.log x ∧ x * Real.log x ≤ 0 := by
    filter_upwards [hx_pos, hx_le1] with x hxp hx1
    have hlog_nonpos : Real.log x ≤ 0 := Real.log_nonpos (le_of_lt hxp) hx1
    have h_upper : x * Real.log x ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (le_of_lt hxp) hlog_nonpos
    have h_log_inv : -Real.log x ≤ 2 * x ^ (-(1 / 2 : ℝ)) := by
      have h2 : -Real.log x = 2 * Real.log (x ^ (-(1 / 2 : ℝ))) := by
        rw [Real.log_rpow hxp]
        ring
      rw [h2]
      have hpos2 : 0 < x ^ (-(1 / 2 : ℝ)) := Real.rpow_pos_of_pos hxp _
      linarith [Real.log_le_sub_one_of_pos hpos2]
    have h_mul : -(2 * (x * x ^ (-(1 / 2 : ℝ)))) ≤ x * Real.log x := by
      have := mul_le_mul_of_nonneg_left h_log_inv (le_of_lt hxp)
      linarith
    have h_sqrt_eq : x * x ^ (-(1 / 2 : ℝ)) = Real.sqrt x := by
      rw [Real.sqrt_eq_rpow, Real.rpow_neg (le_of_lt hxp)]
      calc
        x * (x ^ (1 / 2 : ℝ))⁻¹ = (x ^ (1 / 2 : ℝ) * x ^ (1 / 2 : ℝ)) * (x ^ (1 / 2 : ℝ))⁻¹ := by
          rw [← Real.rpow_add hxp]
          norm_num
        _ = x ^ (1 / 2 : ℝ) := by
          have hne : x ^ (1 / 2 : ℝ) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hxp _)
          field_simp [hne]
    rw [h_sqrt_eq] at h_mul
    exact ⟨h_mul, h_upper⟩
  have h_sqrt_tend : Filter.Tendsto (fun x : ℝ => -(2 * Real.sqrt x)) F (nhds 0) := by
    have hs : Filter.Tendsto Real.sqrt F (nhds 0) := by
      have h := (Real.continuous_sqrt.continuousWithinAt (x := (0 : ℝ)) (s := Set.Ioi (0 : ℝ))).tendsto
      simpa [Real.sqrt_zero] using h
    simpa using (hs.const_mul 2).neg
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le' h_sqrt_tend tendsto_const_nhds
    (h_squeeze.mono fun _ h => h.1) (h_squeeze.mono fun _ h => h.2)

/-- Ground-state cubic-plus-logarithmic inversion: if `0 < ε v ≤ M` eventually and
`1 / v = A * (ε v)^(-1/3) - C * log(1 / ε v) + b₀ + r v` with `r(v) → 0` as `v → 0^+`, then
`ε v / (A^3 v^3) → 1` and `(ε v / (A^3 v^3) - 1 + 9 C v log(1 / (A v))) / v → 3 b₀`. -/
theorem cubic_log_inversion
    (ε r : ℝ → ℝ) (A C b₀ : ℝ) (hA : 0 < A)
    (hpos : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0), 0 < ε v)
    (hbd : ∃ M : ℝ, ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0), ε v ≤ M)
    (hexp : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      1 / v = A * (ε v) ^ (-(1 / 3 : ℝ)) - C * Real.log (1 / ε v) + b₀ + r v)
    (hr : Filter.Tendsto r (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds 0)) :
    Filter.Tendsto (fun v => ε v / (A ^ 3 * v ^ 3))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds 1) ∧
    Filter.Tendsto (fun v => (ε v / (A ^ 3 * v ^ 3) - 1 + 9 * C * v * Real.log (1 / (A * v))) / v)
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds (3 * b₀)) := by
  let F := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hv_pos : ∀ᶠ v in F, 0 < v := eventually_mem_nhdsWithin
  have ht_v : Filter.Tendsto (fun v : ℝ => v) F (nhds 0) :=
    tendsto_nhdsWithin_of_tendsto_nhds Filter.tendsto_id
  have hinv_top : Filter.Tendsto (fun v : ℝ => (1 : ℝ) / v) F Filter.atTop := by
    simpa [one_div] using tendsto_inv_nhdsGT_zero
  rcases hbd with ⟨M, hM⟩
  let M' := max M 1
  have hM'_pos : 0 < M' := lt_of_lt_of_le zero_lt_one (le_max_right M 1)
  have hM' : ∀ᶠ v in F, ε v ≤ M' := hM.mono fun _ hv => hv.trans (le_max_left M 1)
  let c₁ : ℝ := |C| * 6
  let K₀ : ℝ := |C| * Real.log M' + c₁ ^ 2 / (2 * A) + 1
  have h_log_dom : ∀ x : ℝ, 0 < x → x ≤ M' →
      |C * Real.log (1 / x)| ≤ (A / 2) * x ^ (-(1 / 3 : ℝ)) + K₀ := by
    intro x hx hxM
    have h_low : -Real.log M' ≤ Real.log (1 / x) := by
      have hle : 1 / M' ≤ 1 / x := one_div_le_one_div_of_le hx hxM
      rw [← Real.log_inv M', one_div]
      exact Real.log_le_log (inv_pos.mpr hM'_pos) (by simpa [one_div] using hle)
    have h_hi : Real.log (1 / x) ≤ 6 * x ^ (-(1 / 6 : ℝ)) := by
      have h6 : Real.log (1 / x) = 6 * Real.log (x ^ (-(1 / 6 : ℝ))) := by
        rw [Real.log_rpow hx, one_div, Real.log_inv]
        ring
      rw [h6]
      have hle : Real.log (x ^ (-(1 / 6 : ℝ))) ≤ x ^ (-(1 / 6 : ℝ)) := by
        have hpos6 : 0 < x ^ (-(1 / 6 : ℝ)) := Real.rpow_pos_of_pos hx _
        linarith [Real.log_le_sub_one_of_pos hpos6]
      linarith
    have h_abs_log : |Real.log (1 / x)| ≤ Real.log M' + 6 * x ^ (-(1 / 6 : ℝ)) := by
      have hlogM_nonneg : 0 ≤ Real.log M' := Real.log_nonneg (le_max_right M 1)
      have hx6_nonneg : 0 ≤ 6 * x ^ (-(1 / 6 : ℝ)) := by positivity
      rw [abs_le]
      constructor <;> linarith
    have h_amgm : c₁ * x ^ (-(1 / 6 : ℝ)) ≤ (A / 2) * x ^ (-(1 / 3 : ℝ)) + c₁ ^ 2 / (2 * A) := by
      have hsq_nonneg : 0 ≤ (Real.sqrt (A / 2) * x ^ (-(1 / 6 : ℝ)) - c₁ / (2 * Real.sqrt (A / 2))) ^ 2 :=
        sq_nonneg _
      have hA2_pos : 0 < A / 2 := half_pos hA
      have hsq_rt : Real.sqrt (A / 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hA2_pos)
      have hx_sq : (x ^ (-(1 / 6 : ℝ))) ^ 2 = x ^ (-(1 / 3 : ℝ)) := by
        rw [← Real.rpow_natCast (x ^ (-(1 / 6 : ℝ))) 2, ← Real.rpow_mul (le_of_lt hx)]
        norm_num
      have h_exp :
          (Real.sqrt (A / 2) * x ^ (-(1 / 6 : ℝ)) - c₁ / (2 * Real.sqrt (A / 2))) ^ 2 =
            (A / 2) * x ^ (-(1 / 3 : ℝ)) - c₁ * x ^ (-(1 / 6 : ℝ)) + c₁ ^ 2 / (2 * A) := by
        have h1 : (2 * Real.sqrt (A / 2)) ^ 2 = 2 * A := by
          rw [mul_pow, Real.sq_sqrt (le_of_lt hA2_pos)]; ring
        have h2 : (Real.sqrt (A / 2) * x ^ (-(1 / 6 : ℝ))) ^ 2 = (A / 2) * x ^ (-(1 / 3 : ℝ)) := by
          rw [mul_pow, Real.sq_sqrt (le_of_lt hA2_pos), hx_sq]
        have h3 : 2 * (Real.sqrt (A / 2) * x ^ (-(1 / 6 : ℝ))) * (c₁ / (2 * Real.sqrt (A / 2))) =
            c₁ * x ^ (-(1 / 6 : ℝ)) := by
          field_simp [hsq_rt]
        rw [sub_sq, h2, h3, div_pow, h1]
      linarith
    rw [abs_mul]
    have h1 : |C| * |Real.log (1 / x)| ≤ |C| * (Real.log M' + 6 * x ^ (-(1 / 6 : ℝ))) :=
      mul_le_mul_of_nonneg_left h_abs_log (abs_nonneg C)
    have h2 : |C| * (Real.log M' + 6 * x ^ (-(1 / 6 : ℝ))) = |C| * Real.log M' + c₁ * x ^ (-(1 / 6 : ℝ)) := by
      dsimp [c₁]; ring
    linarith
  have hr_bd : ∀ᶠ v in F, |r v| ≤ 1 := by
    have hball : ∀ᶠ v in F, r v ∈ Metric.ball (0 : ℝ) 1 := hr (Metric.ball_mem_nhds (0 : ℝ) one_pos)
    filter_upwards [hball] with v hv
    rw [Metric.mem_ball, Real.dist_eq, sub_zero] at hv
    exact le_of_lt hv
  have h_rpow_lower : ∀ᶠ v in F, (1 / v - K₀ - |b₀| - 1) / ((3 / 2 : ℝ) * A) ≤ (ε v) ^ (-(1 / 3 : ℝ)) := by
    filter_upwards [hpos, hM', hexp, hr_bd] with v hε hvM hv_exp hrv
    have hlog := h_log_dom (ε v) hε hvM
    have h_abs_r : r v ≤ 1 := (abs_le.mp hrv).2
    have h_abs_b : b₀ ≤ |b₀| := le_abs_self b₀
    have hC_hi : -C * Real.log (1 / ε v) ≤ (A / 2) * (ε v) ^ (-(1 / 3 : ℝ)) + K₀ := by
      have hneg := (abs_le.mp hlog).1
      linarith
    have h_ineq : 1 / v ≤ (3 / 2 : ℝ) * A * (ε v) ^ (-(1 / 3 : ℝ)) + K₀ + |b₀| + 1 := by linarith
    have h32A : 0 < (3 / 2 : ℝ) * A := by positivity
    exact (div_le_iff₀ h32A).mpr (by linarith)
  have h_rpow_top : Filter.Tendsto (fun v => (ε v) ^ (-(1 / 3 : ℝ))) F Filter.atTop := by
    refine Filter.tendsto_atTop_mono' F h_rpow_lower ?_
    have h_sub : Filter.Tendsto (fun v : ℝ => 1 / v - K₀ - |b₀| - 1) F Filter.atTop := by
      have := hinv_top.atTop_add (tendsto_const_nhds (x := -K₀ - |b₀| - 1))
      refine this.congr fun v => by ring
    exact Filter.Tendsto.atTop_div_const (by positivity) h_sub
  have h_log_div_rpow : Filter.Tendsto (fun v => Real.log (1 / ε v) / (ε v) ^ (-(1 / 3 : ℝ))) F (nhds 0) := by
    have h_tend_top : Filter.Tendsto (fun v => (ε v) ^ (1 / 3 : ℝ)) F (nhdsWithin 0 (Set.Ioi 0)) := by
      rw [tendsto_nhdsWithin_iff]
      refine ⟨?_, hpos.mono fun v hε => Real.rpow_pos_of_pos hε _⟩
      have h_inv : Filter.Tendsto (fun v => ((ε v) ^ (-(1 / 3 : ℝ)))⁻¹) F (nhds 0) :=
        tendsto_inv_atTop_zero.comp h_rpow_top
      refine h_inv.congr' (hpos.mono fun v hε => by rw [Real.rpow_neg (le_of_lt hε), inv_inv])
    have h_comp : Filter.Tendsto (fun v => -3 * ((ε v) ^ (1 / 3 : ℝ) * Real.log ((ε v) ^ (1 / 3 : ℝ)))) F (nhds 0) := by
      simpa using (tendsto_mul_log_zero_right.comp h_tend_top).const_mul (-3)
    refine h_comp.congr' ?_
    filter_upwards [hpos] with v hε
    have h_inv_log : Real.log (1 / ε v) = -Real.log (ε v) := by rw [one_div, Real.log_inv]
    rw [h_inv_log, Real.log_rpow hε, Real.rpow_neg (le_of_lt hε), div_inv_eq_mul]
    ring
  have hv_rpow_tend : Filter.Tendsto (fun v => A * v * (ε v) ^ (-(1 / 3 : ℝ))) F (nhds 1) := by
    have h_eq : ∀ᶠ v in F,
        1 / (A * v * (ε v) ^ (-(1 / 3 : ℝ))) =
          1 - (C / A) * (Real.log (1 / ε v) / (ε v) ^ (-(1 / 3 : ℝ))) +
            (b₀ + r v) / (A * (ε v) ^ (-(1 / 3 : ℝ))) := by
      filter_upwards [hpos, hexp, hv_pos] with v hε hv_exp hv_p
      have hv_ne : v ≠ 0 := ne_of_gt hv_p
      have hrp_ne : (ε v) ^ (-(1 / 3 : ℝ)) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hε _)
      have h1 : 1 / (v * (A * (ε v) ^ (-(1 / 3 : ℝ)))) =
          (A * (ε v) ^ (-(1 / 3 : ℝ)) - C * Real.log (1 / ε v) + b₀ + r v) /
            (A * (ε v) ^ (-(1 / 3 : ℝ))) := by
        rw [← hv_exp, one_div, one_div]
        ring
      have h2 : 1 / (A * v * (ε v) ^ (-(1 / 3 : ℝ))) =
          1 / (v * (A * (ε v) ^ (-(1 / 3 : ℝ)))) := by ring_nf
      rw [h2, h1]
      field_simp [ne_of_gt hA, hrp_ne]
      ring
    have h_br_div : Filter.Tendsto (fun v => (b₀ + r v) / (A * (ε v) ^ (-(1 / 3 : ℝ)))) F (nhds 0) := by
      have h_num : Filter.Tendsto (fun v => b₀ + r v) F (nhds b₀) := by
        simpa using (tendsto_const_nhds (x := b₀)).add hr
      have h_den : Filter.Tendsto (fun v => A * (ε v) ^ (-(1 / 3 : ℝ))) F Filter.atTop :=
        Filter.Tendsto.const_mul_atTop hA h_rpow_top
      exact h_num.div_atTop h_den
    have h_inv_tend : Filter.Tendsto (fun v => 1 / (A * v * (ε v) ^ (-(1 / 3 : ℝ)))) F (nhds 1) := by
      refine Filter.Tendsto.congr' (h_eq.mono fun v hv => hv.symm) ?_
      have h_ca : Filter.Tendsto (fun v => (C / A) * (Real.log (1 / ε v) / (ε v) ^ (-(1 / 3 : ℝ)))) F (nhds 0) := by
        simpa using h_log_div_rpow.const_mul (C / A)
      simpa using ((tendsto_const_nhds (x := (1 : ℝ))).sub h_ca).add h_br_div
    have h_back : Filter.Tendsto (fun v => (1 / (A * v * (ε v) ^ (-(1 / 3 : ℝ))))⁻¹) F (nhds 1) := by
      simpa using h_inv_tend.inv₀ one_ne_zero
    refine h_back.congr fun v => by simp [one_div]
  have h_ratio_tend : Filter.Tendsto (fun v => ε v / (A ^ 3 * v ^ 3)) F (nhds 1) := by
    have h_cub : Filter.Tendsto (fun v => (A * v * (ε v) ^ (-(1 / 3 : ℝ))) ^ (-3 : ℤ)) F (nhds 1) := by
      simpa using (hv_rpow_tend.zpow₀ (-3) (Or.inl one_ne_zero))
    refine h_cub.congr' ?_
    filter_upwards [hpos, hv_pos] with v hε hv_p
    have hv_ne : v ≠ 0 := ne_of_gt hv_p
    have hA_ne : A ≠ 0 := ne_of_gt hA
    have h_rpow3 : ((ε v) ^ (-(1 / 3 : ℝ))) ^ (-3 : ℤ) = ε v := by
      rw [← Real.rpow_intCast ((ε v) ^ (-(1 / 3 : ℝ))) (-3), ← Real.rpow_mul (le_of_lt hε)]
      norm_num
    rw [mul_zpow, h_rpow3, zpow_neg]
    field_simp [hA_ne, hv_ne]
  have h_u_tend : Filter.Tendsto (fun v => A * v * (ε v) ^ (-(1 / 3 : ℝ)) - 1) F (nhds 0) := by
    simpa using hv_rpow_tend.sub (tendsto_const_nhds (x := (1 : ℝ)))
  have h_log_ratio : Filter.Tendsto (fun v => Real.log (ε v / (A ^ 3 * v ^ 3))) F (nhds 0) := by
    have h_cont : ContinuousAt Real.log (1 : ℝ) := Real.continuousAt_log one_ne_zero
    have h_res := h_cont.tendsto.comp h_ratio_tend
    simpa [Function.comp_def, Real.log_one] using h_res
  have h_vlog2 : Filter.Tendsto (fun v => v * (Real.log (1 / (A * v))) ^ 2) F (nhds 0) := by
    have h_t1 : Filter.Tendsto (fun v : ℝ => v * (Real.log v) ^ 2) F (nhds 0) := by
      have h_cont_sqrt : Filter.Tendsto Real.sqrt F F := by
        rw [tendsto_nhdsWithin_iff]
        refine ⟨?_, hv_pos.mono fun v hv => Real.sqrt_pos.mpr hv⟩
        have h := (Real.continuous_sqrt.continuousWithinAt (x := (0 : ℝ)) (s := Set.Ioi (0 : ℝ))).tendsto
        simpa [Real.sqrt_zero] using h
      have h_sqrt : Filter.Tendsto (fun v : ℝ => Real.sqrt v * Real.log (Real.sqrt v)) F (nhds 0) :=
        tendsto_mul_log_zero_right.comp h_cont_sqrt
      have h_scaled : Filter.Tendsto (fun v : ℝ => 4 * (Real.sqrt v * Real.log (Real.sqrt v)) ^ 2) F (nhds 0) := by
        simpa using (h_sqrt.pow 2).const_mul 4
      refine h_scaled.congr' ?_
      filter_upwards [hv_pos] with v hv
      have h_lsqrt : Real.log (Real.sqrt v) = Real.log v / 2 := by
        rw [Real.sqrt_eq_rpow, Real.log_rpow hv]; ring
      rw [h_lsqrt, mul_pow, Real.sq_sqrt (le_of_lt hv)]
      ring
    have h_t2 : Filter.Tendsto (fun v : ℝ => v * Real.log v) F (nhds 0) := tendsto_mul_log_zero_right
    have h_sum : Filter.Tendsto (fun v : ℝ =>
        v * (Real.log v) ^ 2 + 2 * Real.log A * (v * Real.log v) + (Real.log A) ^ 2 * v) F (nhds 0) := by
      have h2 := h_t2.const_mul (2 * Real.log A)
      have h3 := ht_v.const_mul ((Real.log A) ^ 2)
      simpa using (h_t1.add h2).add h3
    refine h_sum.congr' ?_
    filter_upwards [hv_pos] with v hv
    rw [one_div, Real.log_inv, Real.log_mul (ne_of_gt hA) (ne_of_gt hv)]
    ring
  let u : ℝ → ℝ := fun v => C * v * Real.log (1 / ε v) - v * (b₀ + r v)
  have hu_eq : ∀ᶠ v in F, u v = A * v * (ε v) ^ (-(1 / 3 : ℝ)) - 1 := by
    filter_upwards [hexp, hv_pos] with v hv_exp hv_p
    have hv_ne : v ≠ 0 := ne_of_gt hv_p
    have := congr_arg (fun x => v * x) hv_exp
    rw [mul_one_div_cancel hv_ne] at this
    dsimp [u]
    linarith
  have hu_tend0 : Filter.Tendsto u F (nhds 0) := h_u_tend.congr' (hu_eq.mono fun _ h => h.symm)
  have h1u_pos : ∀ᶠ v in F, 0 < 1 + u v :=
    ((tendsto_const_nhds (x := (1 : ℝ))).add hu_tend0).eventually (lt_mem_nhds (by norm_num : (0 : ℝ) < 1 + 0))
  have h_log_split : ∀ᶠ v in F,
      Real.log (1 / ε v) = 3 * Real.log (1 / (A * v)) - Real.log (ε v / (A ^ 3 * v ^ 3)) := by
    filter_upwards [hpos, hv_pos] with v hε hv_p
    have hA_ne : A ≠ 0 := ne_of_gt hA
    have hv_ne : v ≠ 0 := ne_of_gt hv_p
    have hε_ne : ε v ≠ 0 := ne_of_gt hε
    rw [Real.log_div hε_ne (by positivity), one_div, Real.log_inv, one_div, Real.log_inv]
    have h3 : A ^ 3 * v ^ 3 = (A * v) ^ 3 := by ring
    rw [h3, Real.log_pow]
    push_cast
    ring_nf
  have h_vu2 : Filter.Tendsto (fun v => v * (u v / v) ^ 2) F (nhds 0) := by
    have h_uv_eq : ∀ᶠ v in F, u v / v =
        3 * C * Real.log (1 / (A * v)) - C * Real.log (ε v / (A ^ 3 * v ^ 3)) - b₀ - r v := by
      filter_upwards [hv_pos, h_log_split] with v hv_p hls
      have hv_ne : v ≠ 0 := ne_of_gt hv_p
      dsimp [u]
      field_simp [hv_ne]
      rw [hls]
      ring
    let rem : ℝ → ℝ := fun v => -C * Real.log (ε v / (A ^ 3 * v ^ 3)) - b₀ - r v
    have hrem_tend : Filter.Tendsto rem F (nhds (-b₀)) := by
      have h1 : Filter.Tendsto (fun v => -C * Real.log (ε v / (A ^ 3 * v ^ 3))) F (nhds 0) := by
        simpa using h_log_ratio.const_mul (-C)
      simpa [rem] using (h1.sub (tendsto_const_nhds (x := b₀))).sub hr
    have h_vrem2 : Filter.Tendsto (fun v => 2 * v * (rem v) ^ 2) F (nhds 0) := by
      have h1 := (ht_v.const_mul 2).mul (hrem_tend.pow 2)
      simpa [mul_assoc] using h1
    have h_vlog_scaled : Filter.Tendsto (fun v => 2 * (3 * C) ^ 2 * (v * (Real.log (1 / (A * v))) ^ 2)) F (nhds 0) := by
      simpa using h_vlog2.const_mul (2 * (3 * C) ^ 2)
    have h_squeeze : ∀ᶠ v in F, 0 ≤ v * (u v / v) ^ 2 ∧
        v * (u v / v) ^ 2 ≤ 2 * (3 * C) ^ 2 * (v * (Real.log (1 / (A * v))) ^ 2) + 2 * v * (rem v) ^ 2 := by
      filter_upwards [hv_pos, h_uv_eq] with v hv_p huv
      refine ⟨by positivity, ?_⟩
      have h_sq_le : (u v / v) ^ 2 ≤ 2 * (3 * C * Real.log (1 / (A * v))) ^ 2 + 2 * (rem v) ^ 2 := by
        have h_eq' : u v / v = 3 * C * Real.log (1 / (A * v)) + rem v := by dsimp [rem]; linarith
        rw [h_eq']
        nlinarith [sq_nonneg (3 * C * Real.log (1 / (A * v)) - rem v)]
      have hmul := mul_le_mul_of_nonneg_left h_sq_le (le_of_lt hv_p)
      linarith
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds
      (by simpa using h_vlog_scaled.add h_vrem2)
      (h_squeeze.mono fun _ h => h.1) (h_squeeze.mono fun _ h => h.2)
  have h_quad_term : Filter.Tendsto (fun v => (ε v / (A ^ 3 * v ^ 3) - 1 + 3 * u v) / v) F (nhds 0) := by
    have h_eq : ∀ᶠ v in F,
        (ε v / (A ^ 3 * v ^ 3) - 1 + 3 * u v) / v =
          (v * (u v / v) ^ 2) * ((6 + 8 * u v + 3 * (u v) ^ 2) / (1 + u v) ^ 3) := by
      filter_upwards [hpos, hv_pos, hu_eq, h1u_pos] with v hε hv_p hueq h1up
      have hv_ne : v ≠ 0 := ne_of_gt hv_p
      have hA_ne : A ≠ 0 := ne_of_gt hA
      have h1u_ne : 1 + u v ≠ 0 := ne_of_gt h1up
      have h1u_eq : 1 + u v = A * v * (ε v) ^ (-(1 / 3 : ℝ)) := by linarith
      have hrp : (ε v) ^ (-(1 / 3 : ℝ)) = (1 + u v) / (A * v) := by
        rw [h1u_eq]
        field_simp [hA_ne, hv_ne]
      have h_eps : ε v / (A ^ 3 * v ^ 3) = 1 / (1 + u v) ^ 3 := by
        have h_inv : (ε v) ^ (1 / 3 : ℝ) = (A * v) / (1 + u v) := by
          have h_neg : (ε v) ^ (1 / 3 : ℝ) = ((ε v) ^ (-(1 / 3 : ℝ)))⁻¹ := by
            rw [Real.rpow_neg (le_of_lt hε), inv_inv]
          rw [h_neg, hrp, inv_div]
        have h_p3 : ((ε v) ^ (1 / 3 : ℝ)) ^ 3 = ε v := by
          rw [← Real.rpow_natCast ((ε v) ^ (1 / 3 : ℝ)) 3, ← Real.rpow_mul (le_of_lt hε)]
          norm_num
        rw [← h_p3, h_inv, div_pow, mul_pow]
        field_simp [hA_ne, hv_ne, h1u_ne]
      rw [h_eps]
      field_simp [hv_ne, h1u_ne]
      ring
    have h_fac : Filter.Tendsto (fun v => (6 + 8 * u v + 3 * (u v) ^ 2) / (1 + u v) ^ 3) F (nhds 6) := by
      have hnum : Filter.Tendsto (fun v => 6 + 8 * u v + 3 * (u v) ^ 2) F (nhds 6) := by
        have h8 := hu_tend0.const_mul 8
        have h3 := (hu_tend0.pow 2).const_mul 3
        simpa using ((tendsto_const_nhds (x := (6 : ℝ))).add h8).add h3
      have hden : Filter.Tendsto (fun v => (1 + u v) ^ 3) F (nhds 1) := by
        simpa using ((tendsto_const_nhds (x := (1 : ℝ))).add hu_tend0).pow 3
      have h_res := hnum.div hden one_ne_zero
      simpa [Pi.div_def] using h_res
    refine Filter.Tendsto.congr' (h_eq.mono fun _ h => h.symm) ?_
    simpa using h_vu2.mul h_fac
  have h_lin_term : Filter.Tendsto (fun v => (-3 * u v + 9 * C * v * Real.log (1 / (A * v))) / v) F (nhds (3 * b₀)) := by
    have h_eq : ∀ᶠ v in F,
        (-3 * u v + 9 * C * v * Real.log (1 / (A * v))) / v =
          3 * C * Real.log (ε v / (A ^ 3 * v ^ 3)) + 3 * b₀ + 3 * r v := by
      filter_upwards [hv_pos, h_log_split] with v hv_p hls
      have hv_ne : v ≠ 0 := ne_of_gt hv_p
      dsimp [u]
      field_simp [hv_ne]
      rw [hls]
      ring_nf
    refine Filter.Tendsto.congr' (h_eq.mono fun _ h => h.symm) ?_
    have h1 : Filter.Tendsto (fun v => 3 * C * Real.log (ε v / (A ^ 3 * v ^ 3))) F (nhds 0) := by
      simpa using h_log_ratio.const_mul (3 * C)
    have h2 : Filter.Tendsto (fun v => 3 * r v) F (nhds 0) := by
      simpa using hr.const_mul 3
    simpa using (h1.add (tendsto_const_nhds (x := 3 * b₀))).add h2
  have h_final : Filter.Tendsto
      (fun v => (ε v / (A ^ 3 * v ^ 3) - 1 + 9 * C * v * Real.log (1 / (A * v))) / v) F (nhds (3 * b₀)) := by
    have h_sum : Filter.Tendsto
        (fun v => (ε v / (A ^ 3 * v ^ 3) - 1 + 3 * u v) / v +
          (-3 * u v + 9 * C * v * Real.log (1 / (A * v))) / v) F (nhds (3 * b₀)) := by
      simpa using h_quad_term.add h_lin_term
    refine h_sum.congr' (hv_pos.mono fun v hv => ?_)
    field_simp [ne_of_gt hv]
    ring
  exact ⟨h_ratio_tend, h_final⟩

/-- First-excited-state exponential inversion: if `0 < ε v` and
`1 / v = C * log(1 / ε v) + b₁ + r v` with `C > 0` and `r(v) → 0` as `v → 0^+`, then
`ε v * exp(1 / (C v)) → exp(b₁ / C)`. -/
theorem exponential_inversion
    (ε r : ℝ → ℝ) (C b₁ : ℝ) (hC : 0 < C)
    (hpos : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0), 0 < ε v)
    (hexp : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      1 / v = C * Real.log (1 / ε v) + b₁ + r v)
    (hr : Filter.Tendsto r (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds 0)) :
    Filter.Tendsto (fun v => ε v * Real.exp (1 / (C * v)))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds (Real.exp (b₁ / C))) := by
  let F := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have h_eq : ∀ᶠ v in F, ε v * Real.exp (1 / (C * v)) = Real.exp ((b₁ + r v) / C) := by
    filter_upwards [hpos, hexp] with v hε hv_exp
    have hC_ne : C ≠ 0 := ne_of_gt hC
    have h1 : Real.log (1 / ε v) = (1 / v - b₁ - r v) / C := by
      field_simp [hC_ne]
      linarith
    rw [one_div, Real.log_inv] at h1
    have h_log : Real.log (ε v) = -(1 / (C * v)) + (b₁ + r v) / C := by
      have h2 : Real.log (ε v) = -((1 / v - b₁ - r v) / C) := by linarith
      rw [h2]
      field_simp [hC_ne]
      ring
    have h_exp_log : Real.exp (Real.log (ε v)) = ε v := Real.exp_log hε
    rw [← h_exp_log, h_log, ← Real.exp_add]
    ring_nf
  refine Filter.Tendsto.congr' (h_eq.mono fun _ h => h.symm) ?_
  have h_arg : Filter.Tendsto (fun v => (b₁ + r v) / C) F (nhds (b₁ / C)) := by
    have hnum : Filter.Tendsto (fun v => b₁ + r v) F (nhds b₁) := by
      simpa using (tendsto_const_nhds (x := b₁)).add hr
    exact hnum.div_const C
  exact Real.continuous_exp.continuousAt.tendsto.comp h_arg

end SexticSemiDirac
