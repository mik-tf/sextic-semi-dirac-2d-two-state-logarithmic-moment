import Mathlib

namespace SexticSemiDirac

/-- Pairwise centered variance identity: for any finite weight and position families with
nonzero total weight `M = ∑ i ∈ s, w i` and center `m = (∑ i ∈ s, w i * x i) / M`,
half the weighted pairwise squared difference equals `M` times the centered variance. -/
theorem centered_variance_identity
    {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (hM : (∑ i ∈ s, w i) ≠ 0) :
    (1 / 2 : ℝ) * ∑ i ∈ s, ∑ j ∈ s, w i * w j * (x i - x j) ^ 2 =
      (∑ i ∈ s, w i) * ∑ i ∈ s, w i * (x i - (∑ k ∈ s, w k * x k) / (∑ k ∈ s, w k)) ^ 2 := by
  set M : ℝ := ∑ i ∈ s, w i
  set W₁ : ℝ := ∑ i ∈ s, w i * x i
  set W₂ : ℝ := ∑ i ∈ s, w i * (x i) ^ 2
  set m : ℝ := W₁ / M
  have hmM : M * m = W₁ := mul_div_cancel₀ W₁ hM
  have h_lhs :
      ∑ i ∈ s, ∑ j ∈ s, w i * w j * (x i - x j) ^ 2 =
        2 * (M * W₂ - W₁ ^ 2) := by
    have h_expand : ∀ i j : ι,
        w i * w j * (x i - x j) ^ 2 =
          (w i * (x i) ^ 2) * w j + w i * (w j * (x j) ^ 2) - 2 * (w i * x i) * (w j * x j) := by
      intro i j
      ring
    simp_rw [h_expand, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    have h1 : ∑ i ∈ s, ∑ j ∈ s, (w i * (x i) ^ 2) * w j = W₂ * M := by
      simp_rw [← Finset.mul_sum, ← Finset.sum_mul]
      rfl
    have h2 : ∑ i ∈ s, ∑ j ∈ s, w i * (w j * (x j) ^ 2) = M * W₂ := by
      simp_rw [← Finset.mul_sum, ← Finset.sum_mul]
      rfl
    have h3 : ∑ i ∈ s, ∑ j ∈ s, 2 * (w i * x i) * (w j * x j) = 2 * W₁ * W₁ := by
      have h3' : ∀ i ∈ s, ∑ j ∈ s, 2 * (w i * x i) * (w j * x j) = (2 * (w i * x i)) * W₁ := by
        intro i _
        simp_rw [mul_assoc, ← Finset.mul_sum]
        rfl
      rw [Finset.sum_congr rfl h3', ← Finset.sum_mul]
      simp_rw [← Finset.mul_sum]
      change (2 * W₁) * W₁ = 2 * W₁ * W₁
      ring
    rw [h1, h2, h3]
    ring
  have h_rhs :
      M * ∑ i ∈ s, w i * (x i - m) ^ 2 = M * W₂ - W₁ ^ 2 := by
    have h_exp : ∀ i : ι,
        w i * (x i - m) ^ 2 = w i * (x i) ^ 2 - 2 * m * (w i * x i) + m ^ 2 * w i := by
      intro i
      ring
    simp_rw [h_exp, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
    change M * (W₂ - 2 * m * W₁ + m ^ 2 * M) = M * W₂ - W₁ ^ 2
    calc
      M * (W₂ - 2 * m * W₁ + m ^ 2 * M)
          = M * W₂ - 2 * (M * m) * W₁ + (M * m) ^ 2 := by ring
      _ = M * W₂ - 2 * W₁ * W₁ + W₁ ^ 2 := by rw [hmM]
      _ = M * W₂ - W₁ ^ 2 := by ring
  rw [h_lhs, h_rhs]
  ring

end SexticSemiDirac
