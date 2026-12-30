import Mathlib

namespace SexticSemiDirac

/-- On the single-constraint hyperplane `∑ i ∈ s, √(a i) * c i = 0`, the `-max(T_i, T_j)`
kernel converts identically into `+min(T_i, T_j)` because `max + min = T_i + T_j` and the
separated cross-sums vanish. -/
theorem max_to_min_hyperplane
    {ι : Type*} (s : Finset ι) (a T c : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i)
    (hzero : ∑ i ∈ s, Real.sqrt (a i) * c i = 0) :
    -∑ i ∈ s, ∑ j ∈ s, Real.sqrt (a i * a j) * c i * c j * max (T i) (T j) =
      ∑ i ∈ s, ∑ j ∈ s, Real.sqrt (a i * a j) * c i * c j * min (T i) (T j) := by
  let d : ι → ℝ := fun i => Real.sqrt (a i) * c i
  have hd : ∑ i ∈ s, d i = 0 := hzero
  have h_prod : ∀ i ∈ s, ∀ j ∈ s,
      Real.sqrt (a i * a j) * c i * c j = d i * d j := by
    intro i hi j _
    rw [Real.sqrt_mul (ha i hi)]
    dsimp [d]
    ring
  have h_lhs_rewrite :
      ∑ i ∈ s, ∑ j ∈ s, Real.sqrt (a i * a j) * c i * c j * max (T i) (T j) =
        ∑ i ∈ s, ∑ j ∈ s, d i * d j * max (T i) (T j) := by
    refine Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => ?_
    rw [h_prod i hi j hj]
  have h_rhs_rewrite :
      ∑ i ∈ s, ∑ j ∈ s, Real.sqrt (a i * a j) * c i * c j * min (T i) (T j) =
        ∑ i ∈ s, ∑ j ∈ s, d i * d j * min (T i) (T j) := by
    refine Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => ?_
    rw [h_prod i hi j hj]
  rw [h_lhs_rewrite, h_rhs_rewrite]
  have h_term : ∀ i j : ι,
      -(d i * d j * max (T i) (T j)) =
        d i * d j * min (T i) (T j) - (d i * T i) * d j - d i * (d j * T j) := by
    intro i j
    have hmm : max (T i) (T j) + min (T i) (T j) = T i + T j := max_add_min (T i) (T j)
    have hmax : max (T i) (T j) = T i + T j - min (T i) (T j) := by linarith
    rw [hmax]
    ring
  rw [← Finset.sum_neg_distrib]
  simp_rw [← Finset.sum_neg_distrib, h_term, Finset.sum_sub_distrib]
  have h_van1 : ∑ i ∈ s, ∑ j ∈ s, (d i * T i) * d j = 0 := by
    have : ∀ i ∈ s, ∑ j ∈ s, (d i * T i) * d j = (d i * T i) * ∑ j ∈ s, d j := fun i _ =>
      (Finset.mul_sum s d (d i * T i)).symm
    rw [Finset.sum_congr rfl this]
    simp [hd]
  have h_van2 : ∑ i ∈ s, ∑ j ∈ s, d i * (d j * T j) = 0 := by
    have : ∀ i ∈ s, ∑ j ∈ s, d i * (d j * T j) = d i * ∑ j ∈ s, d j * T j := fun i _ =>
      (Finset.mul_sum s (fun j => d j * T j) (d i)).symm
    rw [Finset.sum_congr rfl this, ← Finset.sum_mul, hd, zero_mul]
  rw [h_van1, h_van2]
  ring

/-- Exact rescaling identity for `T_j = 16^j`: normalizing `min(16^i, 16^j)` by `4^i * 4^j`
produces the Kac-Murdock-Szego kernel `(1/4)^{|i - j|}`. -/
theorem kms_rescaled_kernel (i j : ℕ) :
    min ((16 : ℝ) ^ i) ((16 : ℝ) ^ j) / ((4 : ℝ) ^ i * (4 : ℝ) ^ j) =
      (1 / 4 : ℝ) ^ (Nat.dist i j) := by
  have h16 : (16 : ℝ) = (4 : ℝ) ^ 2 := by norm_num
  rcases le_total i j with hij | hji
  · have hmin : min ((16 : ℝ) ^ i) ((16 : ℝ) ^ j) = (16 : ℝ) ^ i :=
      min_eq_left (pow_le_pow_right₀ (by norm_num) hij)
    have hdist : Nat.dist i j = j - i := Nat.dist_eq_sub_of_le hij
    rw [hmin, hdist, h16, ← pow_mul]
    have hj : j = i + (j - i) := (Nat.add_sub_of_le hij).symm
    conv_lhs => rhs; rw [hj, pow_add]
    have hpow_ne : (4 : ℝ) ^ i ≠ 0 := pow_ne_zero _ (by norm_num)
    have hpow_ne2 : (4 : ℝ) ^ (j - i) ≠ 0 := pow_ne_zero _ (by norm_num)
    calc
      (4 : ℝ) ^ (2 * i) / ((4 : ℝ) ^ i * ((4 : ℝ) ^ i * (4 : ℝ) ^ (j - i)))
          = ((4 : ℝ) ^ i * (4 : ℝ) ^ i) / (((4 : ℝ) ^ i * (4 : ℝ) ^ i) * (4 : ℝ) ^ (j - i)) := by
            rw [two_mul, pow_add]; ring
      _ = 1 / (4 : ℝ) ^ (j - i) := by field_simp [hpow_ne, hpow_ne2]
      _ = (1 / 4 : ℝ) ^ (j - i) := by rw [div_pow, one_pow]
  · have hmin : min ((16 : ℝ) ^ i) ((16 : ℝ) ^ j) = (16 : ℝ) ^ j :=
      min_eq_right (pow_le_pow_right₀ (by norm_num) hji)
    have hdist : Nat.dist i j = i - j := by
      rw [Nat.dist_comm]
      exact Nat.dist_eq_sub_of_le hji
    rw [hmin, hdist, h16, ← pow_mul]
    have hi : i = j + (i - j) := (Nat.add_sub_of_le hji).symm
    conv_lhs => rhs; rw [hi, pow_add]
    have hpow_ne : (4 : ℝ) ^ j ≠ 0 := pow_ne_zero _ (by norm_num)
    have hpow_ne2 : (4 : ℝ) ^ (i - j) ≠ 0 := pow_ne_zero _ (by norm_num)
    calc
      (4 : ℝ) ^ (2 * j) / (((4 : ℝ) ^ j * (4 : ℝ) ^ (i - j)) * (4 : ℝ) ^ j)
          = ((4 : ℝ) ^ j * (4 : ℝ) ^ j) / (((4 : ℝ) ^ j * (4 : ℝ) ^ j) * (4 : ℝ) ^ (i - j)) := by
            rw [two_mul, pow_add]; ring
      _ = 1 / (4 : ℝ) ^ (i - j) := by field_simp [hpow_ne, hpow_ne2]
      _ = (1 / 4 : ℝ) ^ (i - j) := by rw [div_pow, one_pow]

private lemma sum_geom_quarter_le (m : ℕ) :
    ∑ k ∈ Finset.Ico 1 (m + 1), (1 / 4 : ℝ) ^ k ≤ (1 / 3 : ℝ) := by
  have hgeo : ∑ k ∈ Finset.range (m + 1), (1 / 4 : ℝ) ^ k =
      4 / 3 - 4 / 3 * (1 / 4 : ℝ) ^ (m + 1) := by
    rw [geom_sum_eq (by norm_num)]
    ring
  have hsplit : ∑ k ∈ Finset.range (m + 1), (1 / 4 : ℝ) ^ k =
      1 + ∑ k ∈ Finset.Ico 1 (m + 1), (1 / 4 : ℝ) ^ k := by
    have h0 : Finset.range (m + 1) = insert 0 (Finset.Ico 1 (m + 1)) := by
      ext k
      simp only [Finset.mem_range, Finset.mem_insert, Finset.mem_Ico]
      omega
    rw [h0, Finset.sum_insert (by simp), pow_zero]
  have hpos : 0 ≤ (1 / 4 : ℝ) ^ (m + 1) := by positivity
  linarith

private lemma row_offdiag_sum_le (n : ℕ) (i : Fin n) :
    ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, (1 / 4 : ℝ) ^ (Nat.dist i.val j.val) ≤ (2 / 3 : ℝ) := by
  let S_left := (Finset.univ : Finset (Fin n)).filter (fun j : Fin n => j.val < i.val)
  let S_right := (Finset.univ : Finset (Fin n)).filter (fun j : Fin n => i.val < j.val)
  have hpart : (Finset.univ : Finset (Fin n)).erase i = S_left ∪ S_right := by
    ext j
    simp only [S_left, S_right, Finset.mem_erase, Finset.mem_univ, Finset.mem_union,
      Finset.mem_filter, and_true, true_and]
    constructor
    · intro hne
      have hval : j.val ≠ i.val := fun h => hne (Fin.ext h)
      omega
    · rintro (hlt | hgt)
      · exact Fin.ne_of_lt hlt
      · exact Fin.ne_of_gt hgt
  have hdisj : Disjoint S_left S_right := by
    rw [Finset.disjoint_left]
    intro j hj1 hj2
    simp only [S_left, S_right, Finset.mem_filter, Finset.mem_univ, true_and] at hj1 hj2
    omega
  rw [hpart, Finset.sum_union hdisj]
  have h_left : ∑ j ∈ S_left, (1 / 4 : ℝ) ^ (Nat.dist i.val j.val) ≤ (1 / 3 : ℝ) := by
    have hsum_eq : ∑ j ∈ S_left, (1 / 4 : ℝ) ^ (Nat.dist i.val j.val) =
        ∑ j ∈ S_left, (1 / 4 : ℝ) ^ (i.val - j.val) := by
      refine Finset.sum_congr rfl fun j hj => ?_
      simp only [S_left, Finset.mem_filter, Finset.mem_univ, true_and] at hj
      rw [Nat.dist_comm, Nat.dist_eq_sub_of_le (le_of_lt hj)]
    rw [hsum_eq]
    have himg_eq : ∑ j ∈ S_left, (1 / 4 : ℝ) ^ (i.val - j.val) =
        ∑ k ∈ S_left.image (fun j => i.val - j.val), (1 / 4 : ℝ) ^ k := by
      symm
      refine Finset.sum_image fun j1 hj1 j2 hj2 heq => ?_
      simp only [S_left, Finset.mem_coe, Finset.mem_filter, Finset.mem_univ, true_and] at hj1 hj2
      exact Fin.ext (by omega)
    rw [himg_eq]
    have hsub : S_left.image (fun j => i.val - j.val) ⊆ Finset.Ico 1 (n + 1) := by
      intro k hk
      rcases Finset.mem_image.mp hk with ⟨j, hj, rfl⟩
      simp only [S_left, Finset.mem_filter, Finset.mem_univ, true_and] at hj
      simp only [Finset.mem_Ico]
      omega
    have hle : ∑ k ∈ S_left.image (fun j => i.val - j.val), (1 / 4 : ℝ) ^ k ≤
        ∑ k ∈ Finset.Ico 1 (n + 1), (1 / 4 : ℝ) ^ k :=
      Finset.sum_le_sum_of_subset_of_nonneg hsub (fun _ _ _ => by positivity)
    exact hle.trans (sum_geom_quarter_le n)
  have h_right : ∑ j ∈ S_right, (1 / 4 : ℝ) ^ (Nat.dist i.val j.val) ≤ (1 / 3 : ℝ) := by
    have hsum_eq : ∑ j ∈ S_right, (1 / 4 : ℝ) ^ (Nat.dist i.val j.val) =
        ∑ j ∈ S_right, (1 / 4 : ℝ) ^ (j.val - i.val) := by
      refine Finset.sum_congr rfl fun j hj => ?_
      simp only [S_right, Finset.mem_filter, Finset.mem_univ, true_and] at hj
      rw [Nat.dist_eq_sub_of_le (le_of_lt hj)]
    rw [hsum_eq]
    have himg_eq : ∑ j ∈ S_right, (1 / 4 : ℝ) ^ (j.val - i.val) =
        ∑ k ∈ S_right.image (fun j => j.val - i.val), (1 / 4 : ℝ) ^ k := by
      symm
      refine Finset.sum_image fun j1 hj1 j2 hj2 heq => ?_
      simp only [S_right, Finset.mem_coe, Finset.mem_filter, Finset.mem_univ, true_and] at hj1 hj2
      exact Fin.ext (by omega)
    rw [himg_eq]
    have hsub : S_right.image (fun j => j.val - i.val) ⊆ Finset.Ico 1 (n + 1) := by
      intro k hk
      rcases Finset.mem_image.mp hk with ⟨j, hj, rfl⟩
      simp only [S_right, Finset.mem_filter, Finset.mem_univ, true_and] at hj
      simp only [Finset.mem_Ico]
      omega
    have hle : ∑ k ∈ S_right.image (fun j => j.val - i.val), (1 / 4 : ℝ) ^ k ≤
        ∑ k ∈ Finset.Ico 1 (n + 1), (1 / 4 : ℝ) ^ k :=
      Finset.sum_le_sum_of_subset_of_nonneg hsub (fun _ _ _ => by positivity)
    exact hle.trans (sum_geom_quarter_le n)
  linarith

/-- Uniform `1/3` spectral lower bound for the finite Kac-Murdock-Szego matrix
`M_{ij} = (1/4)^{|i - j|}` on all finite real vectors `x : Fin n → ℝ`. -/
theorem kms_diagonal_dominance
    (n : ℕ) (x : Fin n → ℝ) :
    (1 / 3 : ℝ) * ∑ i : Fin n, (x i) ^ 2 ≤
      ∑ i : Fin n, ∑ j : Fin n, x i * x j * (1 / 4 : ℝ) ^ (Nat.dist i.val j.val) := by
  let w : Fin n → Fin n → ℝ := fun i j => (1 / 4 : ℝ) ^ (Nat.dist i.val j.val)
  have hw_sym : ∀ i j, w i j = w j i := fun i j => by
    simp [w, Nat.dist_comm]
  have hw_nonneg : ∀ i j, 0 ≤ w i j := fun i j => by positivity
  have hdiag : ∀ i : Fin n, w i i = 1 := fun i => by simp [w, Nat.dist_self]
  have h_split :
      ∑ i : Fin n, ∑ j : Fin n, x i * x j * w i j =
        ∑ i : Fin n, (x i) ^ 2 +
          ∑ i : Fin n, ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, x i * x j * w i j := by
    have hrow : ∀ i : Fin n,
        ∑ j : Fin n, x i * x j * w i j =
          (x i) ^ 2 + ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, x i * x j * w i j := by
      intro i
      rw [← Finset.add_sum_erase (Finset.univ : Finset (Fin n)) (fun j => x i * x j * w i j) (Finset.mem_univ i)]
      rw [hdiag i]
      ring
    simp_rw [hrow, Finset.sum_add_distrib]
  have h_cross :
      -(1 / 2 : ℝ) * ∑ i : Fin n, ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i,
          ((x i) ^ 2 + (x j) ^ 2) * w i j ≤
        ∑ i : Fin n, ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, x i * x j * w i j := by
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    have hsq : 0 ≤ (x i + x j) ^ 2 := sq_nonneg _
    have hle : -(1 / 2 : ℝ) * ((x i) ^ 2 + (x j) ^ 2) ≤ x i * x j := by linarith
    calc
      -(1 / 2 : ℝ) * (((x i) ^ 2 + (x j) ^ 2) * w i j)
          = (-(1 / 2 : ℝ) * ((x i) ^ 2 + (x j) ^ 2)) * w i j := by ring
      _ ≤ (x i * x j) * w i j := mul_le_mul_of_nonneg_right hle (hw_nonneg i j)
  have h_sym_sum :
      ∑ i : Fin n, ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, (x j) ^ 2 * w i j =
        ∑ i : Fin n, ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, (x i) ^ 2 * w i j := by
    have h1 : ∀ i : Fin n,
        ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, (x j) ^ 2 * w i j =
          ∑ j : Fin n, (if j = i then 0 else (x j) ^ 2 * w i j) := by
      intro i
      rw [← Finset.sum_erase_add (Finset.univ : Finset (Fin n)) (fun j => if j = i then 0 else (x j) ^ 2 * w i j) (Finset.mem_univ i)]
      simp only [ite_true, add_zero]
      refine Finset.sum_congr rfl fun j hj => ?_
      exact (ite_eq_right_iff.mpr fun hji => absurd hji (Finset.ne_of_mem_erase hj)).symm
    have h2 : ∀ i : Fin n,
        ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, (x i) ^ 2 * w i j =
          ∑ j : Fin n, (if i = j then 0 else (x i) ^ 2 * w i j) := by
      intro i
      rw [← Finset.sum_erase_add (Finset.univ : Finset (Fin n)) (fun j => if i = j then 0 else (x i) ^ 2 * w i j) (Finset.mem_univ i)]
      simp only [ite_true, add_zero]
      refine Finset.sum_congr rfl fun j hj => ?_
      exact (ite_eq_right_iff.mpr fun hij => absurd hij.symm (Finset.ne_of_mem_erase hj)).symm
    simp_rw [h1, h2]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [hw_sym j i]
  have h_bound_double :
      (1 / 2 : ℝ) * ∑ i : Fin n, ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i,
          ((x i) ^ 2 + (x j) ^ 2) * w i j ≤
        (2 / 3 : ℝ) * ∑ i : Fin n, (x i) ^ 2 := by
    have hadd :
        ∑ i : Fin n, ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, ((x i) ^ 2 + (x j) ^ 2) * w i j =
          2 * ∑ i : Fin n, (x i) ^ 2 * ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, w i j := by
      have hsep :
          ∀ i : Fin n,
            ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, ((x i) ^ 2 + (x j) ^ 2) * w i j =
              ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, (x i) ^ 2 * w i j +
              ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, (x j) ^ 2 * w i j := by
        intro i
        simp_rw [add_mul, Finset.sum_add_distrib]
      simp_rw [hsep, Finset.sum_add_distrib, h_sym_sum, ← two_mul, ← Finset.mul_sum]
    rw [hadd]
    have hrow_sum :
        ∑ i : Fin n, (x i) ^ 2 * ∑ j ∈ (Finset.univ : Finset (Fin n)).erase i, w i j ≤
          (2 / 3 : ℝ) * ∑ i : Fin n, (x i) ^ 2 := by
      rw [Finset.mul_sum]
      refine Finset.sum_le_sum fun i _ => ?_
      rw [mul_comm (2 / 3 : ℝ)]
      exact mul_le_mul_of_nonneg_left (row_offdiag_sum_le n i) (sq_nonneg (x i))
    linarith
  change (1 / 3 : ℝ) * ∑ i : Fin n, (x i) ^ 2 ≤ ∑ i : Fin n, ∑ j : Fin n, x i * x j * w i j
  rw [h_split]
  linarith

end SexticSemiDirac
