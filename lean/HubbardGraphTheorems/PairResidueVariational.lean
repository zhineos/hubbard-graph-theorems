-- SPDX-License-Identifier: Apache-2.0
module

public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Analysis.Normed.Operator.Basic
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic

@[expose] public section

namespace HubbardMoments

open scoped InnerProductSpace

/-- Magnitude of the negative eigenvalue for diagonal `(0,m)` and off-diagonal `a`. -/
noncomputable def trialGain (m a : ℝ) : ℝ :=
  (Real.sqrt (m^2 + 4*a^2) - m) / 2

theorem trialGain_spec {m a : ℝ} (hm : 0 ≤ m) (ha : 0 < a) :
    0 < trialGain m a ∧ trialGain m a * (m + trialGain m a) = a^2 := by
  have hrad : 0 ≤ m^2 + 4*a^2 := by positivity
  have hr := Real.sq_sqrt hrad
  have hs := Real.sqrt_nonneg (m^2 + 4*a^2)
  have hlt : m < Real.sqrt (m^2 + 4*a^2) := by
    by_contra! hle
    have hh := mul_nonneg (sub_nonneg.mpr hle)
      (add_nonneg hm hs)
    nlinarith [sq_pos_of_pos ha]
  constructor
  · unfold trialGain
    linarith
  · unfold trialGain
    nlinarith only [hr]

theorem trialGain_rationalized {m a : ℝ} (hm : 0 ≤ m) (ha : 0 < a) :
    trialGain m a = 2*a^2 / (Real.sqrt (m^2+4*a^2) + m) := by
  obtain ⟨he,hq⟩ := trialGain_spec hm ha
  have hh : Real.sqrt (m^2+4*a^2) + m = 2*(m + trialGain m a) := by
    unfold trialGain
    ring
  rw [hh, eq_div_iff (by positivity)]
  nlinarith only [hq]

section Hilbert

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Quadratic energy form, used also on unnormalized trial vectors. -/
noncomputable def pairEnergy (T D : E →L[ℝ] E) (U : ℝ) (v : E) : ℝ :=
  ⟪v,T v⟫_ℝ + U * ⟪v,D v⟫_ℝ

private theorem abs_kinetic_entry (T : E →L[ℝ] E) (x y : E) :
    |⟪x,T y⟫_ℝ| ≤ ‖T‖ * ‖x‖ * ‖y‖ := by
  calc
    _ ≤ ‖x‖ * ‖T y‖ := abs_real_inner_le_norm _ _
    _ ≤ ‖x‖ * (‖T‖ * ‖y‖) :=
      mul_le_mul_of_nonneg_left (T.le_opNorm y) (norm_nonneg x)
    _ = _ := by ring

/-- A two-vector Rayleigh test gives an exact negative energy upper bound.
`hmin` expresses ground-energy minimality in homogeneous form. -/
theorem pair_ground_energy_le_neg_gain (T D : E →L[ℝ] E) {U E₀ a : ℝ}
    {φ χ : E} (hφ : ‖φ‖ = 1) (hχ : ‖χ‖ = 1) (ho : ⟪φ,χ⟫_ℝ = 0)
    (hDφ : D φ = 0) (hDχ : D χ = χ) (hTφ : T φ = a • χ)
    (hT : ∀ x y, ⟪x,T y⟫_ℝ = ⟪y,T x⟫_ℝ)
    (ha : 0 < a) (hU : 0 ≤ U + ‖T‖)
    (hmin : ∀ v, E₀ * ‖v‖^2 ≤ pairEnergy T D U v) :
    E₀ ≤ -trialGain (U + ‖T‖) a := by
  let e := trialGain (U + ‖T‖) a
  obtain ⟨he,hq⟩ := trialGain_spec hU ha
  change 0 < e at he
  change e * (U + ‖T‖ + e) = a^2 at hq
  let v := a • φ + (-e) • χ
  have hono : ⟪a • φ, (-e) • χ⟫_ℝ = 0 := by
    simp [real_inner_smul_left,real_inner_smul_right,ho]
  have hv : ‖v‖^2 = a^2 + e^2 := by
    have hh : ‖v‖^2 = ‖a • φ‖^2 + ‖(-e) • χ‖^2 := by
      simpa only [v,pow_two] using norm_add_sq_eq_norm_sq_add_norm_sq_real hono
    rw [hh]
    simp [norm_smul,hφ,hχ,sq_abs]
  have hχχ : ⟪χ,χ⟫_ℝ = 1 := by simp [hχ]
  have htφ : ⟪φ,T φ⟫_ℝ = 0 := by rw [hTφ,real_inner_smul_right,ho,mul_zero]
  have htχφ : ⟪χ,T φ⟫_ℝ = a := by rw [hTφ,real_inner_smul_right,hχχ,mul_one]
  have htφχ : ⟪φ,T χ⟫_ℝ = a := (hT _ _).trans htχφ
  have hb : ⟪χ,T χ⟫_ℝ ≤ ‖T‖ := by
    simpa [hχ] using (le_abs_self _).trans (abs_kinetic_entry T χ χ)
  have hform : pairEnergy T D U v = -2*a^2*e + (U + ⟪χ,T χ⟫_ℝ)*e^2 := by
    dsimp only [pairEnergy,v]
    simp only [map_add,map_smul,inner_add_left,inner_add_right,real_inner_smul_left,
      real_inner_smul_right,hDφ,hDχ,htφ,htφχ,htχφ,ho,hχχ,inner_zero_right]
    ring
  have hb' := mul_le_mul_of_nonneg_right (add_le_add_left hb U) (sq_nonneg e)
  have ht : pairEnergy T D U v ≤ -e * (a^2 + e^2) := by
    rw [hform]
    nlinarith only [hb', congrArg (fun z : ℝ => z*e) hq]
  have hp : 0 < a^2 + e^2 := by positivity
  exact le_of_mul_le_mul_right ((hv ▸ hmin v).trans ht) hp

/-- Cauchy–Schwarz applied to the atomic-sector split of a normalized state. -/
theorem pair_energy_ge_neg_kinetic_leakage (T D : E →L[ℝ] E) {U : ℝ}
    {x y : E} (hn : ‖x+y‖ = 1) (ho : ⟪x,y⟫_ℝ = 0) (hxx : ⟪x,T x⟫_ℝ = 0)
    (hD : ‖y‖^2 ≤ ⟪x+y,D (x+y)⟫_ℝ) (hU : ‖T‖ ≤ U)
    (hT : ∀ v w, ⟪v,T w⟫_ℝ = ⟪w,T v⟫_ℝ) :
    -(2 * ‖T‖ * ‖y‖) ≤ pairEnergy T D U (x+y) := by
  have hn' := norm_add_sq_eq_norm_sq_add_norm_sq_real ho
  rw [hn] at hn'
  have hx : ‖x‖ ≤ 1 := by nlinarith [norm_nonneg x, sq_nonneg ‖y‖]
  have hj : 0 ≤ ‖T‖ := norm_nonneg _
  have hz : 0 ≤ ‖T‖*‖y‖ := by positivity
  have hxy' := (abs_le.mp (abs_kinetic_entry T x y)).1
  have hxy : -(‖T‖*‖y‖) ≤ ⟪x,T y⟫_ℝ := by
    have h := mul_le_mul_of_nonneg_right hx hz
    nlinarith only [h,hxy']
  have hyy := (abs_le.mp (abs_kinetic_entry T y y)).1
  have hd := mul_le_mul_of_nonneg_left hD (hj.trans hU)
  have hu := mul_le_mul_of_nonneg_right hU (sq_nonneg ‖y‖)
  have hform : ⟪x+y,T (x+y)⟫_ℝ = 2*⟪x,T y⟫_ℝ + ⟪y,T y⟫_ℝ := by
    simp only [map_add,inner_add_left,inner_add_right,hxx,zero_add,hT y x]
    ring
  rw [pairEnergy,hform]
  nlinarith only [hxy,hyy,hd,hu]

/-- Statewise lower bound on doublon expectation, given ground minimality and the atomic split.
Takes the split and its `D` inequality as hypotheses; no spectral isolation of a final group
is needed for the lower bound. -/
theorem pair_ground_doublon_lower (T D : E →L[ℝ] E) {U E₀ a : ℝ}
    {φ χ x y : E} (hφ : ‖φ‖ = 1) (hχ : ‖χ‖ = 1) (htrial : ⟪φ,χ⟫_ℝ = 0)
    (hDφ : D φ = 0) (hDχ : D χ = χ) (hTφ : T φ = a • χ)
    (hT : ∀ v w, ⟪v,T w⟫_ℝ = ⟪w,T v⟫_ℝ)
    (ha : 0 < a) (hJ : 0 < ‖T‖) (hU : ‖T‖ ≤ U)
    (hmin : ∀ v, E₀ * ‖v‖^2 ≤ pairEnergy T D U v)
    (hn : ‖x+y‖ = 1) (ho : ⟪x,y⟫_ℝ = 0) (hxx : ⟪x,T x⟫_ℝ = 0)
    (hD : ‖y‖^2 ≤ ⟪x+y,D (x+y)⟫_ℝ) (hE : pairEnergy T D U (x+y) = E₀) :
    (trialGain (U + ‖T‖) a)^2 / (4 * ‖T‖^2) ≤ ‖y‖^2 ∧
    (trialGain (U + ‖T‖) a)^2 / (4 * ‖T‖^2) ≤ ⟪x+y,D (x+y)⟫_ℝ := by
  have hu : 0 ≤ U + ‖T‖ := by linarith
  have ht := pair_ground_energy_le_neg_gain T D hφ hχ htrial hDφ hDχ hTφ hT ha hu hmin
  have hl := pair_energy_ge_neg_kinetic_leakage T D hn ho hxx hD hU hT
  rw [hE] at hl
  have hm : trialGain (U + ‖T‖) a ≤ 2 * ‖T‖ * ‖y‖ := by linarith
  have hg := (trialGain_spec hu ha).1
  have hs := mul_le_mul hm hm hg.le (by positivity : 0 ≤ 2 * ‖T‖ * ‖y‖)
  have hb : (trialGain (U+‖T‖) a)^2 / (4*‖T‖^2) ≤ ‖y‖^2 := by
    apply (div_le_iff₀ (by positivity)).2
    nlinarith only [hs]
  exact ⟨hb,hb.trans hD⟩

end Hilbert

/-- The variational constant has a simple inverse-`U` lower bound. -/
theorem trialGain_ge_inverse {a J U : ℝ} (ha : 0 < a) (haJ : a ≤ J) (hU : J ≤ U) :
    a^2 / (3*U) ≤ trialGain (U+J) a := by
  have hj : 0 < J := ha.trans_le haJ
  have hu : 0 < U := hj.trans_le hU
  obtain ⟨he,hq⟩ := trialGain_spec (show 0 ≤ U+J by positivity) ha
  have hea : trialGain (U+J) a ≤ a := by
    by_contra! hc
    have hp := mul_pos (sub_pos.mpr hc) (show 0 < trialGain (U+J) a + a by positivity)
    nlinarith [mul_nonneg he.le (show 0 ≤ U+J by positivity)]
  have hm : U+J+trialGain (U+J) a ≤ 3*U := by linarith
  exact (div_le_iff₀ (by positivity)).2 (hq.symm.trans_le
    (mul_le_mul_of_nonneg_left hm he.le))

/-- Inverse-square lower bound for the complete per-site residue once the
local-probe sum rule has identified it with the doublon expectation per site. -/
theorem total_pair_residue_ge_inverse_sq {a J U L total : ℝ}
    (ha : 0 < a) (haJ : a ≤ J) (hU : J ≤ U) (hL : 0 < L)
    (h : trialGain (U+J) a ^ 2 / (4*L*J^2) ≤ total) :
    (a^4/(36*L*J^2))/U^2 ≤ total := by
  have hj : 0 < J := ha.trans_le haJ
  have hu : 0 < U := hj.trans_le hU
  have h1 := trialGain_ge_inverse ha haJ hU
  have h2 : 0 ≤ a^2/(3*U) := by positivity
  have h3 : (a^2/(3*U))^2 ≤ trialGain (U+J) a ^ 2 := by
    simpa only [pow_two] using mul_le_mul h1 h1 h2 (h2.trans h1)
  calc
    _ = (a^2/(3*U))^2 / (4*L*J^2) := by
      field_simp
      ring
    _ ≤ trialGain (U+J) a ^ 2 / (4*L*J^2) := div_le_div_of_nonneg_right h3 (by positivity)
    _ ≤ total := h

/-- Scalar bridge to normalized residue. `lower` and `upper` are U-independent
coefficients, for example the local-probe variational and isolated-group coefficients. -/
theorem normalized_pair_residue_le {U lower upper total extra : ℝ}
    (hU : 0 < U) (hL : 0 < lower) (hR : 0 ≤ upper)
    (ht : lower/U^2 ≤ total) (he : extra ≤ upper/U^4) :
    extra/total ≤ (upper/lower)/U^2 := by
  have hh : 0 < lower/U^2 := by positivity
  calc
    extra/total ≤ (upper/U^4)/total := div_le_div_of_nonneg_right he (hh.trans_le ht).le
    _ ≤ (upper/U^4)/(lower/U^2) :=
      div_le_div_of_nonneg_left (by positivity) hh ht
    _ = (upper/lower)/U^2 := by field_simp

end HubbardMoments
