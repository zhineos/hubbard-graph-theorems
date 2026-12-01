-- SPDX-License-Identifier: Apache-2.0
module

public import Mathlib.Analysis.SpecificLimits.Basic
public import Mathlib.Analysis.Normed.Ring.InfiniteSum
public import Mathlib.Tactic

@[expose] public section

namespace HubbardMoments

private theorem scaled_shifted_geometric (a c : ℝ) (ha : 0 ≤ a) (hlt : a < 1) (j : ℕ) :
    HasSum (fun n : ℕ => c * a^(n+j)) (c * a^j * (1-a)⁻¹) := by
  convert (hasSum_geometric_of_lt_one ha hlt).mul_left (c * a^j) using 1
  funext n
  simp only [pow_add]
  ring

/-- The norm of the full, absolutely convergent two-index series when source
order zero vanishes separately, and degrees one and two cancel. The input
`v m k` already includes the inverse-interaction powers. This establishes
the geometric remainder step, not the contour/Neumann representation of a
particular spectral projector. -/
theorem pair_cubic_remainder
    {E : Type*} [NormedAddCommGroup E] [CompleteSpace E]
    (v : ℕ → ℕ → E) (b a_s a_f : ℝ) (hb : 0 ≤ b)
    (hs₀ : 0 ≤ a_s) (hs₁ : a_s < 1) (hf₀ : 0 ≤ a_f) (hf₁ : a_f < 1)
    (hbound : ∀ m k, ‖v m k‖ ≤ b * a_s^m * a_f^k)
    (hzero : ∀ k, v 0 k = 0) (hone : v 1 0 = 0)
    (htwo : v 1 1 + v 2 0 = 0) :
    ‖∑' p : ℕ × ℕ, v p.1 p.2‖ ≤
      b / (1-a_f) * (a_s*a_f^2 + a_s^2*a_f + a_s^3/(1-a_s)) := by
  have hgeomS := hasSum_geometric_of_lt_one hs₀ hs₁
  have hgeomF := hasSum_geometric_of_lt_one hf₀ hf₁
  have H (m j : ℕ) :
      HasSum (fun k => b * a_s^m * a_f^(k+j)) (b * a_s^m * a_f^j * (1-a_f)⁻¹) :=
    scaled_shifted_geometric a_f (b * a_s^m) hf₀ hf₁ j
  have hrow (m : ℕ) : Summable (v m) := by
    apply (H m 0).summable.of_norm_bounded
    intro k
    simpa using hbound m k
  have hshift (m j : ℕ) :
      ‖∑' k, v m (k+j)‖ ≤ b * a_s^m * a_f^j * (1-a_f)⁻¹ :=
    tsum_of_norm_bounded (H m j) (fun k => hbound m (k+j))
  have hprodBound : Summable (fun p : ℕ × ℕ => b * a_s^p.1 * a_f^p.2) := by
    exact (hgeomS.summable.mul_left b).mul_of_nonneg hgeomF.summable
      (by intro m; positivity) (by intro k; positivity)
  have hprod : Summable (fun p : ℕ × ℕ => v p.1 p.2) :=
    hprodBound.of_norm_bounded (fun p => hbound p.1 p.2)
  have houterBound (j : ℕ) :
      HasSum (fun m => b * a_s^(m+j) * (1-a_f)⁻¹)
        (b * (1-a_f)⁻¹ * a_s^j * (1-a_s)⁻¹) := by
    convert scaled_shifted_geometric a_s (b * (1-a_f)⁻¹) hs₀ hs₁ j using 1
    funext m
    ring
  have houter : Summable (fun m => ∑' k, v m k) := by
    apply (houterBound 0).summable.of_norm_bounded
    intro m
    simpa using hshift m 0
  have htail3 : ‖∑' m, ∑' k, v (m+3) k‖ ≤
      b * (1-a_f)⁻¹ * a_s^3 * (1-a_s)⁻¹ := by
    apply tsum_of_norm_bounded (houterBound 3)
    intro m
    simpa using hshift (m+3) 0
  let A : E := ∑' k, v 1 (k+2)
  let B : E := ∑' k, v 2 (k+1)
  let C : E := ∑' m, ∑' k, v (m+3) k
  have hfirst : v 1 1 + A = ∑' k, v 1 k := by
    simpa [Finset.sum_range_succ,hone,A] using (hrow 1).sum_add_tsum_nat_add 2
  have hsecond : v 2 0 + B = ∑' k, v 2 k := by
    simpa [Finset.sum_range_succ,B] using (hrow 2).sum_add_tsum_nat_add 1
  have hmain : (∑' p : ℕ × ℕ, v p.1 p.2) = A + B + C := by
    rw [hprod.tsum_prod]
    have hc : (∑' k, v 1 k) + (∑' k, v 2 k) + C = ∑' m, ∑' k, v m k := by
      simpa [Finset.sum_range_succ,hzero,C] using houter.sum_add_tsum_nat_add 3
    rw [← hc,← hfirst,← hsecond]
    calc
      _ = (v 1 1 + v 2 0) + (A + B + C) := by abel
      _ = _ := by rw [htwo,zero_add]
  rw [hmain]
  calc
    ‖A + B + C‖ ≤ (‖A‖ + ‖B‖) + ‖C‖ :=
      (norm_add_le _ _).trans (add_le_add (norm_add_le A B) le_rfl)
    _ ≤ (b * a_s^1 * a_f^2 * (1-a_f)⁻¹ + b * a_s^2 * a_f^1 * (1-a_f)⁻¹) +
      b * (1-a_f)⁻¹ * a_s^3 * (1-a_s)⁻¹ :=
      add_le_add (add_le_add (hshift 1 2) (hshift 2 1)) htail3
    _ = _ := by simp only [div_eq_mul_inv,pow_one]; ring

end HubbardMoments
