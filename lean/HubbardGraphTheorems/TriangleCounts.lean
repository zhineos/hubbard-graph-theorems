-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardMoments.FourthMoment.FermionMoment
public import HubbardGraphTheorems.Triangles

/-!
# Spectator multiplicities for the triangle traces

The fixed-spin occupation counts are those of the existing projected
configuration basis. The distinct-spin count is obtained by subtracting
the two same-spin patterns from the spin-blind two-particle pattern.
-/

@[expose] public section

namespace HubbardMoments

open Finset

section Counts

variable {ι : Type*} [Fintype ι] [DecidableEq ι] (n : Bool → ℕ)

local notation "N" => Fintype.card ι
local notation "nₑ" => (n true + n false)
local notation "B" => basis ι n

theorem occInd_descFactorial (X Y : Finset ι) (hXY : Disjoint X Y) (hn : nₑ ≤ N) :
    (∑ c ∈ B, occInd c X Y) * ((N).descFactorial (X.card+Y.card) : ℂ) =
      (B).card * ((nₑ).descFactorial X.card : ℂ) * ((N-nₑ).descFactorial Y.card : ℂ) := by
  have hchoose : ((N).choose nₑ : ℂ) ≠ 0 :=
    (Nat.cast_ne_zero.mpr (Nat.choose_pos hn).ne')
  have h₁ := sum_occInd n X Y hXY
  have h₂ := congrArg (fun x : ℕ => (x : ℂ))
    (patternCount_mul_descFactorial N nₑ X.card Y.card)
  push_cast at h₂
  apply mul_right_cancel₀ hchoose
  calc
    _ = ((∑ c ∈ B, occInd c X Y) * ((N).choose nₑ : ℂ)) *
        ((N).descFactorial (X.card+Y.card) : ℂ) := by ring
    _ = ((B).card : ℂ) * ((patternCount N nₑ X.card Y.card : ℂ) *
        ((N).descFactorial (X.card+Y.card) : ℂ)) := by rw [h₁]; ring
    _ = _ := by rw [h₂]; ring

theorem card_basis_choose_product :
    (B).card = (N).choose (n true) * (N-n true).choose (n false) := by
  rw [card_basis_bool]
  simp [patternCount]

theorem spinInd_descFactorial (s : Bool) (X Y : Finset ι) (hXY : Disjoint X Y) :
    (∑ c ∈ B, spinInd s c X Y) * ((N).descFactorial (X.card+Y.card) : ℂ) =
      (B).card * ((n s).descFactorial X.card : ℂ) * ((N-nₑ).descFactorial Y.card : ℂ) := by
  cases s
  · rw [sum_spinInd_false n X Y hXY, card_basis_choose_product]
    rw [choose_mul_choose_comm N (n true) (n false), add_comm (n true) (n false)]
    exact_mod_cast spin_count_mul N (n false) (n true) X.card Y.card
  · rw [sum_spinInd_true n X Y hXY, card_basis_choose_product]
    exact_mod_cast spin_count_mul N (n true) (n false) X.card Y.card

/-- Indicator of opposite spins at `x,z` and an empty site `y`. -/
noncomputable def mixedTriangle (c : Config ι Bool) (x y z : ι) : ℂ :=
  if (c x = some true ∧ c y = none ∧ c z = some false) ∨
     (c x = some false ∧ c y = none ∧ c z = some true) then 1 else 0

theorem mixedTriangle_eq (c : Config ι Bool) (x y z : ι) :
    mixedTriangle c x y z =
      occInd c {x,z} {y} - (spinInd true c {x,z} {y} + spinInd false c {x,z} {y}) := by
  simp only [mixedTriangle, occInd, spinInd, mem_insert, mem_singleton, forall_eq_or_imp,
    forall_eq]
  generalize c x = a
  generalize c y = b
  generalize c z = q
  rcases a with _ | ⟨_ | _⟩ <;> rcases b with _ | ⟨_ | _⟩ <;>
    rcases q with _ | ⟨_ | _⟩ <;> norm_num

/-- All site triples have the same two canonical multiplicities after
averaging over spectator configurations. The coefficients are over the
falling factorial `N(N-1)(N-2)` without division. -/
theorem triangle_pattern_counts (x y z : ι) (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z)
    (hn : nₑ ≤ N) : let r := (N-nₑ : ℕ)
    ((∑ c ∈ B, (occInd c {x} {y,z} - (spinInd true c {x,z} {y} + spinInd false c {x,z} {y}))) *
        ((N).descFactorial 3 : ℂ) =
        (B).card * (nₑ * (r.descFactorial 2 : ℂ) -
          (((n true).descFactorial 2 : ℂ) + ((n false).descFactorial 2 : ℂ)) * r)) ∧
    ((∑ c ∈ B, mixedTriangle c x y z) * ((N).descFactorial 3 : ℂ) =
        (B).card * (2 * (n true : ℂ) * n false * r)) := by
  dsimp only
  have ho₁ : Disjoint ({x} : Finset ι) {y,z} := by simp [hxy,hxz]
  have ho₂ : Disjoint ({x,z} : Finset ι) {y} := by simp [hxy.symm,hyz]
  have e₁ := occInd_descFactorial n {x} {y,z} ho₁ hn
  have e₂ := occInd_descFactorial n {x,z} {y} ho₂ hn
  have e₃ := spinInd_descFactorial n true {x,z} {y} ho₂
  have e₄ := spinInd_descFactorial n false {x,z} {y} ho₂
  have c₁ : ({y,z} : Finset ι).card = 2 := card_pair hyz
  have c₂ : ({x,z} : Finset ι).card = 2 := card_pair hxz
  simp only [c₁,c₂,card_singleton, Nat.descFactorial_one] at e₁ e₂ e₃ e₄
  norm_num only [Nat.reduceAdd] at e₁ e₂ e₃ e₄
  constructor
  · simp only [sum_sub_distrib,sum_add_distrib]
    push_cast at e₁
    linear_combination e₁-e₃-e₄
  · simp only [mixedTriangle_eq,sum_sub_distrib,sum_add_distrib]
    have two (m : ℕ) : (m.descFactorial 2 : ℂ) = (m : ℂ)*((m : ℂ)-1) := by
      rw [cast_descFactorial,prod_range_succ,prod_range_succ,prod_range_zero]
      ring
    rw [two nₑ] at e₂
    rw [two (n true)] at e₃
    rw [two (n false)] at e₄
    push_cast at e₂
    linear_combination e₂-e₃-e₄

end Counts

section Lifting

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The sign table for an oriented triangle with first edge `x → y`.
The two same-spin cases are the exchange, not two additional paths at
the same initial configuration. -/
noncomputable def projectedTriangle (c : Config ι Bool) (x y z : ι) : ℂ :=
  occInd c {x} {y,z} - (spinInd true c {x,z} {y} + spinInd false c {x,z} {y})

/-- Generic interchange of the vertex and spectator sums. -/
theorem lift_triangle_indicators {C : Type*} (B : Finset C) (h : Matrix ι ι ℂ)
    (hd : ∀ i, h i i = 0) (f : C → ι → ι → ι → ℂ) (d k : ℂ)
    (hf : ∀ x y z, x ≠ y → x ≠ z → y ≠ z → (∑ c ∈ B, f c x y z) * d = k) :
    (∑ c ∈ B, ∑ t ∈ orientedTriangles,
      triangleWeight h t.1 t.2.1 t.2.2 * f c t.1 t.2.1 t.2.2) * d =
      Matrix.trace (h ^ 3) * k := by
  rw [trace_cube_as_oriented_triangles h hd, sum_comm, sum_mul]
  have hw : (∑ t ∈ orientedTriangles, triangleWeight h t.1 t.2.1 t.2.2) =
      ∑ x, ∑ y, ∑ z, if x ≠ y ∧ y ≠ z ∧ z ≠ x then triangleWeight h x y z else 0 := by
    simp only [orientedTriangles, sum_filter, Fintype.sum_prod_type]
  rw [← hw, sum_mul]
  refine sum_congr rfl ?_
  rintro ⟨x,y,z⟩ ht
  simp only [orientedTriangles, mem_filter, mem_univ, true_and] at ht
  rw [← mul_sum, mul_assoc, hf x y z ht.1 ht.2.2.symm ht.2.1]

/-- The full weighted sums of the projected and virtual local tables.
For actual hop weights (`x → y` has coefficient `h y x`), apply this
theorem to `hᵀ`; the one-body trace is unchanged. -/
theorem triangle_tables_weighted (h : Matrix ι ι ℂ) (hd : ∀ i, h i i = 0)
    (n : Bool → ℕ) (hn : n true + n false ≤ Fintype.card ι) :
    let B := basis ι n
    let N := Fintype.card ι
    let r := N-(n true+n false)
    let d := (N.descFactorial 3 : ℂ)
    ((∑ c ∈ B, ∑ t ∈ orientedTriangles,
        triangleWeight h t.1 t.2.1 t.2.2 * projectedTriangle c t.1 t.2.1 t.2.2) * d
      = Matrix.trace (h ^ 3) * (B.card * (((n true : ℂ) + n false) * (r.descFactorial 2 : ℂ) -
        (((n true).descFactorial 2 : ℂ) + ((n false).descFactorial 2 : ℂ)) * r))) ∧
    ((∑ c ∈ B, ∑ t ∈ orientedTriangles,
        triangleWeight h t.1 t.2.1 t.2.2 * mixedTriangle c t.1 t.2.1 t.2.2) * d
      = Matrix.trace (h ^ 3) * (B.card * (2 * (n true : ℂ) * n false * r))) := by
  dsimp only
  constructor
  · refine lift_triangle_indicators _ h hd projectedTriangle _ _ ?_
    intro x y z hxy hxz hyz
    exact (triangle_pattern_counts n x y z hxy hxz hyz hn).1
  · refine lift_triangle_indicators _ h hd mixedTriangle _ _ ?_
    intro x y z hxy hxz hyz
    exact (triangle_pattern_counts n x y z hxy hxz hyz hn).2

end Lifting

end HubbardMoments
