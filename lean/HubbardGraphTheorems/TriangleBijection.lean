-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardGraphTheorems.TriangleTrace

/-!
# Canonical representatives of cubic closed paths

These lemmas construct and score a representative for each temporal order,
independently of the spectator orbitals or the ordering in the Fock basis.
-/

@[expose] public section

namespace HubbardMoments

open Finset

section Representatives

variable {ι σ : Type*} [DecidableEq ι] [DecidableEq σ]

theorem CanHop.of_mem_free {S : FockState ι σ} {x y : ι} {s : σ}
    (hxy : x ≠ y) (hx : (x,s) ∈ S) (hy : (y,s) ∉ S) : CanHop S (x,y) s :=
  ⟨hxy,hx,fun e => hy (mem_of_mem_erase e)⟩

/-- A relay through a free orbital of the active spin can hop over
an opposite-spin spectator without changing its fermion sign. -/
theorem relay_states {S : FockState ι σ} {x y z : ι} {s : σ}
    (hy : (y,s) ∉ S) :
    hopEnd (hopEnd S (x,y) s) (y,z) s = hopEnd S (x,z) s := by
  have hy' : (y,s) ∉ S.erase (x,s) := fun e => hy (mem_of_mem_erase e)
  simp only [hopEnd,erase_insert hy']

theorem exchange_states {S : FockState ι σ} {x y z : ι} {s : σ}
    (hx : (x,s) ∈ S) (hxz : x ≠ z) (hyz : y ≠ z) :
    hopEnd (hopEnd S (x,y) s) (z,x) s = insert (y,s) (S.erase (z,s)) := by
  have hx' : (x,s) ∈ S.erase (z,s) :=
    mem_erase.2 ⟨fun e => hxz (congrArg Prod.fst e),hx⟩
  have hy' : (y,s) ≠ (z,s) := fun e => hyz (congrArg Prod.fst e)
  simp only [hopEnd]
  rw [erase_insert_of_ne hy',erase_right_comm,insert_comm,insert_erase hx']

theorem relay_representative {S : FockState ι σ} {x y z : ι} {s : σ}
    (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z)
    (hx : (x,s) ∈ S) (hy : (y,s) ∉ S) (hz : (z,s) ∉ S) :
    CanHop S (x,y) s ∧
      CanHop (hopEnd S (x,y) s) (y,z) s ∧
      CanHop (hopEnd (hopEnd S (x,y) s) (y,z) s) (z,x) s ∧
      hopEnd (hopEnd (hopEnd S (x,y) s) (y,z) s) (z,x) s = S := by
  refine ⟨CanHop.of_mem_free hxy hx hy,?_,?_,?_⟩
  · apply CanHop.of_mem_free hyz
    · simp [hopEnd]
    · simp [hopEnd,hyz.symm,hz]
  · rw [relay_states hy]
    apply CanHop.of_mem_free hxz.symm
    · simp [hopEnd]
    · simp [hopEnd,hxz]
  · rw [relay_states hy]
    have hz' : (z,s) ∉ S.erase (x,s) := fun e => hz (mem_of_mem_erase e)
    simp [hopEnd,erase_insert hz',insert_erase hx]

theorem exchange_representative {S : FockState ι σ} {x y z : ι} {s : σ}
    (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z)
    (hx : (x,s) ∈ S) (hy : (y,s) ∉ S) (hz : (z,s) ∈ S) :
    CanHop S (x,y) s ∧
      CanHop (hopEnd S (x,y) s) (z,x) s ∧
      CanHop (hopEnd (hopEnd S (x,y) s) (z,x) s) (y,z) s ∧
      hopEnd (hopEnd (hopEnd S (x,y) s) (z,x) s) (y,z) s = S := by
  refine ⟨CanHop.of_mem_free hxy hx hy,?_,?_,?_⟩
  · apply CanHop.of_mem_free hxz.symm
    · simp [hopEnd,hyz.symm,hxz.symm,hz]
    · simp [hopEnd,hxy]
  · rw [exchange_states hx hxz hyz]
    apply CanHop.of_mem_free hyz
    · simp
    · simp [hyz.symm]
  · rw [exchange_states hx hxz hyz]
    have hy' : (y,s) ∉ S.erase (z,s) := fun e => hy (mem_of_mem_erase e)
    simp [hopEnd,erase_insert hy',insert_erase hz]

end Representatives

section Codec

variable {ι σ : Type*} [DecidableEq ι] [DecidableEq σ]

abbrev CubicStep (ι σ : Type*) := (ι × ι) × σ
abbrev CubicWalk (ι σ : Type*) := CubicStep ι σ × CubicStep ι σ × CubicStep ι σ
abbrev CubicRoute (ι σ : Type*) := (ι × ι × ι) × σ

def cubicAdvance (S : FockState ι σ) (p : CubicStep ι σ) := hopEnd S p.1 p.2

def AdmissibleCubic (S : FockState ι σ) (w : CubicWalk ι σ) : Prop :=
  CanHop S w.1.1 w.1.2 ∧
  CanHop (cubicAdvance S w.1) w.2.1.1 w.2.1.2 ∧
  CanHop (cubicAdvance (cubicAdvance S w.1) w.2.1) w.2.2.1 w.2.2.2 ∧
  cubicAdvance (cubicAdvance (cubicAdvance S w.1) w.2.1) w.2.2 = S

def AdmissibleRoute (S : FockState ι σ) (r : CubicRoute ι σ) : Prop :=
  let ((x,y,z),s) := r
  x≠y ∧ x≠z ∧ y≠z ∧ (x,s) ∈ S ∧ (y,s) ∉ S

instance canHopDecidable (S : FockState ι σ) (p : ι × ι) (s : σ) :
    Decidable (CanHop S p s) := by unfold CanHop; infer_instance

instance admissibleCubicDecidable (S : FockState ι σ) (w : CubicWalk ι σ) :
    Decidable (AdmissibleCubic S w) := by unfold AdmissibleCubic; infer_instance

instance admissibleRouteDecidable (S : FockState ι σ) (r : CubicRoute ι σ) :
    Decidable (AdmissibleRoute S r) := by
  rcases r with ⟨⟨x,y,z⟩,s⟩
  dsimp [AdmissibleRoute]
  infer_instance

def cubicEncode (S : FockState ι σ) (r : CubicRoute ι σ) : CubicWalk ι σ :=
  let ((x,y,z),s) := r
  if (z,s) ∈ S then (((x,y),s),((z,x),s),((y,z),s))
  else (((x,y),s),((y,z),s),((z,x),s))

def cubicDecode (p : CubicWalk ι σ) : CubicRoute ι σ :=
  let (((x,y),s),((a,b),_),_) := p
  ((x,y,if a=y then b else a),s)

theorem cubicEncode_admissible {S : FockState ι σ} {r : CubicRoute ι σ}
    (h : AdmissibleRoute S r) : AdmissibleCubic S (cubicEncode S r) := by
  rcases r with ⟨⟨x,y,z⟩,s⟩
  obtain ⟨hxy,hxz,hyz,hx,hy⟩ := h
  by_cases h : (z,s) ∈ S
  · simpa only [cubicEncode,ite_eq_left h,AdmissibleCubic,cubicAdvance]
      using exchange_representative hxy hxz hyz hx hy h
  · simpa only [cubicEncode,ite_eq_right h,AdmissibleCubic,cubicAdvance]
      using relay_representative hxy hxz hyz hx hy h

theorem cubicDecode_encode {S : FockState ι σ} {r : CubicRoute ι σ}
    (h : AdmissibleRoute S r) : cubicDecode (cubicEncode S r) = r := by
  rcases r with ⟨⟨x,y,z⟩,s⟩
  obtain ⟨_,_,hyz,_,_⟩ := h
  by_cases h : (z,s) ∈ S <;> simp [cubicEncode,cubicDecode,h,hyz.symm]

theorem CanHop.target_not_mem {S : FockState ι σ} {p : ι × ι} {s : σ}
    (h : CanHop S p s) : (p.2,s) ∉ S :=
  fun e => h.2.2 (mem_erase.2 ⟨fun k => h.1 (congrArg Prod.fst k).symm,e⟩)

theorem unaffected_third_orbital {S : FockState ι σ} {x y z : ι} {s : σ}
    (hxz : x ≠ z) (hyz : y ≠ z) :
    (z,s) ∈ hopEnd S (x,y) s ↔ (z,s) ∈ S := by
  simp [hopEnd,hxz.symm,hyz.symm]

/-- Each closed Fock history has a unique canonical, directed route. This
statement does not assume that the second state is projected; admissibility
in any chosen intermediate sector can be tested on the encoded states. -/
theorem cubicDecode_admissible_encode {S : FockState ι σ} {w : CubicWalk ι σ}
    (h : AdmissibleCubic S w) :
    AdmissibleRoute S (cubicDecode w) ∧ cubicEncode S (cubicDecode w) = w := by
  rcases w with ⟨⟨⟨x,y⟩,s⟩,⟨⟨a,b⟩,t⟩,⟨⟨c,d⟩,u⟩⟩
  change CanHop S (x,y) s ∧ CanHop (hopEnd S (x,y) s) (a,b) t ∧
    CanHop (hopEnd (hopEnd S (x,y) s) (a,b) t) (c,d) u ∧
    hopEnd (hopEnd (hopEnd S (x,y) s) (a,b) t) (c,d) u = S at h
  obtain ⟨hp,hq,hr,hcl⟩ := h
  obtain ⟨hs,ht,hcycle⟩ := closed_steps_orbital_triangle hp hq hr hcl
  dsimp only at hcycle
  subst t
  subst u
  have hxy : x ≠ y := hp.1
  have hy := hp.target_not_mem
  rcases hcycle with ⟨hq₁,hr₁,hr₂⟩ | ⟨hr₁,hq₁,hq₂⟩
  · subst a
    subst c
    subst d
    have hxz : x ≠ b := Ne.symm hr.1
    have hyz : y ≠ b := hq.1
    have hz : (b,s) ∉ S := fun e => hq.target_not_mem
      ((unaffected_third_orbital hxz hyz).2 e)
    simp [cubicDecode,cubicEncode,AdmissibleRoute,hz,hxy,hxz,hyz,hp.2.1,hy]
  · subst c
    subst a
    subst b
    have hxz : x ≠ d := Ne.symm hq.1
    have hyz : y ≠ d := hr.1
    have hz : (d,s) ∈ S := (unaffected_third_orbital hxz hyz).1 hq.2.1
    simp [cubicDecode,cubicEncode,AdmissibleRoute,hz,hxy,hxz,hyz,hyz.symm,hp.2.1,hy]

noncomputable def cubicStepWeight (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (S : FockState ι σ) (p : CubicStep ι σ) : ℂ :=
  h p.1.2 p.1.1 * hopSign ord S (p.1.1,p.2) (p.1.2,p.2)

noncomputable def cubicWalkWeight (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (S : FockState ι σ) (w : CubicWalk ι σ) : ℂ :=
  cubicStepWeight h ord S w.1 *
  cubicStepWeight h ord (cubicAdvance S w.1) w.2.1 *
  cubicStepWeight h ord (cubicAdvance (cubicAdvance S w.1) w.2.1) w.2.2

open scoped Matrix in
theorem cubicEncode_weight (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    {S : FockState ι σ} {x y z : ι} {s : σ}
    (hr : AdmissibleRoute S ((x,y,z),s)) :
    cubicWalkWeight h ord S (cubicEncode S ((x,y,z),s)) =
      (if (z,s) ∈ S then -1 else 1) * triangleWeight hᵀ x y z := by
  obtain ⟨hxy,hxz,hyz,hx,hy⟩ := hr
  by_cases hz : (z,s) ∈ S
  · simp only [cubicEncode,ite_eq_left hz,cubicWalkWeight,cubicStepWeight,cubicAdvance,
      triangleWeight,Matrix.transpose_apply]
    rw [exchange_states hx hxz hyz]
    have e := hopSign_triangle_exchange ord hz hx hy (fun e => hxz (congrArg Prod.fst e).symm)
    simp only [hopEnd]
    linear_combination (h y x * h z y * h x z) * e
  · simp only [cubicEncode,ite_eq_right hz,cubicWalkWeight,cubicStepWeight,cubicAdvance,
      triangleWeight,Matrix.transpose_apply,one_mul]
    rw [relay_states hy]
    have e := hopSign_triangle_circulation ord hy hz (x := (x,s))
    simp only [hopEnd]
    linear_combination (h y x * h z y * h x z) * e

end Codec

section Reindex

variable {ι σ : Type*} [Fintype ι] [DecidableEq ι] [Fintype σ] [DecidableEq σ]

def cubicIntermediate (S : FockState ι σ) (B C : Finset (FockState ι σ))
    (w : CubicWalk ι σ) : Prop :=
  cubicAdvance S w.1 ∈ B ∧ cubicAdvance (cubicAdvance S w.1) w.2.1 ∈ C

instance cubicIntermediateDecidable (S : FockState ι σ) (B C : Finset (FockState ι σ))
    (w : CubicWalk ι σ) : Decidable (cubicIntermediate S B C w) := by
  unfold cubicIntermediate
  infer_instance

theorem reindex_cubic_weight (S : FockState ι σ) (B C : Finset (FockState ι σ))
    (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ) :
    (∑ w ∈ (univ : Finset (CubicWalk ι σ)).filter
      (fun w => AdmissibleCubic S w ∧ cubicIntermediate S B C w),
      cubicWalkWeight h ord S w) =
    ∑ r ∈ (univ : Finset (CubicRoute ι σ)).filter
      (fun r => AdmissibleRoute S r ∧ cubicIntermediate S B C (cubicEncode S r)),
      cubicWalkWeight h ord S (cubicEncode S r) := by
  classical
  refine sum_nbij' cubicDecode (cubicEncode S) ?_ ?_ ?_ ?_ ?_
  · intro w hw
    simp only [mem_filter,mem_univ,true_and] at hw ⊢
    have ⟨had,he⟩ := cubicDecode_admissible_encode hw.1
    exact ⟨had,he.symm ▸ hw.2⟩
  · intro r hr
    simp only [mem_filter,mem_univ,true_and] at hr ⊢
    exact ⟨cubicEncode_admissible hr.1,hr.2⟩
  · intro w hw
    exact (cubicDecode_admissible_encode (mem_filter.1 hw).2.1).2
  · intro r hr
    exact cubicDecode_encode (mem_filter.1 hr).2.1
  · intro w hw
    rw [(cubicDecode_admissible_encode (mem_filter.1 hw).2.1).2]

theorem hopFold_eq_cubicStep_sum (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (B : Finset (FockState ι σ)) (S : FockState ι σ) (f : FockState ι σ → ℂ) :
    hopFold h ord B S f = ∑ p : CubicStep ι σ,
      if CanHop S p.1 p.2 ∧ cubicAdvance S p ∈ B then
        cubicStepWeight h ord S p * f (cubicAdvance S p) else 0 := by
  classical
  conv_rhs => rw [Fintype.sum_prod_type]
  simp only [hopFold,arcs,sum_filter,SimpleGraph.top_adj,CanHop,cubicAdvance,cubicStepWeight]
  refine sum_congr rfl fun p _ => ?_
  by_cases hp : p.1 = p.2 <;> simp [hp,and_assoc]

theorem cubic_walks_by_sector_route (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (A B C : Finset (FockState ι σ)) :
    walkClosed h ord A B C =
      ∑ S ∈ A, ∑ r ∈ (univ : Finset (CubicRoute ι σ)).filter
        (fun r => AdmissibleRoute S r ∧ cubicIntermediate S B C (cubicEncode S r)),
        cubicWalkWeight h ord S (cubicEncode S r) := by
  classical
  unfold walkClosed
  refine sum_congr rfl fun S _ => ?_
  rw [← reindex_cubic_weight]
  simp only [hopFold_eq_cubicStep_sum,sum_filter,mem_singleton]
  conv_rhs => rw [Fintype.sum_prod_type]
  refine sum_congr rfl fun p _ => ?_
  conv_rhs => rw [Fintype.sum_prod_type]
  simp only [AdmissibleCubic,cubicIntermediate]
  by_cases hp : CanHop S p.1 p.2 ∧ cubicAdvance S p ∈ B
  · rw [ite_eq_left hp,mul_sum]
    refine sum_congr rfl fun q _ => ?_
    by_cases hq : CanHop (cubicAdvance S p) q.1 q.2 ∧ cubicAdvance (cubicAdvance S p) q ∈ C
    · rw [ite_eq_left hq]
      simp only [mul_sum]
      refine sum_congr rfl fun r _ => ?_
      by_cases hr : CanHop (cubicAdvance (cubicAdvance S p) q) r.1 r.2 ∧
        cubicAdvance (cubicAdvance (cubicAdvance S p) q) r = S
      · simp [hp.1,hp.2,hq.1,hq.2,hr.1,hr.2,cubicWalkWeight,mul_assoc]
      · simp [hr]
    · have hn (r : CubicStep ι σ) :
          ¬ ((CanHop S p.1 p.2 ∧ CanHop (cubicAdvance S p) q.1 q.2 ∧
            CanHop (cubicAdvance (cubicAdvance S p) q) r.1 r.2 ∧
            cubicAdvance (cubicAdvance (cubicAdvance S p) q) r = S) ∧
            cubicAdvance S p ∈ B ∧ cubicAdvance (cubicAdvance S p) q ∈ C) :=
        fun e => hq ⟨e.1.2.1,e.2.2⟩
      rw [ite_eq_right hq,mul_zero]
      exact (sum_eq_zero fun r _ => ite_eq_right (hn r)).symm
  · have hn (q r : CubicStep ι σ) :
        ¬ ((CanHop S p.1 p.2 ∧ CanHop (cubicAdvance S p) q.1 q.2 ∧
          CanHop (cubicAdvance (cubicAdvance S p) q) r.1 r.2 ∧
          cubicAdvance (cubicAdvance (cubicAdvance S p) q) r = S) ∧
          cubicAdvance S p ∈ B ∧ cubicAdvance (cubicAdvance S p) q ∈ C) :=
      fun e => hp ⟨e.1.1,e.2.1⟩
    rw [ite_eq_right hp]
    symm
    exact sum_eq_zero fun q _ => sum_eq_zero fun r _ => ite_eq_right (hn q r)

end Reindex

end HubbardMoments
