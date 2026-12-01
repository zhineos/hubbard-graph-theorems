-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardGraphTheorems.Triangles

/-!
# Reindexing cubic Hubbard traces by admissible orbital steps

The block traces here are the actual Fock operator's traces. `walkClosed`
retains the specified intermediate sectors and closes in the original
Fock state, not just in its site occupations.
-/

@[expose] public section

namespace HubbardMoments

open Finset

section Paths

variable {ι σ : Type*} [Fintype ι] [DecidableEq ι] [Fintype σ] [DecidableEq σ]

noncomputable abbrev actualHop (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ) :=
  hubbardHoppingWeighted (fun i j => -h i j) ord

def hopEnd (S : FockState ι σ) (p : ι × ι) (s : σ) : FockState ι σ :=
  insert (p.2,s) (S.erase (p.1,s))

omit [Fintype ι] [Fintype σ] in
theorem hopEnd_eq (S : FockState ι σ) (p : ι × ι) (s : σ) :
    hopEnd S p s = insert (p.2,s) (S.erase (p.1,s)) := rfl

/-- Sum over admissible outgoing steps; the target must belong to `B`. -/
noncomputable def hopFold (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (B : Finset (FockState ι σ)) (S : FockState ι σ) (f : FockState ι σ → ℂ) : ℂ :=
  ∑ p ∈ arcs (⊤ : SimpleGraph ι), ∑ s,
    if (p.1,s) ∈ S ∧ (p.2,s) ∉ S.erase (p.1,s) ∧ hopEnd S p s ∈ B then
      h p.2 p.1 * hopSign ord S (p.1,s) (p.2,s) * f (hopEnd S p s) else 0

/-- Substitution of a single hopping matrix column by physical orbital hops. -/
theorem sum_hopFold (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (B : Finset (FockState ι σ)) (S : FockState ι σ) (f : FockState ι σ → ℂ) :
    (∑ T ∈ B, actualHop h ord T S * f T) = hopFold h ord B S f := by
  classical
  unfold hopFold
  simp only [actualHop, hubbardHoppingWeighted_apply, neg_neg, sum_mul]
  rw [sum_comm]
  refine sum_congr rfl fun p _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun s _ => ?_
  by_cases hp : (p.1,s) ∈ S ∧ (p.2,s) ∉ S.erase (p.1,s)
  · obtain ⟨hi,hj⟩ := hp
    simp only [hi, hj, not_false_eq_true, true_and, ← hopEnd_eq]
    by_cases hb : hopEnd S p s ∈ B
    · rw [ite_eq_left hb, sum_eq_single_of_mem (hopEnd S p s) hb]
      · simp [hopSign]
      · intro T _ hne
        simp [hne]
    · rw [ite_eq_right hb]
      refine sum_eq_zero fun T hT => ?_
      have hne : T ≠ hopEnd S p s := fun e => hb (e ▸ hT)
      simp [hne]
  · have hn (P : Prop) : ¬ ((p.1,s) ∈ S ∧ (p.2,s) ∉ S.erase (p.1,s) ∧ P) :=
      fun e => hp ⟨e.1, e.2.1⟩
    simp only [hn, ite_false, mul_zero, zero_mul, sum_const_zero]

/-- Three steps whose intermediate and closing states have the specified
sector membership. -/
noncomputable def walkClosed (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (B C D : Finset (FockState ι σ)) : ℂ :=
  ∑ S ∈ B, hopFold h ord C S fun T =>
    hopFold h ord D T fun R => hopFold h ord {S} R fun _ => 1

theorem walkClosed_eq_blocks (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (B C D : Finset (FockState ι σ)) :
    walkClosed h ord B C D =
      ∑ S ∈ B, ∑ T ∈ C, ∑ R ∈ D,
        actualHop h ord T S * (actualHop h ord R T * actualHop h ord S R) := by
  unfold walkClosed
  simp only [← sum_hopFold, sum_singleton, mul_one, mul_sum]

/-- The unnormalized projected third trace as three admissible projected hops. -/
theorem projected_cubic_walks (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (B : Finset (FockState ι σ)) :
    (∑ S ∈ B, ∑ T ∈ B, ∑ R ∈ B,
        actualHop h ord S T * actualHop h ord T R * actualHop h ord R S) =
      walkClosed h ord B B B := by
  rw [walkClosed_eq_blocks]
  refine sum_congr rfl fun S _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun T _ => sum_congr rfl fun R _ => ?_
  ring

/-- The Schrieffer–Wolff cross term is the admissible three-step trace
with its second intermediate state in `Q` (typically the one-doublon sector). -/
theorem virtual_cross_walks (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)
    (hh : h.IsHermitian) (B Q : Finset (FockState ι σ)) :
    (∑ S ∈ B, ∑ T ∈ B, actualHop h ord S T * virtualOp Q (actualHop h ord) T S) =
      walkClosed h ord B B Q := by
  have herm : (actualHop h ord).IsHermitian := by
    apply hubbardHoppingWeighted_isHermitian
    intro i j
    simp only [star_neg, hh.apply]
  rw [walkClosed_eq_blocks, sum_comm]
  refine sum_congr rfl fun S _ => sum_congr rfl fun T _ => ?_
  simp only [virtualOp, mul_sum, herm.apply]
  refine sum_congr rfl fun R _ => ?_
  ring

end Paths

section Support

variable {ι σ : Type*} [DecidableEq ι] [DecidableEq σ]

/-- A genuine orbital hop on the complete site graph. The target can have
another spin, but it must be empty for this spin. -/
def CanHop (S : FockState ι σ) (p : ι × ι) (s : σ) : Prop :=
  p.1 ≠ p.2 ∧ (p.1,s) ∈ S ∧ (p.2,s) ∉ S.erase (p.1,s)

theorem CanHop.orbital_balance {S : FockState ι σ} {p : ι × ι} {s : σ}
    (h : CanHop S p s) (o : ι × σ) :
    (if o ∈ hopEnd S p s then 1 else 0) + (if (p.1,s) = o then 1 else 0) =
      (if o ∈ S then 1 else 0) + (if (p.2,s) = o then 1 else 0) := by
  have hp : (p.1,s) ≠ (p.2,s) := fun e => h.1 (congrArg Prod.fst e)
  have he : (p.2,s) ∉ S :=
    fun hs => h.2.2 (mem_erase.2 ⟨hp.symm,hs⟩)
  by_cases hx : (p.1,s) = o
  · subst o; simp [hopEnd, hp, hp.symm, h.2.1]
  by_cases hy : (p.2,s) = o
  · subst o; simp [hopEnd, hp, he]
  simp [hopEnd, hx, hy, Ne.symm hx, Ne.symm hy]

theorem CanHop.site_balance {S : FockState ι σ} {p : ι × ι} {s : σ}
    (h : CanHop S p s) (v : ι) :
    siteOcc (hopEnd S p s) v + (if p.1 = v then 1 else 0) =
      siteOcc S v + (if p.2 = v then 1 else 0) := by
  have h₁ := h.2.1
  have h₂ := h.2.2
  simp only [hopEnd, siteOcc, card_filter]
  rw [sum_insert h₂, ← sum_erase_add S _ h₁]
  ring

theorem CanHop.projected_initial {S : FockState ι σ} {p : ι × ι} {s : σ}
    (h : CanHop S p s) (ha : ∀ v, siteOcc S v ≤ 1)
    (hb : ∀ v, siteOcc (hopEnd S p s) v ≤ 1) :
    siteOcc S p.1 = 1 ∧ siteOcc S p.2 = 0 := by
  have h₁ := h.site_balance p.1
  have h₂ := h.site_balance p.2
  have ha₁ := ha p.1
  have hb₂ := hb p.2
  have hne := h.1
  have hne' := hne.symm
  simp [hne,hne'] at h₁ h₂
  omega

/-- Lift closed site triangles to the full spin orbitals. The closed sequence
uses the *same* spin on all three steps, even through a virtual doublon. -/
theorem closed_steps_orbital_triangle {S : FockState ι σ} {p q r : ι × ι} {a b c : σ}
    (hp : CanHop S p a) (hq : CanHop (hopEnd S p a) q b)
    (hr : CanHop (hopEnd (hopEnd S p a) q b) r c)
    (hc : hopEnd (hopEnd (hopEnd S p a) q b) r c = S) :
    a = b ∧ a = c ∧
      ((q.1 = p.2 ∧ r.1 = q.2 ∧ r.2 = p.1) ∨
        (r.1 = p.2 ∧ q.1 = r.2 ∧ q.2 = p.1)) := by
  have neq {x y : ι} {s : σ} (h : x ≠ y) : (x,s) ≠ (y,s) :=
    fun e => h (congrArg Prod.fst e)
  have key := three_balanced_edges
    (neq (s := a) hp.1) (neq (s := b) hq.1) (neq (s := c) hr.1) (fun o => by
    have h₁ := hp.orbital_balance o
    have h₂ := hq.orbital_balance o
    have h₃ := hr.orbital_balance o
    rw [hc] at h₃
    omega)
  rcases key with ⟨e₁,e₂,e₃⟩ | ⟨e₁,e₂,e₃⟩
  · exact ⟨(congrArg Prod.snd e₁).symm, (congrArg Prod.snd e₃).symm,
      Or.inl ⟨congrArg Prod.fst e₁,congrArg Prod.fst e₂,congrArg Prod.fst e₃⟩⟩
  · exact ⟨(congrArg Prod.snd e₃).symm, (congrArg Prod.snd e₁).symm,
      Or.inr ⟨congrArg Prod.fst e₁,congrArg Prod.fst e₂,congrArg Prod.fst e₃⟩⟩

/-- Forward local classification of a projected diagonal term. In the
second temporal order the initial third site contains another particle
of the same spin. In the first, it is empty. -/
theorem closed_projected_patterns {S : FockState ι σ} {p q r : ι × ι} {a b c : σ}
    (hp : CanHop S p a) (hq : CanHop (hopEnd S p a) q b)
    (hr : CanHop (hopEnd (hopEnd S p a) q b) r c)
    (hc : hopEnd (hopEnd (hopEnd S p a) q b) r c = S)
    (hS : ∀ v, siteOcc S v ≤ 1)
    (hT : ∀ v, siteOcc (hopEnd S p a) v ≤ 1)
    (hR : ∀ v, siteOcc (hopEnd (hopEnd S p a) q b) v ≤ 1) :
    a=b ∧ a=c ∧ siteOcc S p.1 = 1 ∧ siteOcc S p.2 = 0 ∧
      ((q.1=p.2 ∧ r.1=q.2 ∧ r.2=p.1 ∧ siteOcc S q.2=0) ∨
        (r.1=p.2 ∧ q.1=r.2 ∧ q.2=p.1 ∧ (q.1,a) ∈ S)) := by
  obtain ⟨ha,hb,hcycle⟩ := closed_steps_orbital_triangle hp hq hr hc
  obtain ⟨hu,hv⟩ := hp.projected_initial hS hT
  refine ⟨ha,hb,hu,hv,?_⟩
  rcases hcycle with ⟨e₁,e₂,e₃⟩ | ⟨e₁,e₂,e₃⟩
  · have nq₂ : q.2 ≠ p.1 := fun e => hr.1 (e₂.trans (e.trans e₃.symm))
    have nq₃ : q.2 ≠ p.2 := fun e => hq.1 (e₁.trans e.symm)
    have hy := hp.site_balance q.2
    have h0 := (hq.projected_initial hT hR).2
    rw [h0] at hy
    simp [nq₂.symm,nq₃.symm] at hy
    exact Or.inl ⟨e₁,e₂,e₃,hy.symm⟩
  · have hd : q.1 ≠ p.2 := fun e => hr.1 (e₁.trans (e.symm.trans e₂))
    have hm := hq.2.1
    rw [← ha, hopEnd_eq, mem_insert] at hm
    exact Or.inr ⟨e₁,e₂,e₃,mem_of_mem_erase
      (hm.resolve_left fun e => hd (congrArg Prod.fst e))⟩

/-- Forward local classification of a virtual diagonal term. The orbital
at the virtual site of the moving spin is empty in the initial state,
while the site itself is singly occupied. -/
theorem closed_virtual_patterns {S : FockState ι σ} {p q r : ι × ι} {a b c : σ}
    (hp : CanHop S p a) (hq : CanHop (hopEnd S p a) q b)
    (hr : CanHop (hopEnd (hopEnd S p a) q b) r c)
    (hc : hopEnd (hopEnd (hopEnd S p a) q b) r c = S)
    (hS : ∀ v, siteOcc S v ≤ 1)
    (hT : ∀ v, siteOcc (hopEnd S p a) v ≤ 1)
    (hR : ∃ v, 2 ≤ siteOcc (hopEnd (hopEnd S p a) q b) v) :
    a=b ∧ a=c ∧ q.1=p.2 ∧ r.1=q.2 ∧ r.2=p.1 ∧
      siteOcc S p.1=1 ∧ siteOcc S p.2=0 ∧
      siteOcc S q.2=1 ∧ (q.2,a) ∉ S := by
  obtain ⟨ha,hb,hh⟩ := closed_steps_orbital_triangle hp hq hr hc
  obtain ⟨hx,hy⟩ := hp.projected_initial hS hT
  obtain ⟨w,hw⟩ := hR
  have hqw : q.2 = w := by
    by_contra hn
    have hq' := hq.site_balance w
    have h₁ := hT w
    simp only [hn, ↓reduceIte, add_zero] at hq'
    omega
  subst w
  have hrw : r.1 = q.2 := by
    by_contra hn
    have hr' := hr.site_balance q.2
    rw [hc] at hr'
    have h₁ := hS q.2
    simp only [hn, ↓reduceIte, add_zero] at hr'
    omega
  rcases hh with ⟨e₁,e₂,e₃⟩ | ⟨e₁,_,e₃⟩
  · have nw₁ : q.2 ≠ p.1 := fun e => hr.1 (e₂.trans (e.trans e₃.symm))
    have nw₂ : q.2 ≠ p.2 := fun e => hq.1 (e₁.trans e.symm)
    have hs := hp.site_balance q.2
    have ht := hq.site_balance q.2
    have hn := hq.1
    have hm := hT q.2
    simp [nw₁.symm,nw₂.symm] at hs
    simp [hn] at ht
    refine ⟨ha,hb,e₁,e₂,e₃,hx,hy,by omega,?_⟩
    intro hmem
    have hh := hq.2.2
    rw [← ha] at hh
    apply hh
    apply mem_erase.2
    refine ⟨fun e => hn (congrArg Prod.fst e).symm,?_⟩
    rw [hopEnd_eq]
    exact mem_insert_of_mem (mem_erase.2 ⟨fun e => nw₁ (congrArg Prod.fst e),hmem⟩)
  · exact (hp.1 ((e₃.symm.trans hrw.symm).trans e₁)).elim

end Support

end HubbardMoments
