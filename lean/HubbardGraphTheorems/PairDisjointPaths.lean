-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardGraphTheorems.ExcessDoublon

@[expose] public section

namespace HubbardMoments

open Finset

section CAR

variable {O : Type*} [Fintype O] [DecidableEq O]

def ladder (ord : O ↪ ℕ) (createIt : Bool) (i : O) : Matrix (Finset O) (Finset O) ℂ :=
  if createIt then create ord i else annihilate ord i

theorem distinct_ladders_anticommute (ord : O ↪ ℕ) (p q : Bool) {i j : O} (h : i ≠ j) :
    ladder ord p i * ladder ord q j = -(ladder ord q j * ladder ord p i) := by
  have hsum : ladder ord p i * ladder ord q j + ladder ord q j * ladder ord p i = 0 := by
    cases p <;> cases q <;> simp only [ladder, Bool.false_eq_true, ite_false, ite_true]
    · exact annihilate_anticomm ord i j
    · simpa [h] using annihilate_create_anticomm ord i j
    · simpa [add_comm,h.symm] using annihilate_create_anticomm ord j i
    · exact create_anticomm ord i j
  calc
    _ = (ladder ord p i * ladder ord q j + ladder ord q j * ladder ord p i) -
          ladder ord q j * ladder ord p i := by abel
    _ = _ := by rw [hsum,zero_sub]

private theorem commute_of_two_swaps {A : Type*} [Ring A] {a b c : A}
    (hb : a*b = -(b*a)) (hc : a*c = -(c*a)) : a*(b*c) = (b*c)*a := by
  rw [← mul_assoc, hb, neg_mul, mul_assoc, hc, mul_neg, neg_neg, mul_assoc]

/-- The actual bilinears commute when all four cross-orbital equalities are excluded. -/
theorem disjoint_ladder_pairs_commute (ord : O ↪ ℕ)
    (p q r s : Bool) {i j k l : O}
    (hik : i ≠ k) (hil : i ≠ l) (hjk : j ≠ k) (hjl : j ≠ l) :
    (ladder ord p i * ladder ord q j) * (ladder ord r k * ladder ord s l) =
      (ladder ord r k * ladder ord s l) * (ladder ord p i * ladder ord q j) := by
  have hi := commute_of_two_swaps (distinct_ladders_anticommute ord p r hik)
    (distinct_ladders_anticommute ord p s hil)
  have hj := commute_of_two_swaps (distinct_ladders_anticommute ord q r hjk)
    (distinct_ladders_anticommute ord q s hjl)
  rw [mul_assoc, hj, ← mul_assoc, hi, mul_assoc]

end CAR

section Routes

variable {ι : Type*} [DecidableEq ι]

structure RaisingHop (ι : Type*) where
  src : ι
  dst : ι
  separate : src ≠ dst

namespace RaisingHop

def apart (e f : RaisingHop ι) : Prop :=
  e.src ≠ f.src ∧ e.src ≠ f.dst ∧ e.dst ≠ f.src ∧ e.dst ≠ f.dst

omit [DecidableEq ι] in
theorem apart_flip {e f : RaisingHop ι} (h : e.apart f) : f.apart e :=
  ⟨h.1.symm,h.2.2.1.symm,h.2.1.symm,h.2.2.2.symm⟩

def admissible (e : RaisingHop ι) (a : ι → ℕ) : Prop := a e.src = 1 ∧ a e.dst = 1

def step (e : RaisingHop ι) (a : ι → ℕ) : ι → ℕ :=
  Function.update (Function.update a e.src 0) e.dst 2

def probeSite (plus : Bool) (e : RaisingHop ι) : ι := if plus then e.src else e.dst

def canProbe (plus : Bool) (i : ι) (a : ι → ℕ) : Prop := a i = if plus then 0 else 2

def probe (plus : Bool) (i : ι) (a : ι → ℕ) : ι → ℕ :=
  Function.update a i (if plus then 2 else 0)

theorem admissible_after_step_iff {e f : RaisingHop ι} {a : ι → ℕ} (ha : ∀ i, a i = 1) :
    f.admissible (e.step a) ↔ e.apart f := by
  constructor
  · rintro ⟨hs,ht⟩
    refine ⟨?_,?_,?_,?_⟩
    · intro h; rw [← h] at hs; simp [step,e.separate] at hs
    · intro h; rw [← h] at ht; simp [step,e.separate] at ht
    · intro h; simp [step,← h] at hs
    · intro h; simp [step,← h] at ht
  · intro h
    exact ⟨by simp [step,h.1.symm,h.2.2.1.symm,ha],
           by simp [step,h.2.1.symm,h.2.2.2.symm,ha]⟩

theorem canProbe_after_step_iff {a : ι → ℕ} (ha : ∀ i, a i = 1)
    (plus : Bool) (i : ι) (e : RaisingHop ι) :
    canProbe plus i (e.step a) ↔ i = probeSite plus e := by
  by_cases hi : i = e.src
  · subst i; cases plus <;> simp [canProbe,step,probeSite,e.separate]
  by_cases hj : i = e.dst
  · subst i; cases plus <;> simp [canProbe,step,probeSite,hi]
  cases plus <;> simp [canProbe,step,probeSite,hi,hj,ha]

/-- Acting with the local probe on the first hop's selected endpoint cannot restore a single
at either endpoint. This proves disjointness on the `hop, probe, hop` side as well. -/
theorem admissible_after_probe_iff {a : ι → ℕ} (ha : ∀ i, a i = 1)
    (plus : Bool) (e f : RaisingHop ι) :
    f.admissible (probe plus (probeSite plus e) (e.step a)) ↔ e.apart f := by
  constructor
  · rintro ⟨hs,ht⟩
    refine ⟨?_,?_,?_,?_⟩
    · intro h; rw [← h] at hs; cases plus <;> simp [probe,probeSite,step,e.separate] at hs
    · intro h; rw [← h] at ht; cases plus <;> simp [probe,probeSite,step,e.separate] at ht
    · intro h; cases plus <;> simp [probe,probeSite,step,← h,e.separate.symm] at hs
    · intro h; cases plus <;> simp [probe,probeSite,step,← h,e.separate.symm] at ht
  · intro h
    constructor <;> cases plus <;>
      simp [probe,probeSite,step,h.1.symm,h.2.1.symm,h.2.2.1.symm,h.2.2.2.symm,ha]

theorem step_swap {e f : RaisingHop ι} (h : e.apart f) (a : ι → ℕ) :
    f.step (e.step a) = e.step (f.step a) := by
  funext i
  unfold step
  simp only [Function.update_apply]
  by_cases h₁ : i = e.src <;> by_cases h₂ : i = e.dst <;>
    by_cases h₃ : i = f.src <;> by_cases h₄ : i = f.dst <;>
    simp_all [apart]

theorem step_probe_swap {f : RaisingHop ι} {i : ι} (hs : i ≠ f.src) (hd : i ≠ f.dst)
    (plus : Bool) (a : ι → ℕ) :
    f.step (probe plus i a) = probe plus i (f.step a) := by
  funext j
  simp only [step,probe,Function.update_apply]
  by_cases h₁ : j = i <;> by_cases h₂ : j = f.src <;> by_cases h₃ : j = f.dst <;> simp_all

omit [DecidableEq ι] in
theorem distinct_probe_sites {e f : RaisingHop ι} (h : e.apart f) (plus : Bool) :
    probeSite plus e ≠ probeSite plus f := by
  cases plus
  · exact h.2.2.2
  · exact h.1

theorem canProbe_after_two_iff {a : ι → ℕ} (ha : ∀ i, a i = 1)
    {e f : RaisingHop ι} (h : e.apart f) (plus : Bool) (i : ι) :
    canProbe plus i (f.step (e.step a)) ↔ i = probeSite plus e ∨ i = probeSite plus f := by
  by_cases hs : i = f.src
  · subst i
    cases plus <;> simp [canProbe,step,probeSite,f.separate,h.2.2.1.symm]
  by_cases hd : i = f.dst
  · subst i
    cases plus <;> simp [canProbe,step,probeSite,f.separate.symm,h.2.1.symm]
  have eq : f.step (e.step a) i = e.step a i := by simp [step,hs,hd]
  change (f.step (e.step a) i = _) ↔ _
  rw [eq]
  change canProbe plus i (e.step a) ↔ _
  rw [canProbe_after_step_iff ha]
  cases plus <;> simp [probeSite,hs,hd]

abbrev Ordered (ι : Type*) (plus : Bool) (i : ι) :=
  {p : RaisingHop ι × RaisingHop ι // p.1.apart p.2 ∧
    (i = probeSite plus p.1 ∨ i = probeSite plus p.2)}

abbrev Distinguished (ι : Type*) (plus : Bool) (i : ι) :=
  {p : RaisingHop ι × RaisingHop ι // p.1.apart p.2 ∧ i = probeSite plus p.1}

/-- Two chronological orders for each disjoint pair of hops with one distinguished
by the probe. `true` means that the distinguished hop came first. -/
noncomputable def orderEquiv (plus : Bool) (i : ι) :
    Ordered ι plus i ≃ Distinguished ι plus i × Bool := by
  classical
  exact {
    toFun := fun p => if h : i = probeSite plus p.1.1 then (⟨p.1,p.2.1,h⟩,true)
      else (⟨p.1.swap,apart_flip p.2.1,p.2.2.resolve_left h⟩,false)
    invFun := fun p => if p.2 then ⟨p.1.1,p.1.2.1,Or.inl p.1.2.2⟩
      else ⟨p.1.1.swap,apart_flip p.1.2.1,Or.inr p.1.2.2⟩
    left_inv := by
      intro p
      dsimp
      split <;> simp
    right_inv := by
      rintro ⟨p,b⟩
      cases b
      · have h : i ≠ probeSite plus p.1.2 :=
          fun e => distinct_probe_sites p.2.1 plus (p.2.2.symm.trans e)
        simp [h]
      · simp [p.2.2]
  }

/-- Weighted path count for weights read from the distinguished order. The physical
weight agrees in the two orders by the disjoint bilinear commutation lemma. -/
theorem order_sum_eq_twice (plus : Bool) (i : ι) [Fintype (Ordered ι plus i)]
    [Fintype (Distinguished ι plus i)] (w : Distinguished ι plus i → ℂ) :
    (∑ p : Ordered ι plus i, w ((orderEquiv plus i p).1)) =
      2 * ∑ p : Distinguished ι plus i, w p := by
  classical
  rw [Equiv.sum_comp (orderEquiv plus i) (fun p => w p.1),Fintype.sum_prod_type]
  simp [Finset.mul_sum,two_mul]

section PhysicalWeights

variable [Fintype ι]

abbrev FockMat (ι : Type*) := Matrix (FockState ι Bool) (FockState ι Bool) ℂ

def hopMonomial (ord : ι × Bool ↪ ℕ) (spin : RaisingHop ι → Bool)
    (e : RaisingHop ι) : FockMat ι :=
  ladder ord true (e.dst,spin e) * ladder ord false (e.src,spin e)

def probeMonomial (ord : ι × Bool ↪ ℕ) (plus : Bool) (i : ι) : FockMat ι :=
  ladder ord plus (i,plus) * ladder ord plus (i,!plus)

theorem probeMonomial_plus_eq (ord : ι × Bool ↪ ℕ) (i : ι) :
    probeMonomial ord true i = localPairPlus ord i := rfl

open scoped Matrix in
theorem probeMonomial_minus_eq (ord : ι × Bool ↪ ℕ) (i : ι) :
    probeMonomial ord false i = (localPairPlus ord i)ᴴ := by
  have hc (s : Bool) : (create ord (i,s))ᴴ = annihilate ord (i,s) := by
    rw [← annihilate_conjTranspose,Matrix.conjTranspose_conjTranspose]
  rw [localPairPlus,Matrix.conjTranspose_mul,hc,hc]
  rfl

theorem apart_hopMonomial_commutes (ord : ι × Bool ↪ ℕ) (spin : RaisingHop ι → Bool)
    {e f : RaisingHop ι} (h : e.apart f) :
    hopMonomial ord spin e * hopMonomial ord spin f =
      hopMonomial ord spin f * hopMonomial ord spin e := by
  unfold hopMonomial
  exact disjoint_ladder_pairs_commute ord true false true false
    (fun x => h.2.2.2 (congrArg Prod.fst x)) (fun x => h.2.2.1 (congrArg Prod.fst x))
    (fun x => h.2.1 (congrArg Prod.fst x)) (fun x => h.1 (congrArg Prod.fst x))

theorem outside_probeMonomial_commutes (ord : ι × Bool ↪ ℕ) (spin : RaisingHop ι → Bool)
    (plus : Bool) {i : ι} {f : RaisingHop ι} (hd : i ≠ f.dst) (hs : i ≠ f.src) :
    probeMonomial ord plus i * hopMonomial ord spin f =
      hopMonomial ord spin f * probeMonomial ord plus i := by
  unfold probeMonomial hopMonomial
  exact disjoint_ladder_pairs_commute ord plus plus true false
    (fun x => hd (congrArg Prod.fst x)) (fun x => hs (congrArg Prod.fst x))
    (fun x => hd (congrArg Prod.fst x)) (fun x => hs (congrArg Prod.fst x))

private theorem probe_spectator_swap (ord : ι × Bool ↪ ℕ) (spin : RaisingHop ι → Bool)
    (plus : Bool) {i : ι} {e f : RaisingHop ι} (h : e.apart f) (hi : i = probeSite plus e) :
    probeMonomial ord plus i * (hopMonomial ord spin f * hopMonomial ord spin e) =
      hopMonomial ord spin f * (probeMonomial ord plus i * hopMonomial ord spin e) := by
  have hd : i ≠ f.dst := by rw [hi]; cases plus; exact h.2.2.2; exact h.2.1
  have hs : i ≠ f.src := by rw [hi]; cases plus; exact h.2.2.1; exact h.1
  rw [← mul_assoc, outside_probeMonomial_commutes ord spin plus hd hs, mul_assoc]

/-- Actual signed, weighted Fock monomials on the reindexed paths.
This is the path-sum layer, not the matrix-projection-to-path expansion. -/
theorem physical_order_sum (ord : ι × Bool ↪ ℕ) (spin : RaisingHop ι → Bool)
    (hopping : RaisingHop ι → ℂ) (plus : Bool) (i : ι)
    [Fintype (Ordered ι plus i)] [Fintype (Distinguished ι plus i)] :
    (∑ p : Ordered ι plus i, (hopping p.val.1 * hopping p.val.2) •
      (probeMonomial ord plus i * (hopMonomial ord spin p.val.2 * hopMonomial ord spin p.val.1))) =
    (2 : ℕ) • ∑ p : Distinguished ι plus i, (hopping p.val.1 * hopping p.val.2) •
      (hopMonomial ord spin p.val.2 * (probeMonomial ord plus i * hopMonomial ord spin p.val.1)) := by
  classical
  let w : Distinguished ι plus i → FockMat ι := fun p =>
    (hopping p.val.1 * hopping p.val.2) •
      (hopMonomial ord spin p.val.2 * (probeMonomial ord plus i * hopMonomial ord spin p.val.1))
  change _ = (2 : ℕ) • ∑ p, w p
  calc
    _ = ∑ p : Ordered ι plus i, w ((orderEquiv plus i p).1) := by
      apply sum_congr rfl
      intro p _
      by_cases hi : i = probeSite plus p.val.1
      · simp only [orderEquiv,Equiv.coe_fn_mk,hi,reduceDIte,w]
        rw [probe_spectator_swap ord spin plus p.2.1
          (i := probeSite plus p.val.1) rfl]
      · have hj := p.2.2.resolve_left hi
        simp only [orderEquiv,Equiv.coe_fn_mk,hi,reduceDIte,w,Prod.swap]
        rw [← apart_hopMonomial_commutes ord spin p.2.1,
          probe_spectator_swap ord spin plus (apart_flip p.2.1) hj,
          mul_comm (hopping p.val.1)]
    _ = _ := by
      rw [Equiv.sum_comp (orderEquiv plus i) (fun p => w p.1),Fintype.sum_prod_type]
      simp [Finset.mul_sum]

end PhysicalWeights

end RaisingHop
end Routes

end HubbardMoments
