-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardGraphTheorems.PairDisjointPaths
public import HubbardGraphTheorems.TriangleTrace

@[expose] public section

namespace HubbardMoments

open Finset

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

omit [Fintype ι] in
theorem siteOcc_eq_bool_indicators (S : FockState ι Bool) (i : ι) :
    siteOcc S i = (if (i,false) ∈ S then 1 else 0) + (if (i,true) ∈ S then 1 else 0) := by
  have he : S.filter (fun o => o.1 = i) =
      ({(i,false),(i,true)} : Finset (ι × Bool)).filter (· ∈ S) := by
    ext ⟨j,s⟩
    cases s <;> simp [and_comm]
  rw [siteOcc,he,card_filter,sum_insert (by simp),sum_singleton]

theorem mem_doublyOccupied_iff_two (S : FockState ι Bool) (i : ι) :
    i ∈ doublyOccupied S ↔ siteOcc S i = 2 := by
  rw [siteOcc_eq_bool_indicators]
  by_cases h : (i,false) ∈ S <;> by_cases k : (i,true) ∈ S <;> simp [doublyOccupied,h,k]

omit [Fintype ι] in
theorem siteOcc_le_two (S : FockState ι Bool) (i : ι) : siteOcc S i ≤ 2 := by
  rw [siteOcc_eq_bool_indicators]
  split_ifs <;> omega

/-- The exact occupation criterion for a nonzero ordinary hop to raise doublon number. -/
theorem CanHop.doublon_raise_iff {S : FockState ι Bool} {p : ι × ι} {s : Bool}
    (h : CanHop S p s) :
    doublonCount (hopEnd S p s) = doublonCount S + 1 ↔
      siteOcc S p.1 = 1 ∧ siteOcc S p.2 = 1 := by
  classical
  let Q := hopEnd S p s
  let others := (univ.erase p.1).erase p.2
  let d (R : FockState ι Bool) (i : ι) : ℕ := if siteOcc R i = 2 then 1 else 0
  have qsrc : siteOcc Q p.1 + 1 = siteOcc S p.1 := by
    simpa [Q,h.1.symm] using h.site_balance p.1
  have qdst : siteOcc Q p.2 = siteOcc S p.2 + 1 := by
    simpa [Q,h.1] using h.site_balance p.2
  have hout (i : ι) (hi : i ∈ others) : d Q i = d S i := by
    have hm := mem_erase.mp hi
    have hi₁ := (mem_erase.mp hm.2).1.symm
    have hi₂ := hm.1.symm
    have ho : siteOcc Q i = siteOcc S i := by
      simpa [Q,hi₁,hi₂] using h.site_balance i
    simp [d,ho]
  have hsplit (R : FockState ι Bool) :
      doublonCount R = (∑ i ∈ others, d R i) + d R p.2 + d R p.1 := by
    have he : doublyOccupied R = univ.filter (fun i => siteOcc R i = 2) := by
      ext i
      simp [mem_doublyOccupied_iff_two]
    change (doublyOccupied R).card = _
    rw [he,card_filter]
    change (∑ i, d R i) = _
    dsimp only [others]
    rw [sum_erase_add _ _ (mem_erase.mpr ⟨h.1.symm,mem_univ _⟩),sum_erase_add _ _ (mem_univ _)]
  have hq := hsplit Q
  have hs := hsplit S
  have hoff : ∑ i ∈ others, d Q i = ∑ i ∈ others, d S i := sum_congr rfl hout
  have hb₁ := siteOcc_le_two S p.1
  have hb₂ := siteOcc_le_two Q p.2
  have ha : d Q p.1 = 0 := by unfold d; split_ifs <;> omega
  have hb : d S p.2 = 0 := by unfold d; split_ifs <;> omega
  rw [hoff,ha] at hq
  rw [hb] at hs
  change doublonCount Q = doublonCount S + 1 ↔ _
  rw [hq,hs]
  simp only [d,add_zero]
  split_ifs <;> omega

open Classical in
/-- A single ordinary raising hop, expanded as signed orbital steps between
actual atomic doublon blocks. No projection/route agreement is assumed. -/
theorem raising_hop_block_column (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ)
    (S : FockState ι Bool) (g : FockState ι Bool → ℂ) :
    (∑ T ∈ univ.filter (fun T => doublonCount T = doublonCount S + 1),
       actualHop h ord T S * g T) =
    ∑ p ∈ arcs (⊤ : SimpleGraph ι), ∑ σ : Bool,
      if CanHop S p σ ∧ siteOcc S p.1 = 1 ∧ siteOcc S p.2 = 1 then
        h p.2 p.1 * hopSign ord S (p.1,σ) (p.2,σ) * g (hopEnd S p σ) else 0 := by
  classical
  rw [sum_hopFold]
  unfold hopFold
  refine sum_congr rfl fun p hp => sum_congr rfl fun σ _ => ?_
  have hsep : p.1 ≠ p.2 := by simpa [arcs] using hp
  by_cases hcan : CanHop S p σ
  · simp [hcan,hcan.2.1,hcan.2.2,hcan.doublon_raise_iff]
  · have hno : ¬ ((p.1,σ) ∈ S ∧ (p.2,σ) ∉ S.erase (p.1,σ)) :=
      fun hn => hcan ⟨hsep,hn⟩
    have hno' : ¬ ((p.1,σ) ∈ S ∧ (p.2,σ) ∉ S.erase (p.1,σ) ∧
        hopEnd S p σ ∈ univ.filter (fun T => doublonCount T = doublonCount S + 1)) :=
      fun e => hno ⟨e.1,e.2.1⟩
    rw [ite_eq_right hno', ite_eq_right (fun e => hcan e.1)]

namespace RaisingHop

variable (e : RaisingHop ι)

/-- Real occupation change for a signed hop that raises doublon number. -/
theorem occupation_after_raising {S : FockState ι Bool} {s : Bool}
    (h : CanHop S (e.src,e.dst) s)
    (hr : doublonCount (hopEnd S (e.src,e.dst) s) = doublonCount S + 1) :
    siteOcc (hopEnd S (e.src,e.dst) s) = e.step (siteOcc S) := by
  have ⟨hs,hd⟩ := h.doublon_raise_iff.mp hr
  funext i
  have he := h.site_balance i
  by_cases hi : i = e.src
  · subst i
    simp [e.separate.symm,hs] at he
    simpa [step,e.separate] using he
  by_cases hj : i = e.dst
  · subst i
    simp [e.separate,hd] at he
    simpa [step] using he
  simp [step,hi,hj]
  simpa [Ne.symm hi,Ne.symm hj] using he

omit [Fintype ι] in
private theorem siteOcc_after_insert_other (S : FockState ι Bool)
    {i j : ι} (hne : j ≠ i) (s : Bool) :
    siteOcc (insert (i,s) S) j = siteOcc S j := by
  simp [siteOcc_eq_bool_indicators,hne]

omit [Fintype ι] in
private theorem siteOcc_after_erase_other (S : FockState ι Bool)
    {i j : ι} (hne : j ≠ i) (s : Bool) :
    siteOcc (S.erase (i,s)) j = siteOcc S j := by
  simp [siteOcc_eq_bool_indicators,hne]

/-- The actual onsite pair entry enforces the occupation-model probe gate and update. -/
theorem probeMonomial_occupation {ord : ι × Bool ↪ ℕ} {plus : Bool} {i : ι}
    {R Q : FockState ι Bool} (h : probeMonomial ord plus i Q R ≠ 0) :
    canProbe plus i (siteOcc R) ∧ siteOcc Q = probe plus i (siteOcc R) := by
  cases plus
  · rw [probeMonomial_minus_eq] at h
    obtain ⟨hu,hd,rfl⟩ := localPairMinus_available_iff.mp h
    refine ⟨by simp [canProbe,siteOcc_eq_bool_indicators,hu,hd],?_⟩
    funext j
    by_cases hj : j = i
    · subst j
      simp [probe,siteOcc_eq_bool_indicators]
    · simp [probe,hj,siteOcc_after_erase_other _ hj]
  · rw [probeMonomial_plus_eq] at h
    obtain ⟨hu,hd,rfl⟩ := localPairPlus_support h
    refine ⟨by simp [canProbe,siteOcc_eq_bool_indicators,hu,hd],?_⟩
    funext j
    by_cases hj : j = i
    · subst j
      simp [probe,siteOcc_eq_bool_indicators]
    · simp [probe,hj,siteOcc_after_insert_other _ hj]

/-- A physical projected two-hop path followed by an onsite probe belongs to
the ordered path set. Pauli conditions come from the actual signed entries. -/
theorem physical_ordered_support {S Q : FockState ι Bool} (hS : ∀ i, siteOcc S i = 1)
    {e f : RaisingHop ι} {s t plus : Bool} {i : ι} {ord : ι × Bool ↪ ℕ}
    (he : CanHop S (e.src,e.dst) s)
    (hr : doublonCount (hopEnd S (e.src,e.dst) s) = doublonCount S + 1)
    (hf : CanHop (hopEnd S (e.src,e.dst) s) (f.src,f.dst) t)
    (hr' : doublonCount (hopEnd (hopEnd S (e.src,e.dst) s) (f.src,f.dst) t) =
      doublonCount (hopEnd S (e.src,e.dst) s) + 1)
    (hb : probeMonomial ord plus i Q (hopEnd (hopEnd S (e.src,e.dst) s) (f.src,f.dst) t) ≠ 0) :
    e.apart f ∧ (i = probeSite plus e ∨ i = probeSite plus f) := by
  have ho := e.occupation_after_raising he hr
  have hf' : f.admissible (e.step (siteOcc S)) := by
    rw [← ho]
    exact hf.doublon_raise_iff.mp hr'
  have hh : e.apart f := (admissible_after_step_iff hS).mp hf'
  have hout := f.occupation_after_raising hf hr'
  have hgate := (probeMonomial_occupation hb).1
  rw [hout,ho] at hgate
  exact ⟨hh,(canProbe_after_two_iff hS hh plus i).mp hgate⟩

/-- The physical `hop, probe, hop` route belongs to the distinguished path set. -/
theorem physical_distinguished_support {S Q : FockState ι Bool} (hS : ∀ i, siteOcc S i = 1)
    {e f : RaisingHop ι} {s t plus : Bool} {i : ι} {ord : ι × Bool ↪ ℕ}
    (he : CanHop S (e.src,e.dst) s)
    (hr : doublonCount (hopEnd S (e.src,e.dst) s) = doublonCount S + 1)
    (hb : probeMonomial ord plus i Q (hopEnd S (e.src,e.dst) s) ≠ 0)
    (hf : CanHop Q (f.src,f.dst) t)
    (hr' : doublonCount (hopEnd Q (f.src,f.dst) t) = doublonCount Q + 1) :
    e.apart f ∧ i = probeSite plus e := by
  have ho := e.occupation_after_raising he hr
  obtain ⟨hb',hq⟩ := probeMonomial_occupation hb
  rw [ho] at hb' hq
  have hi := (canProbe_after_step_iff hS plus i e).mp hb'
  have hf' : f.admissible (siteOcc Q) := hf.doublon_raise_iff.mp hr'
  rw [hq,hi] at hf'
  exact ⟨(admissible_after_probe_iff hS plus e f).mp hf',hi⟩

end RaisingHop

section MatrixProducts

/-- The embedded projector onto a finite set of actual Fock basis states. -/
noncomputable def fockBasisProjector (A : Finset (FockState ι Bool)) : RaisingHop.FockMat ι :=
  Matrix.diagonal fun S => if S ∈ A then 1 else 0

theorem mul_fockBasisProjector_mul_apply (A : Finset (FockState ι Bool))
    (M N : RaisingHop.FockMat ι) (R S : FockState ι Bool) :
    (M * fockBasisProjector A * N) R S = ∑ Q ∈ A, M R Q * N Q S := by
  classical
  rw [Matrix.mul_apply]
  simp only [fockBasisProjector,Matrix.mul_diagonal,mul_ite,ite_mul,mul_one,mul_zero,zero_mul]
  rw [← sum_filter]
  exact sum_congr (by ext Q; simp) (fun _ _ => rfl)

/-- The two source hops in the actual projected `hop, hop, probe` product. -/
theorem projected_probe_after_two_hops
    (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ) (plus : Bool) (i : ι)
    (A B : Finset (FockState ι Bool)) (R S : FockState ι Bool) :
    (RaisingHop.probeMonomial ord plus i * fockBasisProjector B * actualHop h ord *
       fockBasisProjector A * actualHop h ord) R S =
      hopFold h ord A S (fun Q =>
        hopFold h ord B Q (fun Z => RaisingHop.probeMonomial ord plus i R Z)) := by
  rw [mul_fockBasisProjector_mul_apply]
  simp only [mul_fockBasisProjector_mul_apply, ← sum_hopFold]
  refine sum_congr rfl fun Q _ => ?_
  rw [Finset.sum_mul,Finset.mul_sum]
  exact sum_congr rfl (fun Z _ => by ring)

/-- The actual mixed projected `hop, probe, hop` product. The final hop is
also a signed fold, with its endpoint fixed to the output row. -/
theorem projected_probe_between_hops
    (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ) (plus : Bool) (i : ι)
    (A C : Finset (FockState ι Bool)) (R S : FockState ι Bool) :
    (actualHop h ord * fockBasisProjector C * RaisingHop.probeMonomial ord plus i *
       fockBasisProjector A * actualHop h ord) R S =
      hopFold h ord A S (fun Q => ∑ Z ∈ C, RaisingHop.probeMonomial ord plus i Z Q *
        hopFold h ord {R} Z (fun _ => 1)) := by
  rw [mul_fockBasisProjector_mul_apply]
  simp only [mul_fockBasisProjector_mul_apply, ← sum_hopFold, sum_singleton, mul_one]
  refine sum_congr rfl fun Q _ => ?_
  rw [Finset.sum_mul,Finset.mul_sum]
  exact sum_congr rfl (fun Z _ => by ring)

end MatrixProducts

end HubbardMoments
