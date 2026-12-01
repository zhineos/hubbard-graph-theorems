-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardGraphTheorems.PairPhysicalBridge

@[expose] public section

namespace HubbardMoments

open Finset

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

local notation "FM" => RaisingHop.FockMat ι

noncomputable def orbitalHop (ord : ι × Bool ↪ ℕ) (p : ι × ι) (s : Bool) : FM :=
  create ord (p.2,s) * annihilate ord (p.1,s)

noncomputable def singleGate (p : ι × ι) : FM :=
  fockBasisProjector (univ.filter fun S => siteOcc S p.1 = 1 ∧ siteOcc S p.2 = 1)

noncomputable def localRaise (ord : ι × Bool ↪ ℕ) (p : ι × ι) (s : Bool) : FM :=
  orbitalHop ord p s * singleGate p

noncomputable def doublonRaise (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ) : FM :=
  fun R S => if doublonCount R = doublonCount S + 1 then actualHop h ord R S else 0

private theorem orbitalHop_support {ord : ι × Bool ↪ ℕ} {p : ι × ι} {s : Bool}
    {R S : FockState ι Bool} (hp : p.1 ≠ p.2) (h : orbitalHop ord p s R S ≠ 0) :
    CanHop S p s ∧ R = hopEnd S p s := by
  rw [orbitalHop,create_mul_annihilate_apply] at h
  split at h
  next hc =>
    exact ⟨⟨hp,hc.1,hc.2.1⟩,hc.2.2⟩
  next => exact (h rfl).elim

private theorem localRaise_apply (ord : ι × Bool ↪ ℕ) (p : ι × ι) (s : Bool)
    (R S : FockState ι Bool) :
    localRaise ord p s R S =
      if siteOcc S p.1 = 1 ∧ siteOcc S p.2 = 1 then orbitalHop ord p s R S else 0 := by
  simp [localRaise,singleGate,fockBasisProjector,Matrix.mul_diagonal,mul_ite]

private theorem localRaise_support {ord : ι × Bool ↪ ℕ} {p : ι × ι} {s : Bool}
    {R S : FockState ι Bool} (hp : p.1 ≠ p.2) (h : localRaise ord p s R S ≠ 0) :
    CanHop S p s ∧ R = hopEnd S p s ∧
      siteOcc S p.1 = 1 ∧ siteOcc S p.2 = 1 ∧
      doublonCount R = doublonCount S + 1 := by
  rw [localRaise_apply] at h
  split at h
  next hg =>
    obtain ⟨hc,rfl⟩ := orbitalHop_support hp h
    exact ⟨hc,rfl,hg.1,hg.2,hc.doublon_raise_iff.mpr hg⟩
  next => exact (h rfl).elim

private theorem localRaise_mask_eq {ord : ι × Bool ↪ ℕ} {p : ι × ι} {s : Bool}
    (hp : p.1 ≠ p.2) (R S : FockState ι Bool) :
    localRaise ord p s R S =
      if doublonCount R = doublonCount S + 1 then orbitalHop ord p s R S else 0 := by
  rw [localRaise_apply]
  by_cases h : orbitalHop ord p s R S = 0
  · simp [h]
  · obtain ⟨hc,rfl⟩ := orbitalHop_support hp h
    simp only [hc.doublon_raise_iff]

theorem doublonRaise_eq_sum (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ) :
    doublonRaise h ord = ∑ p ∈ arcs (⊤ : SimpleGraph ι), ∑ s : Bool,
      h p.2 p.1 • localRaise ord p s := by
  classical
  ext R S
  simp only [doublonRaise,Matrix.sum_apply,Matrix.smul_apply,smul_eq_mul]
  have hhop : actualHop h ord R S =
      ∑ p ∈ arcs (⊤ : SimpleGraph ι), ∑ s : Bool, h p.2 p.1 * orbitalHop ord p s R S := by
    simp [actualHop,hubbardHoppingWeighted_apply,orbitalHop,create_mul_annihilate_apply,
      mul_ite]
  rw [hhop]
  by_cases hD : doublonCount R = doublonCount S + 1
  · rw [ite_eq_left hD]
    refine sum_congr rfl fun p hp => sum_congr rfl fun s _ => ?_
    have hsep : p.1 ≠ p.2 := by simpa [arcs] using hp
    rw [localRaise_mask_eq hsep,ite_eq_left hD]
  · rw [ite_eq_right hD]
    symm
    refine sum_eq_zero fun p hp => sum_eq_zero fun s _ => ?_
    have hsep : p.1 ≠ p.2 := by simpa [arcs] using hp
    rw [localRaise_mask_eq hsep,ite_eq_right hD,mul_zero]

private theorem gate_comm {M : FM} {p : ι × ι}
    (h : ∀ {R S}, M R S ≠ 0 → siteOcc R p.1 = siteOcc S p.1 ∧
      siteOcc R p.2 = siteOcc S p.2) : singleGate p * M = M * singleGate p := by
  classical
  ext R S
  simp only [singleGate,fockBasisProjector,Matrix.diagonal_mul,Matrix.mul_diagonal,
    mem_filter,mem_univ,true_and]
  by_cases hn : M R S = 0
  · simp [hn]
  · obtain ⟨h1,h2⟩ := h hn
    rw [h1,h2]
    exact mul_comm _ _

private theorem gate_gate (p q : ι × ι) : singleGate p * singleGate q = singleGate q * singleGate p := by
  apply gate_comm
  intro R S h
  have hrs : R = S := by
    by_contra hne
    exact h (by simp [singleGate,fockBasisProjector,Matrix.diagonal_apply_ne _ hne])
  subst R
  simp

private theorem orbitalHop_other_site {ord : ι × Bool ↪ ℕ} {p : ι × ι} {s : Bool}
    {i : ι} {R S : FockState ι Bool} (hp : p.1 ≠ p.2)
    (h1 : p.1 ≠ i) (h2 : p.2 ≠ i) (h : orbitalHop ord p s R S ≠ 0) :
    siteOcc R i = siteOcc S i := by
  obtain ⟨hc,rfl⟩ := orbitalHop_support hp h
  simpa [h1,h2] using hc.site_balance i

private theorem probe_other_site {ord : ι × Bool ↪ ℕ} {i j : ι} {plus : Bool}
    {R S : FockState ι Bool} (hj : j ≠ i) (h : RaisingHop.probeMonomial ord plus i R S ≠ 0) :
    siteOcc R j = siteOcc S j := by
  rw [(RaisingHop.probeMonomial_occupation h).2]
  simp [RaisingHop.probe,hj]

private def HopApart (p q : ι × ι) : Prop :=
  p.1 ≠ q.1 ∧ p.1 ≠ q.2 ∧ p.2 ≠ q.1 ∧ p.2 ≠ q.2

private theorem localRaise_comm_probe (ord : ι × Bool ↪ ℕ) {p : ι × ι} {i : ι}
    (s plus : Bool) (h1 : p.1 ≠ i) (h2 : p.2 ≠ i) :
    Commute (localRaise ord p s) (RaisingHop.probeMonomial ord plus i) := by
  have hg : Commute (singleGate p) (RaisingHop.probeMonomial ord plus i) :=
    gate_comm (fun h => ⟨probe_other_site h1 h,probe_other_site h2 h⟩)
  have hf : Commute (orbitalHop ord p s) (RaisingHop.probeMonomial ord plus i) := by
    change (ladder ord true (p.2,s) * ladder ord false (p.1,s)) *
        (ladder ord plus (i,plus) * ladder ord plus (i,!plus)) = _
    exact disjoint_ladder_pairs_commute ord true false plus plus
      (fun e => h2 (congrArg Prod.fst e)) (fun e => h2 (congrArg Prod.fst e))
      (fun e => h1 (congrArg Prod.fst e)) (fun e => h1 (congrArg Prod.fst e))
  exact hf.mul_left hg

private theorem localRaise_comm_apart (ord : ι × Bool ↪ ℕ) {p q : ι × ι}
    (hp : p.1 ≠ p.2) (hq : q.1 ≠ q.2) (ha : HopApart p q) (s t : Bool) :
    Commute (localRaise ord p s) (localRaise ord q t) := by
  have hg : Commute (singleGate p) (singleGate q) := gate_gate _ _
  have hgq : Commute (singleGate p) (orbitalHop ord q t) :=
    gate_comm (fun h => ⟨orbitalHop_other_site hq ha.1.symm ha.2.1.symm h,
      orbitalHop_other_site hq ha.2.2.1.symm ha.2.2.2.symm h⟩)
  have hgp : Commute (orbitalHop ord p s) (singleGate q) :=
    (show Commute (singleGate q) (orbitalHop ord p s) from
      gate_comm (fun h => ⟨orbitalHop_other_site hp ha.1 ha.2.2.1 h,
        orbitalHop_other_site hp ha.2.1 ha.2.2.2 h⟩)).symm
  have ho : Commute (orbitalHop ord p s) (orbitalHop ord q t) := by
    change (ladder ord true (p.2,s) * ladder ord false (p.1,s)) *
        (ladder ord true (q.2,t) * ladder ord false (q.1,t)) = _
    exact disjoint_ladder_pairs_commute ord true false true false
      (fun e => ha.2.2.2 (congrArg Prod.fst e)) (fun e => ha.2.2.1 (congrArg Prod.fst e))
      (fun e => ha.2.1 (congrArg Prod.fst e))
      (fun e => (ha.1 : p.1 ≠ q.1) (congrArg (fun a : ι × Bool => a.1) e))
  exact (ho.mul_right hgp).mul_left (hgq.mul_right hg)

omit [Fintype ι] in
private theorem overlap_of_not_apart {p q : ι × ι} (h : ¬ HopApart p q) :
    ∃ j, (j = p.1 ∨ j = p.2) ∧ (j = q.1 ∨ j = q.2) := by
  by_cases h1 : p.1 = q.1
  · exact ⟨p.1,Or.inl rfl,Or.inl h1⟩
  by_cases h2 : p.1 = q.2
  · exact ⟨p.1,Or.inl rfl,Or.inr h2⟩
  by_cases h3 : p.2 = q.1
  · exact ⟨p.2,Or.inr rfl,Or.inl h3⟩
  by_cases h4 : p.2 = q.2
  · exact ⟨p.2,Or.inr rfl,Or.inr h4⟩
  exact (h ⟨h1,h2,h3,h4⟩).elim

private theorem localRaise_from_single {ord : ι × Bool ↪ ℕ} {p : ι × ι} {s : Bool}
    {j : ι} {R S : FockState ι Bool} (hp : p.1 ≠ p.2) (hj : j = p.1 ∨ j = p.2)
    (h : localRaise ord p s R S ≠ 0) : siteOcc S j = 1 := by
  have hs := (localRaise_support hp h).2.2
  rcases hj with rfl | rfl
  · exact hs.1
  · exact hs.2.1

private theorem localRaise_to_not_single {ord : ι × Bool ↪ ℕ} {p : ι × ι} {s : Bool}
    {j : ι} {R S : FockState ι Bool} (hp : p.1 ≠ p.2) (hj : j = p.1 ∨ j = p.2)
    (h : localRaise ord p s R S ≠ 0) : siteOcc R j ≠ 1 := by
  have hs := localRaise_from_single hp hj h
  obtain ⟨hc,rfl,_,_,_⟩ := localRaise_support hp h
  have he := hc.site_balance j
  rcases hj with rfl | rfl
  · simp [hp.symm,hs] at he
    simp [he]
  · simp [hp,hs] at he
    simp [he]

private theorem probe_does_not_restore_single {ord : ι × Bool ↪ ℕ} {plus : Bool} {i j : ι}
    {R S : FockState ι Bool} (h : RaisingHop.probeMonomial ord plus i R S ≠ 0)
    (hs : siteOcc S j ≠ 1) : siteOcc R j ≠ 1 := by
  rw [(RaisingHop.probeMonomial_occupation h).2]
  by_cases hj : j = i
  · subst j
    cases plus <;> simp [RaisingHop.probe]
  · simp [RaisingHop.probe,hj,hs]

private theorem localRaise_overlap (ord : ι × Bool ↪ ℕ) {p q : ι × ι}
    (hp : p.1 ≠ p.2) (hq : q.1 ≠ q.2) (ha : ¬ HopApart p q) (s t : Bool) :
    localRaise ord p s * localRaise ord q t = 0 := by
  classical
  obtain ⟨j,hjp,hjq⟩ := overlap_of_not_apart ha
  ext R S
  rw [Matrix.mul_apply,Matrix.zero_apply]
  refine sum_eq_zero fun Q _ => ?_
  by_contra h
  exact (localRaise_to_not_single hq hjq (right_ne_zero_of_mul h))
    (localRaise_from_single hp hjp (left_ne_zero_of_mul h))

private theorem localRaise_overlap_probe (ord : ι × Bool ↪ ℕ) {p q : ι × ι}
    (hp : p.1 ≠ p.2) (hq : q.1 ≠ q.2) (ha : ¬ HopApart p q) (s t plus : Bool) (i : ι) :
    localRaise ord p s * RaisingHop.probeMonomial ord plus i * localRaise ord q t = 0 := by
  classical
  obtain ⟨j,hjp,hjq⟩ := overlap_of_not_apart ha
  ext R S
  rw [Matrix.mul_apply,Matrix.zero_apply]
  refine sum_eq_zero fun Q _ => ?_
  by_contra h
  have h₁ := localRaise_to_not_single hq hjq (right_ne_zero_of_mul h)
  have h₂ := left_ne_zero_of_mul h
  rw [Matrix.mul_apply] at h₂
  obtain ⟨A,_,hA⟩ := exists_ne_zero_of_sum_ne_zero h₂
  exact (probe_does_not_restore_single (right_ne_zero_of_mul hA) h₁)
    (localRaise_from_single hp hjp (left_ne_zero_of_mul hA))

private def pairComm {A : Type*} [Ring A] (a b : A) : A := a * b - b * a

private theorem localRaise_double_comm (ord : ι × Bool ↪ ℕ) {p q : ι × ι}
    (hp : p.1 ≠ p.2) (hq : q.1 ≠ q.2) (s t plus : Bool) (i : ι) :
    pairComm (localRaise ord p s)
        (pairComm (localRaise ord q t) (RaisingHop.probeMonomial ord plus i)) = 0 := by
  classical
  by_cases ha : HopApart p q
  · by_cases hi : q.1 = i ∨ q.2 = i
    · have hpx : p.1 ≠ i := by
        intro h
        rcases hi with hi | hi
        · exact ha.1 (h.trans hi.symm)
        · exact ha.2.1 (h.trans hi.symm)
      have hpy : p.2 ≠ i := by
        intro h
        rcases hi with hi | hi
        · exact ha.2.2.1 (h.trans hi.symm)
        · exact ha.2.2.2 (h.trans hi.symm)
      have he := localRaise_comm_apart ord hp hq ha s t
      have hb := localRaise_comm_probe ord s plus hpx hpy
      unfold pairComm
      exact sub_eq_zero.mpr ((he.mul_right hb).sub_right (hb.mul_right he)).eq
    · have he : q.1 ≠ i ∧ q.2 ≠ i := not_or.mp hi
      simp [pairComm,(localRaise_comm_probe ord t plus he.1 he.2).eq]
  · have ha' : ¬ HopApart q p := fun h => ha ⟨h.1.symm,h.2.2.1.symm,h.2.1.symm,h.2.2.2.symm⟩
    simp only [pairComm,mul_sub,sub_mul,← mul_assoc,localRaise_overlap ord hp hq ha s t,
      localRaise_overlap_probe ord hp hq ha s t plus i,
      localRaise_overlap_probe ord hq hp ha' t s plus i,zero_mul,sub_self]
    rw [mul_assoc,localRaise_overlap ord hq hp ha' t s]
    simp

private theorem pairComm_sum_left {A J : Type*} [Ring A] (s : Finset J) (a : J → A) (b : A) :
    pairComm (∑ j ∈ s, a j) b = ∑ j ∈ s, pairComm (a j) b := by
  simp only [pairComm,sum_mul,mul_sum,sum_sub_distrib]

private theorem pairComm_sum_right {A J : Type*} [Ring A] (s : Finset J) (a : J → A) (b : A) :
    pairComm b (∑ j ∈ s, a j) = ∑ j ∈ s, pairComm b (a j) := by
  simp only [pairComm,sum_mul,mul_sum,sum_sub_distrib]

private theorem pairComm_smul_left (z : ℂ) (A B : FM) :
    pairComm (z • A) B = z • pairComm A B := by
  simp [pairComm,smul_sub]

private theorem pairComm_smul_right (z : ℂ) (A B : FM) :
    pairComm A (z • B) = z • pairComm A B := by
  simp [pairComm,smul_sub]

/-- The quadratic nested commutator vanishes on full Fock space. This
algebraic route incorporates both path orderings without a spin reindexing. -/
theorem doublonRaise_double_comm (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ)
    (plus : Bool) (i : ι) :
    let J := doublonRaise h ord
    let B := RaisingHop.probeMonomial ord plus i
    J * (J * B - B * J) - (J * B - B * J) * J = 0 := by
  classical
  change pairComm (doublonRaise h ord)
    (pairComm (doublonRaise h ord) (RaisingHop.probeMonomial ord plus i)) = 0
  simp only [doublonRaise_eq_sum,pairComm_sum_left,pairComm_sum_right,
    pairComm_smul_left,pairComm_smul_right]
  refine sum_eq_zero fun p hp => sum_eq_zero fun s _ =>
    sum_eq_zero fun q hq => sum_eq_zero fun t _ => ?_
  have hp' : p.1 ≠ p.2 := by simpa [arcs] using hp
  have hq' : q.1 ≠ q.2 := by simpa [arcs] using hq
  rw [localRaise_double_comm ord hq' hp',smul_zero,smul_zero]

noncomputable def doublonProjector (d : ℕ) : FM :=
  fockBasisProjector (univ.filter fun S => doublonCount S = d)

private theorem projector_preserves_range {A : FM} {d : ℕ}
    (hm : ∀ {R S}, A R S ≠ 0 → doublonCount R = d) :
    doublonProjector d * A = A := by
  classical
  ext R S
  simp only [doublonProjector,fockBasisProjector,Matrix.diagonal_mul,
    mem_filter,mem_univ,true_and,ite_mul,one_mul,zero_mul]
  by_cases h : A R S = 0
  · simp [h]
  · simp [hm h]

private theorem raise_range (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ) {A : FM} {d : ℕ}
    (hm : ∀ {R S}, A R S ≠ 0 → doublonCount R = d) {R S : FockState ι Bool}
    (hn : (doublonRaise h ord * A) R S ≠ 0) : doublonCount R = d + 1 := by
  classical
  rw [Matrix.mul_apply] at hn
  obtain ⟨Q,_,hq⟩ := exists_ne_zero_of_sum_ne_zero hn
  have hq' := hm (right_ne_zero_of_mul hq)
  have hr := left_ne_zero_of_mul hq
  rw [doublonRaise] at hr
  split at hr
  next hd => exact hd.trans (congrArg (· + 1) hq')
  next => exact (hr rfl).elim

private theorem projector_hop_eq_raise (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ)
    {A : FM} {d : ℕ} (hm : ∀ {R S}, A R S ≠ 0 → doublonCount R = d) :
    doublonProjector (d+1) * (actualHop h ord * A) = doublonRaise h ord * A := by
  classical
  ext R S
  simp only [doublonProjector,fockBasisProjector,Matrix.diagonal_mul,mem_filter,mem_univ,
    true_and,ite_mul,one_mul,zero_mul]
  by_cases hd : doublonCount R = d + 1
  · rw [ite_eq_left hd,Matrix.mul_apply,Matrix.mul_apply]
    refine sum_congr rfl fun Q _ => ?_
    by_cases hq : A Q S = 0
    · simp [hq]
    · simp [doublonRaise,hd,hm hq]
  · rw [ite_eq_right hd]
    by_contra! hn
    exact hd (raise_range h ord hm (Ne.symm hn))

private theorem pairProbe_step {ord : ι × Bool ↪ ℕ} {plus : Bool} {i : ι} {R S : FockState ι Bool}
    (h : RaisingHop.probeMonomial ord plus i R S ≠ 0) :
    if plus then doublonCount R = doublonCount S + 1 else doublonCount S = doublonCount R + 1 := by
  classical
  let w : ι → ℂ := fun j => if i = j then 1 else 0
  have hloc : pairPlus ord w = localPairPlus ord i := by
    unfold pairPlus
    rw [sum_eq_single i]
    · simp [w]
    · intro j _ hne
      simp [w,hne.symm]
    · simp
  cases plus
  · simp only [Bool.false_eq_true,ite_false]
    rw [RaisingHop.probeMonomial_minus_eq,← hloc,← pairMinus] at h
    exact (pairMinus_step h).2
  · simp only [ite_true]
    rw [RaisingHop.probeMonomial_plus_eq,← hloc] at h
    exact (pairPlus_step h).2

private def finalBase (plus : Bool) : ℕ := if plus then 2 else 0

private theorem probe_range_one (ord : ι × Bool ↪ ℕ) (plus : Bool) (i : ι) {A : FM}
    (hm : ∀ {R S}, A R S ≠ 0 → doublonCount R = 1) {R S : FockState ι Bool}
    (hn : (RaisingHop.probeMonomial ord plus i * A) R S ≠ 0) :
    doublonCount R = finalBase plus := by
  classical
  rw [Matrix.mul_apply] at hn
  obtain ⟨Q,_,hq⟩ := exists_ne_zero_of_sum_ne_zero hn
  have hu := hm (right_ne_zero_of_mul hq)
  have hp := pairProbe_step (left_ne_zero_of_mul hq)
  cases plus <;> simp [finalBase,hu] at hp ⊢
  · omega
  · exact hp

/-- The atomic `X=0` block at half filling has one electron at every site. -/
theorem half_filled_zero_doublons_single (S : FockState ι Bool)
    (hN : S.card = Fintype.card ι) (hD : doublonCount S = 0) (j : ι) :
    siteOcc S j = 1 := by
  classical
  have hsum : (∑ i : ι, siteOcc S i) = S.card := by
    simp only [siteOcc,card_filter]
    rw [sum_comm]
    simp
  have hle (i : ι) : siteOcc S i ≤ 1 := by
    have hb := siteOcc_le_two S i
    have he : doublyOccupied S = ∅ := card_eq_zero.mp hD
    have hne : siteOcc S i ≠ 2 := by
      intro hh
      have hm := (mem_doublyOccupied_iff_two S i).mpr hh
      simp [he] at hm
    omega
  have heq : (∑ i : ι, siteOcc S i) = ∑ _i : ι, (1 : ℕ) := by simpa [hN] using hsum
  exact (sum_eq_sum_iff_of_le (fun i _ => hle i)).mp heq j (mem_univ _)

/-- The projected-product identity for actual Hubbard hopping and onsite pair
operators. `A` may be any fixed-spin ensemble of singly-occupied basis states.
The two final doublon counts are `3,2` (addition) or `1,0` (removal);
restricting the output rows to the corresponding charge sector gives the
rectangular identity with the atomic excess-doublon projectors. -/
theorem projected_pair_factor_two (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ)
    (plus : Bool) (i : ι) (A : Finset (FockState ι Bool))
    (ha : ∀ S ∈ A, ∀ j, siteOcc S j = 1) :
    let T := actualHop h ord
    let B := RaisingHop.probeMonomial ord plus i
    let P := doublonProjector (ι := ι)
    let f := if plus then 2 else 0
    P (f+1) * B * P 2 * T * P 1 * T * fockBasisProjector A =
      (2 : ℕ) • (P (f+1) * T * P f * B * P 1 * T * fockBasisProjector A) := by
  classical
  let J := doublonRaise h ord
  let T := actualHop h ord
  let B := RaisingHop.probeMonomial ord plus i
  let Q := fockBasisProjector A
  let P := doublonProjector (ι := ι)
  let f := finalBase plus
  have qs {R S : FockState ι Bool} (hn : Q R S ≠ 0) : R = S ∧ S ∈ A := by
    by_cases hr : R = S <;> by_cases hs : S ∈ A
    · exact ⟨hr,hs⟩
    · exact (hn (by simp [Q,fockBasisProjector,hr,hs])).elim
    · exact (hn (by simp [Q,fockBasisProjector,Matrix.diagonal_apply_ne _ hr])).elim
    · exact (hn (by simp [Q,fockBasisProjector,Matrix.diagonal_apply_ne _ hr])).elim
  have q0 {R S : FockState ι Bool} (hn : Q R S ≠ 0) : doublonCount R = 0 := by
    obtain ⟨rfl,hs⟩ := qs hn
    have he : doublyOccupied R = ∅ := by
      ext j
      simp [mem_doublyOccupied_iff_two,ha R hs j]
    simp [doublonCount,he]
  have b0 : B * Q = 0 := by
    ext R S
    rw [Matrix.mul_apply,Matrix.zero_apply]
    refine sum_eq_zero fun Z _ => ?_
    by_contra hp
    obtain ⟨rfl,hs⟩ := qs (right_ne_zero_of_mul hp)
    have hk := (RaisingHop.probeMonomial_occupation (left_ne_zero_of_mul hp)).1
    cases plus <;> simp [RaisingHop.canProbe,ha Z hs i] at hk
  have hr1 : P 1 * (T * Q) = J * Q := projector_hop_eq_raise h ord q0
  have range1 {R S : FockState ι Bool} (hn : (J * Q) R S ≠ 0) :
      doublonCount R = 1 := raise_range h ord q0 hn
  have hr2 : P 2 * (T * (J * Q)) = J * (J * Q) := projector_hop_eq_raise h ord range1
  have rangef {R S : FockState ι Bool} (hn : (B * (J * Q)) R S ≠ 0) :
      doublonCount R = f := probe_range_one ord plus i range1 hn
  have hf : P f * (B * (J * Q)) = B * (J * Q) := projector_preserves_range rangef
  have hrf : P (f+1) * (T * (B * (J * Q))) = J * (B * (J * Q)) :=
    projector_hop_eq_raise h ord rangef
  have hpf : P (f+1) * (J * (B * (J * Q))) = J * (B * (J * Q)) :=
    projector_preserves_range (raise_range h ord rangef)
  have hcom : (J * (J * B - B * J) - (J * B - B * J) * J) * Q = 0 := by
    rw [show J * (J * B - B * J) - (J * B - B * J) * J = 0 from doublonRaise_double_comm h ord plus i,
      zero_mul]
  have hc : 0 - J * (B * (J * Q)) - (J * (B * (J * Q)) - B * (J * (J * Q))) = 0 := by
    simpa only [mul_sub,sub_mul,mul_assoc,b0,mul_zero] using hcom
  let L := B * (J * (J * Q))
  let W := J * (B * (J * Q))
  have hpath : L = (2 : ℕ) • W := by
    rw [two_nsmul]
    change 0 - W - (W - L) = 0 at hc
    calc
      L = (0 - W - (W - L)) + (W + W) := by abel
      _ = W + W := by rw [hc,zero_add]
  change P (f+1) * B * P 2 * T * P 1 * T * Q =
      (2 : ℕ) • (P (f+1) * T * P f * B * P 1 * T * Q)
  simp only [mul_assoc,hr1,hr2,hf,hrf]
  change P (f+1) * L = (2 : ℕ) • W
  rw [hpath,two_nsmul,mul_add,hpf]

/-- Physical half-filled input defined by electron count and doublon count.
`source` may additionally restrict the spin populations. -/
theorem half_filled_projected_pair_factor_two
    (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ)
    (plus : Bool) (i : ι) (source : Finset (FockState ι Bool)) :
    let T := actualHop h ord
    let B := RaisingHop.probeMonomial ord plus i
    let P := doublonProjector (ι := ι)
    let f := if plus then 2 else 0
    let P₀ := fockBasisProjector
      (source.filter fun S => S.card = Fintype.card ι ∧ doublonCount S = 0)
    P (f+1) * B * P 2 * T * P 1 * T * P₀ =
      (2 : ℕ) • (P (f+1) * T * P f * B * P 1 * T * P₀) :=
  projected_pair_factor_two h ord plus i _ (fun S hs =>
    let h₀ := (mem_filter.mp hs).2
    half_filled_zero_doublons_single S h₀.1 h₀.2)

end HubbardMoments
