-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardMoments.Fermions

@[expose] public section

namespace HubbardMoments

open Finset
open scoped Matrix

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def doublyOccupied (S : FockState ι Bool) : Finset ι :=
  univ.filter (fun i => (i,true) ∈ S ∧ (i,false) ∈ S)

def doublonCount (S : FockState ι Bool) : ℕ := (doublyOccupied S).card

noncomputable def localPairPlus (ord : ι × Bool ↪ ℕ) (i : ι) :
    Matrix (FockState ι Bool) (FockState ι Bool) ℂ :=
  create ord (i,true) * create ord (i,false)

/-- A coherent onsite singlet-pair creation probe with arbitrary complex weights. -/
noncomputable def pairPlus (ord : ι × Bool ↪ ℕ) (f : ι → ℂ) :
    Matrix (FockState ι Bool) (FockState ι Bool) ℂ :=
  ∑ i, f i • localPairPlus ord i

noncomputable def pairMinus (ord : ι × Bool ↪ ℕ) (f : ι → ℂ) :=
  (pairPlus ord f)ᴴ

omit [Fintype ι] in
private theorem create_support {O : Type*} [DecidableEq O] {ord : O ↪ ℕ}
    {i : O} {S T : Finset O} (h : create ord i T S ≠ 0) :
    i ∉ S ∧ T = insert i S := by
  by_contra hn
  exact h (by simp [create,hn])

theorem localPairPlus_support {ord : ι × Bool ↪ ℕ} {i : ι} {S T : FockState ι Bool}
    (h : localPairPlus ord i T S ≠ 0) :
    (i,true) ∉ S ∧ (i,false) ∉ S ∧ T = insert (i,true) (insert (i,false) S) := by
  unfold localPairPlus at h
  rw [Matrix.mul_apply] at h
  obtain ⟨R,_,hr⟩ := exists_ne_zero_of_sum_ne_zero h
  have ha := create_support (left_ne_zero_of_mul hr)
  have hb := create_support (right_ne_zero_of_mul hr)
  exact ⟨fun e => ha.1 (hb.2.symm ▸ mem_insert_of_mem e),hb.1,ha.2.trans (congrArg _ hb.2)⟩

theorem localPairPlus_available {ord : ι × Bool ↪ ℕ} {i : ι} {S : FockState ι Bool}
    (hu : (i,true) ∉ S) (hd : (i,false) ∉ S) :
    localPairPlus ord i (insert (i,true) (insert (i,false) S)) S ≠ 0 := by
  unfold localPairPlus
  rw [mul_create_apply]
  have hu' : (i,true) ∉ insert (i,false) S := by simp [hu]
  simp [create,hd,hu']

theorem localPairMinus_available_iff {ord : ι × Bool ↪ ℕ} {i : ι}
    {S T : FockState ι Bool} :
    (localPairPlus ord i)ᴴ T S ≠ 0 ↔
      (i,true) ∈ S ∧ (i,false) ∈ S ∧ T = (S.erase (i,true)).erase (i,false) := by
  have separate : (i,true) ≠ (i,false) := by simp
  simp only [Matrix.conjTranspose_apply, star_ne_zero]
  constructor
  · intro h
    obtain ⟨hu,hd,rfl⟩ := localPairPlus_support h
    exact ⟨mem_insert_self .., mem_insert_of_mem (mem_insert_self ..), by
      rw [erase_insert (by simp [hu]),erase_insert hd]⟩
  · rintro ⟨hu,hd,rfl⟩
    have hd' : (i,false) ∈ S.erase (i,true) :=
      mem_erase.2 ⟨Ne.symm separate,hd⟩
    have ht : (i,true) ∉ (S.erase (i,true)).erase (i,false) :=
      fun h => notMem_erase _ _ (mem_of_mem_erase h)
    have hf := notMem_erase (i,false) (S.erase (i,true))
    simpa only [insert_erase hd',insert_erase hu] using
      (localPairPlus_available (ord := ord) ht hf)

theorem pairPlus_step {ord : ι × Bool ↪ ℕ} {f : ι → ℂ} {S T : FockState ι Bool}
    (h : pairPlus ord f T S ≠ 0) :
    T.card = S.card + 2 ∧ doublonCount T = doublonCount S + 1 := by
  simp only [pairPlus,Matrix.sum_apply,Matrix.smul_apply,smul_eq_mul] at h
  obtain ⟨i,_,hi⟩ := exists_ne_zero_of_sum_ne_zero h
  obtain ⟨hu,hd,rfl⟩ := localPairPlus_support (right_ne_zero_of_mul hi)
  have hu' : (i,true) ∉ insert (i,false) S := by simp [hu]
  constructor
  · rw [card_insert_of_notMem hu',card_insert_of_notMem hd]
  · have e : doublyOccupied (insert (i,true) (insert (i,false) S)) =
          insert i (doublyOccupied S) := by
      ext j
      by_cases hj : j=i
      · subst j; simp [doublyOccupied]
      · simp [doublyOccupied,hj]
    unfold doublonCount
    rw [e,card_insert_of_notMem]
    simp [doublyOccupied,hu]

theorem pairMinus_step {ord : ι × Bool ↪ ℕ} {f : ι → ℂ} {S T : FockState ι Bool}
    (h : pairMinus ord f T S ≠ 0) :
    S.card = T.card + 2 ∧ doublonCount S = doublonCount T + 1 := by
  apply pairPlus_step (ord := ord) (f := f)
  intro e
  exact h (by simp [pairMinus,Matrix.conjTranspose_apply,e])

/-- Vacuum and one-particle input have no removal residue. -/
theorem pairMinus_zero_below_two (ord : ι × Bool ↪ ℕ) (f : ι → ℂ)
    {S T : FockState ι Bool} (hs : S.card < 2) : pairMinus ord f T S = 0 := by
  by_contra h
  have e := (pairMinus_step h).1
  omega

noncomputable def doublonMatrix : Matrix (FockState ι Bool) (FockState ι Bool) ℂ :=
  Matrix.diagonal fun S => (doublonCount S : ℂ)

theorem doublon_comm_pairPlus (ord : ι × Bool ↪ ℕ) (f : ι → ℂ) :
    doublonMatrix * pairPlus ord f - pairPlus ord f * doublonMatrix = pairPlus ord f := by
  ext T S
  simp only [doublonMatrix,Matrix.sub_apply,Matrix.diagonal_mul,Matrix.mul_diagonal]
  by_cases h : pairPlus ord f T S = 0
  · simp [h]
  · rw [(pairPlus_step h).2,Nat.cast_add,Nat.cast_one]
    ring

theorem doublon_comm_pairMinus (ord : ι × Bool ↪ ℕ) (f : ι → ℂ) :
    doublonMatrix * pairMinus ord f - pairMinus ord f * doublonMatrix = -pairMinus ord f := by
  ext T S
  simp only [doublonMatrix,Matrix.sub_apply,Matrix.diagonal_mul,Matrix.mul_diagonal,Matrix.neg_apply]
  by_cases h : pairMinus ord f T S = 0
  · simp [h]
  · rw [(pairMinus_step h).2,Nat.cast_add,Nat.cast_one]
    ring

def minimumDoublons (L ne : ℕ) : ℕ := ne-L

abbrev Charge (ι : Type*) (ne : ℕ) := {s : FockState ι Bool // s.card=ne}

noncomputable def excessDoublonMatrix (ne : ℕ) : Matrix (Charge ι ne) (Charge ι ne) ℂ :=
  Matrix.diagonal fun s => (doublonCount s.val : ℂ) - minimumDoublons (Fintype.card ι) ne

noncomputable def chargeBlock (A : Matrix (FockState ι Bool) (FockState ι Bool) ℂ)
    (na nb : ℕ) : Matrix (Charge ι na) (Charge ι nb) ℂ :=
  A.submatrix Subtype.val Subtype.val

/-- Ordinary rectangular matrix product, written explicitly to avoid type-synonym instances. -/
noncomputable def chargeMul {a b c : ℕ} (A : Matrix (Charge ι a) (Charge ι b) ℂ)
    (B : Matrix (Charge ι b) (Charge ι c) ℂ) : Matrix (Charge ι a) (Charge ι c) ℂ :=
  fun i j => ∑ k, A i k * B k j

/-- Rectangular excess-doublon selection law for pair creation. -/
theorem excess_pairPlus (ord : ι × Bool ↪ ℕ) (f : ι → ℂ) (ne : ℕ) :
    let B := chargeBlock (pairPlus ord f) (ne+2) ne
    chargeMul (excessDoublonMatrix (ne+2)) B - chargeMul B (excessDoublonMatrix ne) =
      ((1 : ℂ) + minimumDoublons (Fintype.card ι) ne -
        minimumDoublons (Fintype.card ι) (ne+2)) • B := by
  dsimp only
  ext T S
  simp only [excessDoublonMatrix,Matrix.sub_apply,chargeMul,Matrix.diagonal_apply,
    ite_mul,mul_ite,zero_mul,mul_zero,sum_ite_eq,sum_ite_eq',mem_univ,ite_true,
    Matrix.smul_apply,smul_eq_mul,chargeBlock,Matrix.submatrix_apply]
  by_cases h : pairPlus ord f T.val S.val = 0
  · simp [h]
  · rw [(pairPlus_step h).2,Nat.cast_add,Nat.cast_one]
    ring

/-- Rectangular excess-doublon selection law for pair removal.
The displayed input particle number is `ne+2`, avoiding truncated subtraction. -/
theorem excess_pairMinus (ord : ι × Bool ↪ ℕ) (f : ι → ℂ) (ne : ℕ) :
    let B := chargeBlock (pairMinus ord f) ne (ne+2)
    chargeMul (excessDoublonMatrix ne) B - chargeMul B (excessDoublonMatrix (ne+2)) =
      ((-1 : ℂ) + minimumDoublons (Fintype.card ι) (ne+2) -
        minimumDoublons (Fintype.card ι) ne) • B := by
  dsimp only
  ext T S
  simp only [excessDoublonMatrix,Matrix.sub_apply,chargeMul,Matrix.diagonal_apply,
    ite_mul,mul_ite,zero_mul,mul_zero,sum_ite_eq,sum_ite_eq',mem_univ,ite_true,
    Matrix.smul_apply,smul_eq_mul,chargeBlock,Matrix.submatrix_apply]
  by_cases h : pairMinus ord f T.val S.val = 0
  · simp [h]
  · rw [(pairMinus_step h).2,Nat.cast_add,Nat.cast_one]
    ring

end HubbardMoments
