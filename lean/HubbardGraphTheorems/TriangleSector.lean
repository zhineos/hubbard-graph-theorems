-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardGraphTheorems.TriangleBijection
public import HubbardGraphTheorems.TriangleCounts

@[expose] public section

namespace HubbardMoments

open Finset

section Sector

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The fixed-population no-doublon sector embedded in the Fock states. -/
def cubicP (n : Bool → ℕ) : Finset (FockState ι Bool) :=
  (basis ι n).image configState

/-- All Fock states with exactly one doubly occupied site. In the mixed
three-step trace only states reachable by one spin-preserving hop
from `cubicP` can contribute. -/
noncomputable def cubicQ : Finset (FockState ι Bool) := by
  classical
  exact univ.filter (fun S => ∃! v, 2 ≤ siteOcc S v)

theorem cube_config_siteOcc (c : Config ι Bool) (v : ι) :
    siteOcc (configState c) v = if c v = none then 0 else 1 := by
  classical
  unfold siteOcc
  cases e : c v with
  | none =>
    change #({p ∈ configState c | p.1 = v}) = 0
    apply card_eq_zero.2
    ext ⟨w,t⟩
    simp only [mem_filter,mem_configState,notMem_empty,iff_false]
    rintro ⟨hc,hw⟩
    subst w
    simp_all
  | some s =>
    have hs : (configState c).filter (fun o => o.1 = v) = {(v,s)} := by
      ext ⟨w,t⟩
      simp only [mem_filter,mem_configState,mem_singleton,Prod.mk.injEq]
      constructor
      · rintro ⟨hw,rfl⟩
        exact ⟨rfl, Option.some.inj (hw.symm.trans e)⟩
      · rintro ⟨rfl,rfl⟩
        exact ⟨e,rfl⟩
    rw [hs]
    simp

theorem cubeP_nodouble (n : Bool → ℕ) {S : FockState ι Bool} (hS : S ∈ cubicP n) :
    ∀ v, siteOcc S v ≤ 1 := by
  obtain ⟨c,_,rfl⟩ := mem_image.1 hS
  intro v
  rw [cube_config_siteOcc]
  split <;> decide

theorem cubePQ_disjoint (n : Bool → ℕ) {S : FockState ι Bool} (h : S ∈ cubicP n) :
    S ∉ (cubicQ : Finset (FockState ι Bool)) := by
  classical
  intro hQ
  rw [cubicQ,mem_filter] at hQ
  obtain ⟨v,hv,_⟩ := hQ.2
  have := cubeP_nodouble n h v
  omega

omit [Fintype ι] in
theorem cube_move_else (c : Config ι Bool) {x y z : ι} (hxz : x≠z) (hyz : y≠z) :
    move c x y z = c z := by simp [move,hxz.symm,hyz.symm]

theorem cube_end_memP {n : Bool → ℕ} {c : Config ι Bool} {x y : ι} {s : Bool}
    (hc : c ∈ basis ι n) (hx : c x = some s) (hy : c y = none) (hxy : x≠y) :
    hopEnd (configState c) (x,y) s ∈ cubicP n := by
  refine mem_image.2 ⟨move c x y,move_mem_basis (i := x) hc (by simp [hx]) hy,?_⟩
  exact configState_move hx hy hxy

theorem cube_first_memP_iff {n : Bool → ℕ} {c : Config ι Bool} {x y : ι} {s : Bool}
    (hc : c ∈ basis ι n) (h : CanHop (configState c) (x,y) s) :
    hopEnd (configState c) (x,y) s ∈ cubicP n ↔ c y = none := by
  refine ⟨?_,fun hy => cube_end_memP hc (mem_configState.1 h.2.1) hy h.1⟩
  intro hy
  have hB := cubeP_nodouble n hy y
  by_contra hne
  have he := h.site_balance y
  have hxy : x≠y := h.1
  simp [hxy,cube_config_siteOcc,hne] at he
  omega

omit [Fintype ι] in
theorem cube_encode_first (S : FockState ι Bool) (x y z : ι) (s : Bool) :
    (cubicEncode S ((x,y,z),s)).1 = ((x,y),s) := by
  by_cases h : (z,s) ∈ S <;> simp [cubicEncode,h]

theorem cube_second_sector {n : Bool → ℕ} {c : Config ι Bool} {x y z : ι} {s : Bool}
    (hc : c ∈ basis ι n) (hxy : x≠y) (hxz : x≠z) (hyz : y≠z)
    (hx : c x = some s) (hy : c y = none) :
    let S := configState c
    let w := cubicEncode S ((x,y,z),s)
    let R := cubicAdvance (cubicAdvance S w.1) w.2.1
    (R ∈ cubicP n ↔ c z = none ∨ c z = some s) ∧
    (R ∈ cubicQ ↔ c z ≠ none ∧ c z ≠ some s) := by
  classical
  dsimp only
  let t := move c x y
  have ht : t ∈ basis ι n := move_mem_basis (i := x) hc (by simp [hx]) hy
  have he : hopEnd (configState c) (x,y) s = configState t :=
    (configState_move hx hy hxy).symm
  have hv : t y = some s := by simp [t,move,hx]
  have hw : t x = none := by simp [t,move,hxy]
  have hb : t z = c z := cube_move_else c hxz hyz
  by_cases hs : c z = some s
  · have hs' : (z,s) ∈ configState c := mem_configState.2 hs
    simp only [cubicEncode,ite_eq_left hs',cubicAdvance]
    rw [he]
    have hh := cube_end_memP ht (hb.trans hs) hw hxz.symm
    simp [hh,hs,cubePQ_disjoint n hh]
  · have hs' : (z,s) ∉ configState c := fun h => hs (mem_configState.1 h)
    simp only [cubicEncode,ite_eq_right hs',cubicAdvance]
    rw [he]
    by_cases hn : c z = none
    · have hh := cube_end_memP ht hv (hb.trans hn) hyz
      simp [hh,hn,cubePQ_disjoint n hh]
    · have h0 : t z ≠ none := fun e => hn (hb.symm.trans e)
      have h1 : (z,s) ∉ configState t := fun e => hs (hb.symm.trans (mem_configState.1 e))
      have hh := CanHop.of_mem_free hyz (mem_configState.2 hv) h1
      have hz := hh.site_balance z
      simp [hyz,cube_config_siteOcc,h0] at hz
      have hQ : hopEnd (configState t) (y,z) s ∈ cubicQ := by
        rw [cubicQ,mem_filter]
        refine ⟨mem_univ _,z,by omega,?_⟩
        intro w h'
        by_contra hne
        have hstep := hh.site_balance w
        have hbase := cubeP_nodouble n (mem_image.2 ⟨t,ht,rfl⟩) w
        simp only [Ne.symm hne,ite_false,add_zero] at hstep
        omega
      have hP : hopEnd (configState t) (y,z) s ∉ cubicP n :=
        fun p => cubePQ_disjoint n p hQ
      simp [hP,hQ,hn,hs]

noncomputable def cubicTarget (n : Bool → ℕ) (v : Bool) : Finset (FockState ι Bool) :=
  if v then cubicQ else cubicP n

theorem cube_route_gate {n : Bool → ℕ} {c : Config ι Bool} {x y z : ι}
    (hc : c ∈ basis ι n) (hxy : x≠y) (hxz : x≠z) (hyz : y≠z)
    (s v : Bool) :
    let S := configState c
    let r := ((x,y,z),s)
    (AdmissibleRoute S r ∧
      cubicIntermediate S (cubicP n) (cubicTarget n v) (cubicEncode S r)) ↔
    c x = some s ∧ c y = none ∧
      (if v then c z ≠ none ∧ c z ≠ some s else c z = none ∨ c z = some s) := by
  dsimp only
  constructor
  · rintro ⟨ha,hb⟩
    have hs : c x = some s := mem_configState.1 ha.2.2.2.1
    have ha' : CanHop (configState c) (x,y) s :=
      CanHop.of_mem_free hxy ha.2.2.2.1 ha.2.2.2.2
    have hi := hb.1
    rw [cube_encode_first] at hi
    have hy := (cube_first_memP_iff hc ha').1 hi
    refine ⟨hs,hy,?_⟩
    have hr := cube_second_sector hc hxy hxz hyz hs hy
    cases v
    · exact hr.1.1 hb.2
    · exact hr.2.1 hb.2
  · rintro ⟨hs,hy,hz⟩
    have ha : AdmissibleRoute (configState c) ((x,y,z),s) :=
      ⟨hxy,hxz,hyz,mem_configState.2 hs,fun e => by simpa [hy] using mem_configState.1 e⟩
    refine ⟨ha,?_,?_⟩
    · rw [cube_encode_first]
      exact cube_end_memP hc hs hy hxy
    · have hr := cube_second_sector hc hxy hxz hyz hs hy
      cases v
      · exact hr.1.2 hz
      · exact hr.2.2 hz

open scoped Matrix in
theorem cube_local_table (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ)
    {n : Bool → ℕ} {c : Config ι Bool} {x y z : ι}
    (hc : c ∈ basis ι n) (hxy : x≠y) (hxz : x≠z) (hyz : y≠z) (v : Bool) :
    let S := configState c
    (∑ s : Bool, if AdmissibleRoute S ((x,y,z),s) ∧
        cubicIntermediate S (cubicP n) (cubicTarget n v) (cubicEncode S ((x,y,z),s))
      then cubicWalkWeight h ord S (cubicEncode S ((x,y,z),s)) else 0) =
      triangleWeight hᵀ x y z * (if v then mixedTriangle c x y z else projectedTriangle c x y z) := by
  classical
  dsimp only
  have e (s : Bool) :
      (if AdmissibleRoute (configState c) ((x,y,z),s) ∧
          cubicIntermediate (configState c) (cubicP n) (cubicTarget n v)
            (cubicEncode (configState c) ((x,y,z),s))
        then cubicWalkWeight h ord (configState c) (cubicEncode (configState c) ((x,y,z),s))
        else 0) =
      if c x = some s ∧ c y = none ∧
          (if v then c z ≠ none ∧ c z ≠ some s else c z = none ∨ c z = some s)
      then (if c z = some s then -1 else 1) * triangleWeight hᵀ x y z else 0 := by
    have hg := cube_route_gate hc hxy hxz hyz s v
    dsimp only at hg
    by_cases hs : c x = some s ∧ c y = none ∧
        (if v then c z ≠ none ∧ c z ≠ some s else c z = none ∨ c z = some s)
    · rw [ite_eq_left hs,ite_eq_left (hg.2 hs)]
      have ha : AdmissibleRoute (configState c) ((x,y,z),s) :=
        ⟨hxy,hxz,hyz,mem_configState.2 hs.1,fun e => by simpa [hs.2.1] using mem_configState.1 e⟩
      simpa only [mem_configState] using cubicEncode_weight h ord ha
    · rw [ite_eq_right hs,ite_eq_right (fun e => hs (hg.1 e))]
  simp only [e, Fintype.sum_bool, mixedTriangle, projectedTriangle, occInd, spinInd,
    mem_insert, mem_singleton, forall_eq_or_imp, forall_eq]
  generalize c x = a
  generalize c y = b
  generalize c z = k
  cases v <;> rcases a with _ | ⟨_ | _⟩ <;> rcases b with _ | ⟨_ | _⟩ <;>
    rcases k with _ | ⟨_ | _⟩ <;> simp

open scoped Matrix in
theorem cube_walk_table (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ) (n : Bool → ℕ) (v : Bool) :
    walkClosed h ord (cubicP n) (cubicP n) (cubicTarget n v) =
      ∑ c ∈ basis ι n, ∑ t ∈ orientedTriangles, triangleWeight hᵀ t.1 t.2.1 t.2.2 *
        (if v then mixedTriangle c t.1 t.2.1 t.2.2 else projectedTriangle c t.1 t.2.1 t.2.2) := by
  classical
  rw [cubic_walks_by_sector_route]
  rw [show (cubicP n : Finset (FockState ι Bool)) = (basis ι n).image configState by rfl, sum_image]
  · refine sum_congr rfl fun c hc => ?_
    rw [sum_filter,Fintype.sum_prod_type,orientedTriangles,sum_filter]
    refine sum_congr rfl ?_
    rintro ⟨x,y,z⟩ _
    by_cases ht : x≠y ∧ x≠z ∧ y≠z
    · rw [ite_eq_left (show x≠y ∧ y≠z ∧ z≠x from ⟨ht.1,ht.2.2,ht.2.1.symm⟩)]
      exact cube_local_table h ord hc ht.1 ht.2.1 ht.2.2 v
    · rw [ite_eq_right (fun e => ht ⟨e.1,e.2.2.symm,e.2.1⟩)]
      refine sum_eq_zero fun s _ => ?_
      exact ite_eq_right (fun e => ht ⟨e.1.1,e.1.2.1,e.1.2.2.1⟩)
  · intro a _ b _ e
    exact configState_injective e

open scoped Matrix in
theorem projected_cubic_fixed_trace (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ)
    (hd : ∀ i, h i i = 0) (n : Bool → ℕ) (hn : n true+n false ≤ Fintype.card ι) :
    let B := cubicP n
    let N := Fintype.card ι
    let r := N-(n true+n false)
    (∑ S ∈ B, ∑ T ∈ B, ∑ R ∈ B, actualHop h ord S T * actualHop h ord T R * actualHop h ord R S) *
      (N.descFactorial 3 : ℂ) =
      Matrix.trace (h ^ 3) * ((basis ι n).card *
        (((n true : ℂ) + n false) * (r.descFactorial 2 : ℂ) -
          (((n true).descFactorial 2 : ℂ) + ((n false).descFactorial 2 : ℂ)) * r)) := by
  dsimp only
  rw [projected_cubic_walks]
  rw [show walkClosed h ord (cubicP n) (cubicP n) (cubicP n) =
    walkClosed h ord (cubicP n) (cubicP n) (cubicTarget n false) by rfl, cube_walk_table]
  have h' : ∀ i, hᵀ i i = 0 := by simpa only [Matrix.transpose_apply] using hd
  simpa only [Bool.false_eq_true,ite_false,← Matrix.transpose_pow,Matrix.trace_transpose]
    using (triangle_tables_weighted hᵀ h' n hn).1

open scoped Matrix in
theorem virtual_cubic_fixed_trace (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ) (hh : h.IsHermitian)
    (hd : ∀ i, h i i = 0) (n : Bool → ℕ) (hn : n true+n false ≤ Fintype.card ι) :
    let B := cubicP n
    let N := Fintype.card ι
    let r := N-(n true+n false)
    (∑ S ∈ B, ∑ T ∈ B, actualHop h ord S T * virtualOp cubicQ (actualHop h ord) T S) *
      (N.descFactorial 3 : ℂ) =
      Matrix.trace (h ^ 3) * ((basis ι n).card * (2 * (n true : ℂ) * n false * r)) := by
  dsimp only
  rw [virtual_cross_walks h ord hh, ← show cubicTarget n true = (cubicQ : Finset (FockState ι Bool))
    by rfl, cube_walk_table]
  have h' : ∀ i, hᵀ i i = 0 := by simpa only [Matrix.transpose_apply] using hd
  simpa only [Bool.coe_true,ite_true,← Matrix.transpose_pow,Matrix.trace_transpose]
    using (triangle_tables_weighted hᵀ h' n hn).2

private theorem cubic_normalize {a b d p v : ℂ} (hb : b≠0) (hd : d≠0) (e : a*d=v*(b*p)) :
    a/b = p/d*v := by
  field_simp
  linear_combination e

/-- Normalized third moment in the fixed-spin no-double-occupancy sector.
The numerator is the signed sum of the one-particle relay and same-spin exchange counts. -/
theorem weighted_projected_third_moment (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ)
    (hd : ∀ i, h i i = 0) (n : Bool → ℕ) (hn : n true+n false ≤ Fintype.card ι)
    (hN : 3 ≤ Fintype.card ι) (hB : (basis ι n).Nonempty) :
    let B := cubicP n
    let N := Fintype.card ι
    let r := N-(n true+n false)
    (∑ S ∈ B, ∑ T ∈ B, ∑ R ∈ B, actualHop h ord S T * actualHop h ord T R * actualHop h ord R S) /
      (basis ι n).card =
      ((((n true : ℂ) + n false) * (r.descFactorial 2 : ℂ) -
          (((n true).descFactorial 2 : ℂ) + ((n false).descFactorial 2 : ℂ)) * r) /
          (N.descFactorial 3 : ℂ)) * Matrix.trace (h ^ 3) := by
  dsimp only
  apply cubic_normalize _ _ (projected_cubic_fixed_trace h ord hd n hn)
  · exact Nat.cast_ne_zero.mpr (card_pos.mpr hB).ne'
  · exact Nat.cast_ne_zero.mpr (fun e => (not_lt_of_ge hN) (Nat.descFactorial_eq_zero_iff_lt.1 e))

/-- Normalized `Tr(T₀ T₁† T₁)` for the same projected sector,
with `T₁` the hop to a single doubly occupied site. -/
theorem weighted_virtual_triangle_cross (h : Matrix ι ι ℂ) (ord : ι × Bool ↪ ℕ) (hh : h.IsHermitian)
    (hd : ∀ i, h i i = 0) (n : Bool → ℕ) (hn : n true+n false ≤ Fintype.card ι)
    (hN : 3 ≤ Fintype.card ι) (hB : (basis ι n).Nonempty) :
    let B := cubicP n
    let N := Fintype.card ι
    let r := N-(n true+n false)
    (∑ S ∈ B, ∑ T ∈ B, actualHop h ord S T * virtualOp cubicQ (actualHop h ord) T S) /
      (basis ι n).card = ((2 * (n true : ℂ) * n false * r) / (N.descFactorial 3 : ℂ)) *
        Matrix.trace (h ^ 3) := by
  dsimp only
  apply cubic_normalize _ _ (virtual_cubic_fixed_trace h ord hh hd n hn)
  · exact Nat.cast_ne_zero.mpr (card_pos.mpr hB).ne'
  · exact Nat.cast_ne_zero.mpr (fun e => (not_lt_of_ge hN) (Nat.descFactorial_eq_zero_iff_lt.1 e))

end Sector

end HubbardMoments
