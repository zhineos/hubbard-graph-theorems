-- SPDX-License-Identifier: Apache-2.0
module

public import HubbardMoments.Weighted
public import HubbardMoments.SchriefferWolff
public import HubbardMoments.FourthMoment.FermionSigns

/-!
# Cubic hopping invariants and local signs

Here `h` denotes the coefficient of `c†ᵢ cⱼ`, i.e. `-tt` in `hubbardHoppingWeighted`.
The sector-wide path reindexing and fixed-spin multiplicities are not assumed here.
-/

@[expose] public section

namespace HubbardMoments

open Finset
open scoped Matrix

section OneBody

variable {ι : Type*}

/-- The oriented weight for three site labels (the trace convention). -/
def triangleWeight (h : Matrix ι ι ℂ) (i j k : ι) : ℂ := h i j * h j k * h k i

/-- A diagonal phase change `h ↦ D h D†` preserves each oriented product. -/
theorem triangleWeight_gauge (h : Matrix ι ι ℂ) (z : ι → ℂ)
    (hz : ∀ i, z i * star (z i) = 1) (i j k : ι) :
    triangleWeight (fun a b => z a * h a b * star (z b)) i j k = triangleWeight h i j k := by
  unfold triangleWeight
  calc
    _ = (z i * star (z i)) * (z j * star (z j)) * (z k * star (z k)) *
        (h i j * h j k * h k i) := by ring
    _ = _ := by simp only [hz, one_mul]

theorem triangleWeight_rotate (h : Matrix ι ι ℂ) (i j k : ι) :
    triangleWeight h j k i = triangleWeight h i j k := by unfold triangleWeight; ring

theorem triangleWeight_reverse (h : Matrix ι ι ℂ) (hh : h.IsHermitian) (i j k : ι) :
    triangleWeight h i k j = star (triangleWeight h i j k) := by
  unfold triangleWeight
  simp only [star_mul, hh.apply]
  ring

/-- All distinct ordered triples in the cubic trace; zero bonds already have zero weight. -/
theorem trace_cube_as_oriented_triangles [Fintype ι] [DecidableEq ι] (h : Matrix ι ι ℂ)
    (hd : ∀ i, h i i = 0) :
    Matrix.trace (h ^ 3) = ∑ i, ∑ j, ∑ k,
        if i ≠ j ∧ j ≠ k ∧ k ≠ i then triangleWeight h i j k else 0 := by
  rw [show (3 : ℕ) = 2 + 1 by decide, pow_succ, pow_two]
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Finset.sum_mul]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun j _ => sum_congr rfl fun k _ => ?_
  by_cases h₁ : i = j
  · subst j; simp [hd]
  by_cases h₂ : j = k
  · subst k; simp [hd]
  by_cases h₃ : k = i
  · subst k; simp [hd]
  simp [triangleWeight, h₁, h₂, h₃]

/-- Grouping a cyclic orientation and its reverse gives six times its real part. -/
theorem six_triangle_weights (h : Matrix ι ι ℂ) (hh : h.IsHermitian) (i j k : ι) :
    triangleWeight h i j k + triangleWeight h j k i + triangleWeight h k i j +
    triangleWeight h i k j + triangleWeight h k j i + triangleWeight h j i k =
      6 * (Complex.ofReal (triangleWeight h i j k).re) := by
  have h₁ := triangleWeight_rotate h i j k
  have h₂ := (triangleWeight_rotate h j k i).trans h₁
  have h₃ := triangleWeight_rotate h i k j
  have h₄ := (triangleWeight_rotate h k j i).trans h₃
  simp only [h₁, h₂, h₃, h₄, triangleWeight_reverse h hh i j k]
  apply Complex.ext
  · simp; ring
  · simp

theorem particleHole_odd_trace [Fintype ι] [DecidableEq ι] (h : Matrix ι ι ℂ) :
    Matrix.trace ((-hᵀ) ^ 3) = -Matrix.trace (h ^ 3) := by
  have hn : Odd (3 : ℕ) := by decide
  rw [hn.neg_pow, Matrix.trace_neg, ← Matrix.transpose_pow, Matrix.trace_transpose]

theorem particleHole_even_trace [Fintype ι] [DecidableEq ι] (h : Matrix ι ι ℂ) :
    Matrix.trace ((-hᵀ) ^ 2) = Matrix.trace (h ^ 2) := by
  have hn : Even (2 : ℕ) := by decide
  rw [hn.neg_pow, ← Matrix.transpose_pow, Matrix.trace_transpose]

/-- For Hermitian hopping a full particle–hole transformation reverses the
orientation and adds one minus sign per edge. -/
theorem triangleWeight_particleHole (h : Matrix ι ι ℂ) (hh : h.IsHermitian) (i j k : ι) :
    triangleWeight (-hᵀ) i j k = -star (triangleWeight h i j k) := by
  rw [← triangleWeight_reverse h hh i j k]
  simp only [triangleWeight, Matrix.neg_apply, Matrix.transpose_apply]
  ring

end OneBody

section Unordered

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def triangleSites (t : ι × ι × ι) : Finset ι := {t.1, t.2.1, t.2.2}

def orientedTriangles : Finset (ι × ι × ι) :=
  univ.filter fun t => t.1 ≠ t.2.1 ∧ t.2.1 ≠ t.2.2 ∧ t.2.2 ≠ t.1

private theorem triangle_fiber {i j k : ι} (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k) :
    orientedTriangles.filter (fun t => triangleSites t = {i,j,k}) =
      {(i,j,k),(j,k,i),(k,i,j),(i,k,j),(k,j,i),(j,i,k)} := by
  apply Finset.ext
  rintro ⟨a,b,c⟩
  rw [mem_filter, orientedTriangles, mem_filter]
  simp only [mem_univ, true_and]
  change ((a ≠ b ∧ b ≠ c ∧ c ≠ a) ∧ ({a,b,c} : Finset ι) = {i,j,k}) ↔ _
  simp only [mem_insert, mem_singleton, Prod.mk.injEq]
  constructor
  · rintro ⟨_, hs⟩
    have ha : a = i ∨ a = j ∨ a = k := by
      have : a ∈ ({i,j,k} : Finset ι) := hs ▸ (mem_insert_self a _)
      simpa only [mem_insert, mem_singleton] using this
    have hb : b = i ∨ b = j ∨ b = k := by
      have : b ∈ ({i,j,k} : Finset ι) := hs ▸ (mem_insert_of_mem (mem_insert_self b _))
      simpa only [mem_insert, mem_singleton] using this
    have hc : c = i ∨ c = j ∨ c = k := by
      have : c ∈ ({i,j,k} : Finset ι) := hs ▸
        (mem_insert_of_mem (mem_insert_of_mem (mem_singleton_self c)))
      simpa only [mem_insert, mem_singleton] using this
    rcases ha with rfl | rfl | rfl <;> rcases hb with rfl | rfl | rfl <;>
      rcases hc with rfl | rfl | rfl <;>
      simp_all
  · rintro (⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩ |
      ⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩)
    all_goals
      refine ⟨by simp_all [eq_comm], ?_⟩
      apply Finset.ext
      intro v
      simp only [mem_insert, mem_singleton]
      all_goals tauto

/-- An orientation-independent weight on three-site sets. -/
noncomputable def orientationReal (h : Matrix ι ι ℂ) (s : Finset ι) : ℂ :=
  (∑ t ∈ orientedTriangles.filter (fun t => triangleSites t = s),
    triangleWeight h t.1 t.2.1 t.2.2) / 6

theorem orientationReal_eq (h : Matrix ι ι ℂ) (hh : h.IsHermitian) {i j k : ι}
    (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k) :
    orientationReal h {i,j,k} = Complex.ofReal (triangleWeight h i j k).re := by
  unfold orientationReal
  rw [triangle_fiber hij hik hjk]
  have e := six_triangle_weights h hh i j k
  simp [hij,hik,hjk,hij.symm,hik.symm,hjk.symm]
  linear_combination e / 6

/-- The global `6 ∑_triangles Re(product)` formula, one term per three-site set. -/
theorem trace_cube_unordered_triangles (h : Matrix ι ι ℂ)
    (hd : ∀ i, h i i = 0) :
    Matrix.trace (h ^ 3) = 6 * ∑ s ∈ powersetCard 3 (univ : Finset ι), orientationReal h s := by
  rw [trace_cube_as_oriented_triangles h hd]
  have hs : ∀ t ∈ (orientedTriangles : Finset (ι × ι × ι)),
      triangleSites t ∈ powersetCard 3 (univ : Finset ι) := by
    rintro ⟨i,j,k⟩ ht
    simp only [orientedTriangles, mem_filter, mem_univ, true_and] at ht
    exact mem_powersetCard.2 ⟨subset_univ _, card_eq_three.2 ⟨i,j,k,ht.1,ht.2.2.symm,ht.2.1,rfl⟩⟩
  calc
    _ = ∑ t ∈ orientedTriangles, triangleWeight h t.1 t.2.1 t.2.2 := by
      simp only [orientedTriangles, sum_filter, Fintype.sum_prod_type]
    _ = ∑ s ∈ powersetCard 3 (univ : Finset ι),
        ∑ t ∈ orientedTriangles.filter (fun t => triangleSites t = s),
          triangleWeight h t.1 t.2.1 t.2.2 :=
      (sum_fiberwise_of_maps_to hs _).symm
    _ = _ := by
      rw [mul_sum]
      refine sum_congr rfl fun s _ => ?_
      unfold orientationReal
      ring

end Unordered

section TriangleSupport

variable {ι : Type*} [DecidableEq ι]

private theorem three_balanced_edges_aux {x y a b c d : ι}
    (hxy : x ≠ y) (hab : a ≠ b) (hcd : c ≠ d) (hbx : b = x)
    (h : ∀ z, (if x = z then 1 else 0) + (if a = z then 1 else 0) + (if c = z then 1 else 0) =
      (if y = z then 1 else 0) + (if b = z then 1 else 0) + (if d = z then 1 else 0)) :
    c = y ∧ d = a := by
  subst b
  have eq' (z : ι) : (if a = z then 1 else 0) + (if c = z then 1 else 0) =
      (if y = z then 1 else 0) + (if d = z then 1 else 0) := by
    have hz := h z
    omega
  have hay : a ≠ y := by
    intro e
    subst y
    have hz := eq' c
    simp [hcd.symm] at hz
  have hcy : c = y := by
    have hz := eq' y
    by_contra hcy
    simp [hay, hcy] at hz
    omega
  refine ⟨hcy, ?_⟩
  subst c
  have hz := eq' a
  by_contra hda
  simp [hay.symm, hda] at hz

/-- Every balanced collection of three nonloop edges is one directed triangle.
The two alternatives distinguish the two temporal orders after `x → y`. -/
theorem three_balanced_edges {x y a b c d : ι}
    (hxy : x ≠ y) (hab : a ≠ b) (hcd : c ≠ d)
    (h : ∀ z, (if x = z then 1 else 0) + (if a = z then 1 else 0) + (if c = z then 1 else 0) =
      (if y = z then 1 else 0) + (if b = z then 1 else 0) + (if d = z then 1 else 0)) :
    (a = y ∧ c = b ∧ d = x) ∨ (c = y ∧ a = d ∧ b = x) := by
  by_cases hbx : b = x
  · have ⟨hcy, hda⟩ := three_balanced_edges_aux hxy hab hcd hbx h
    exact Or.inr ⟨hcy, hda.symm, hbx⟩
  · have hdx : d = x := by
      have hz := h x
      by_contra hdx
      simp [hxy.symm, hbx, hdx] at hz
    have swapped (z : ι) :
        (if x = z then 1 else 0) + (if c = z then 1 else 0) + (if a = z then 1 else 0) =
        (if y = z then 1 else 0) + (if d = z then 1 else 0) + (if b = z then 1 else 0) := by
      have hz := h z
      omega
    have ⟨hay, hbc⟩ := three_balanced_edges_aux hxy hcd hab hdx swapped
    exact Or.inl ⟨hay, hbc.symm, hdx⟩

variable {σ : Type*} [DecidableEq σ] {G : SimpleGraph ι}

/-- Support statement for actual Fock hops, both projected and unrestricted. -/
theorem fock_three_hop_triangle {s t u : FockState ι σ}
    (h₁ : IsHop G s t) (h₂ : IsHop G t u) (h₃ : IsHop G u s) :
    ∃ x y a b c d, G.Adj x y ∧ G.Adj a b ∧ G.Adj c d ∧
      (∀ z, siteOcc t z + (if x = z then 1 else 0) =
        siteOcc s z + (if y = z then 1 else 0)) ∧
      (∀ z, siteOcc u z + (if a = z then 1 else 0) =
        siteOcc t z + (if b = z then 1 else 0)) ∧
      (∀ z, siteOcc s z + (if c = z then 1 else 0) =
        siteOcc u z + (if d = z then 1 else 0)) ∧
      ((a = y ∧ c = b ∧ d = x) ∨ (c = y ∧ a = d ∧ b = x)) := by
  obtain ⟨x, y, hxy, e₁⟩ := h₁.siteOcc_eq
  obtain ⟨a, b, hab, e₂⟩ := h₂.siteOcc_eq
  obtain ⟨c, d, hcd, e₃⟩ := h₃.siteOcc_eq
  refine ⟨x, y, a, b, c, d, hxy, hab, hcd, e₁, e₂, e₃, ?_⟩
  apply three_balanced_edges hxy.ne hab.ne hcd.ne
  intro z
  have := e₁ z
  have := e₂ z
  have := e₃ z
  omega

/-- The virtual excursion forces the temporal order `x → y → w → x`,
and its first destination was empty while the virtual destination was
singly occupied. This is the geometry of each nonzero cross-term summand. -/
theorem fock_virtual_triangle_order {s t u : FockState ι σ}
    (h₁ : IsHop G s t) (h₂ : IsHop G t u) (h₃ : IsHop G u s)
    (hs : ∀ v, siteOcc s v ≤ 1) (ht : ∀ v, siteOcc t v ≤ 1)
    (hu : ∃ w, 2 ≤ siteOcc u w) :
    ∃ x y w, G.Adj x y ∧ G.Adj y w ∧ G.Adj w x ∧
      siteOcc s x = 1 ∧ siteOcc s y = 0 ∧ siteOcc s w = 1 ∧
      (∀ z, siteOcc t z + (if x = z then 1 else 0) =
        siteOcc s z + (if y = z then 1 else 0)) ∧
      (∀ z, siteOcc u z + (if y = z then 1 else 0) =
        siteOcc t z + (if w = z then 1 else 0)) ∧
      (∀ z, siteOcc s z + (if w = z then 1 else 0) =
        siteOcc u z + (if x = z then 1 else 0)) := by
  obtain ⟨x,y,a,b,c,d,hxy,hab,hcd,e₁,e₂,e₃,hcycle⟩ :=
    fock_three_hop_triangle h₁ h₂ h₃
  obtain ⟨w, hw⟩ := hu
  have hwb : b = w := by
    by_contra hn
    have he := e₂ w
    have htw := ht w
    simp only [hn, ↓reduceIte] at he
    omega
  subst w
  have hcb : c = b := by
    by_contra hn
    have he := e₃ b
    have hsb := hs b
    simp only [hn, ↓reduceIte] at he
    omega
  rcases hcycle with ⟨hay, hcb', hdx⟩ | ⟨hcy, -, hbx⟩
  · subst a
    subst c
    subst d
    have he₁ := e₁ x
    have he₂ := e₁ y
    have he₃ := e₁ b
    have he₄ := e₂ b
    have hnx := hxy.ne
    have hny := hab.ne
    have hnz := hcd.ne
    simp only [hnx, hnx.symm, hny, hnz.symm, ↓reduceIte, add_zero]
      at he₁ he₂ he₃ he₄
    refine ⟨x,y,b,hxy,hab,hcd,?_,?_,?_,e₁,e₂,e₃⟩
    · have := hs x; omega
    · have := ht y; omega
    · have hs' := hs b
      have ht' := ht b
      omega
  · exact (hxy.ne (hbx.symm.trans (hcb.symm.trans hcy))).elim

end TriangleSupport

section Local

variable {O : Type*} [DecidableEq O] (ord : O ↪ ℕ)

/-- The product of the three fermion signs around a one-particle circulation
is `+1` for arbitrary spectator orbitals and arbitrary ordering. This also
applies to the virtual relay: the middle orbital of the moving spin is
unoccupied, though the same site can host the opposite spin. -/
theorem hopSign_triangle_circulation {S : Finset O} {x y z : O}
    (hy : y ∉ S) (hz : z ∉ S) :
    hopSign ord S x y * hopSign ord (insert y (S.erase x)) y z *
      hopSign ord (insert z (S.erase x)) z x = 1 := by
  rw [hopSign_relay_empty ord hy, hopSign_back ord hz, hopSign_mul_self]

/-- A same-spin exchange around a triangle is negative, including arbitrary
spectator orbitals and any orbital ordering. -/
theorem hopSign_triangle_exchange {S : Finset O} {x y z : O}
    (hx : x ∈ S) (hy : y ∈ S) (hz : z ∉ S) (hxy : x ≠ y) :
    hopSign ord S y z * hopSign ord (insert z (S.erase y)) x y *
      hopSign ord (insert z (S.erase x)) z x = -1 := by
  rw [hopSign_relay_occupied ord hx hy hz hxy, hopSign_back ord hz,
    neg_mul, hopSign_mul_self]

/-- The virtual segment takes the same moving spin from `y` into `w`
and out to `x`. The opposite spin at `w` does not change the relay sign. -/
theorem hopSign_triangle_virtual {S : Finset O} {x y w : O}
    (hy : y ∉ S) (hw : w ∉ S) :
    hopSign ord S x y * hopSign ord (insert y (S.erase x)) y w *
      hopSign ord (insert w (S.erase x)) w x = 1 :=
  hopSign_triangle_circulation ord hy hw

end Local

section WeightedHop

variable {ι σ : Type*} [Fintype ι] [DecidableEq ι] [Fintype σ] [DecidableEq σ]
  (h : Matrix ι ι ℂ) (ord : ι × σ ↪ ℕ)

/-- Link the local fermion signs to the existing weighted Hubbard matrix,
including a hop into a site already occupied by a particle of the other spin. -/
theorem weightedHop_apply_actual {S : FockState ι σ} {i j : ι} {s : σ}
    (hij : i ≠ j) (hi : (i,s) ∈ S) (hj : (j,s) ∉ S) :
    hubbardHoppingWeighted (fun a b => -h a b) ord
      (insert (j,s) (S.erase (i,s))) S =
        h j i * hopSign ord S (i,s) (j,s) := by
  simp only [hubbardHoppingWeighted_apply, neg_neg]
  have hj' : (j,s) ∉ S.erase (i,s) := fun e => hj (mem_of_mem_erase e)
  rw [sum_eq_single (i,j), sum_eq_single s]
  · simp [hi, hj', hopSign]
  · intro s' _ hss
    rw [ite_eq_right_iff.2, mul_zero]
    rintro ⟨h₁,h₂,h₃⟩
    exact (hss (congrArg Prod.snd (hop_unique h₁ h₂ (by simp [hij]) hi h₃.symm).1)).elim
  · intro b
    exact (b (mem_univ s)).elim
  · intro p hp hpij
    refine sum_eq_zero fun s' _ => ?_
    rw [ite_eq_right_iff.2, mul_zero]
    rintro ⟨h₁,h₂,h₃⟩
    have hp' := mem_arcs_top.1 hp
    have hh := hop_unique h₁ h₂ (by simp [hp']) hi h₃.symm
    have eq₁ : p.1 = i := congrArg Prod.fst hh.1
    have eq₂ : p.2 = j := congrArg Prod.fst hh.2
    exact (hpij (Prod.ext eq₁ eq₂)).elim
  · intro hmem
    exact (hmem (mem_arcs_top.2 hij)).elim

end WeightedHop

section Coefficients

variable {ι : Type*}

/-- Centering removes the mean of `V`; if the reference has zero trace, the
coefficient of `c` in the variance of `T - c V` is exactly `-2⟨TV⟩`. -/
theorem centered_variance_sub_weighted (B : Finset ι) (T V : Matrix ι ι ℂ) (c : ℂ)
    (hT : ∑ a ∈ B, T a a = 0) :
    secondMoment B (T - c • V) = secondMoment B T -
      2 * c * ((∑ a ∈ B, ∑ b ∈ B, T a b * V b a) / B.card) +
      c ^ 2 * secondMoment B V := by
  have swap : ∑ a ∈ B, ∑ b ∈ B, V a b * T b a = ∑ a ∈ B, ∑ b ∈ B, T a b * V b a := by
    rw [sum_comm]
    exact sum_congr rfl fun a _ => sum_congr rfl fun b _ => mul_comm _ _
  have sq : ∑ a ∈ B, ∑ b ∈ B, (T a b - c * V a b) * (T b a - c * V b a) =
      (∑ a ∈ B, ∑ b ∈ B, T a b * T b a) - c * (∑ a ∈ B, ∑ b ∈ B, T a b * V b a) -
      c * (∑ a ∈ B, ∑ b ∈ B, V a b * T b a) + c ^ 2 * (∑ a ∈ B, ∑ b ∈ B, V a b * V b a) := by
    simp only [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun a _ => sum_congr rfl fun b _ => by ring
  have diag : ∑ a ∈ B, (T a a - c * V a a) = (∑ a ∈ B, T a a) - c * ∑ a ∈ B, V a a := by
    rw [sum_sub_distrib, mul_sum]
  simp only [secondMoment, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul, sq, diag, swap, hT]
  ring

/-- The balanced-spin cubic numerator, written without the denominator or
binomial notation. Here `m` is the population of each spin. -/
theorem balanced_cubic_numerator (N m : ℂ) :
    (N - 2*m) * (2*m*(N - 2*m - 1) - 2*m*(m-1)) =
      2*m*(N - 2*m)*(N - 3*m) := by ring

theorem balanced_cubic_zero (m : ℂ) :
    (3*m - 2*m) * (2*m*(3*m - 2*m - 1) - 2*m*(m-1)) = 0 := by
  rw [balanced_cubic_numerator]
  ring

end Coefficients

end HubbardMoments
