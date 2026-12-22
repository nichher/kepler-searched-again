/-
Copyright (c) 2026 Nicholas Hernandez. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Nicholas Hernandez (with AI assistance)
-/
import GeometricUnity.Main

/-!
# The link with Mathlib's spin group

`shiab_spin` is stated for any `(u, v, K)` satisfying `IsSpin`. Here we check that every element of
Mathlib's `spinGroup` gives such a triple, in every signature. So the equivariance theorem really is
about the spin group, for example `Spin(7,7)`.
-/

namespace GeometricUnity

attribute [-instance] Module.complexToReal Algebra.complexToReal

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The quadratic form `Σ η_a x_a²`. -/
noncomputable def diagForm (η : ι → ℝ) : QuadraticForm ℝ (ι → ℝ) :=
  QuadraticMap.weightedSumSquares ℝ η

omit [DecidableEq ι] in
theorem polar_diagForm (η : ι → ℝ) (x y : ι → ℝ) :
    QuadraticMap.polar (diagForm η) x y = 2 * ∑ a, η a * (x a * y a) := by
  simp only [QuadraticMap.polar, diagForm, QuadraticMap.weightedSumSquares_apply, smul_eq_mul,
    Pi.add_apply, ← Finset.sum_sub_distrib, Finset.mul_sum]
  exact Finset.sum_congr rfl fun a _ => by ring

/-- The standard generators of the real Clifford algebra. -/
noncomputable def gen (η : ι → ℝ) (a : ι) : CliffordAlgebra (diagForm η) :=
  CliffordAlgebra.ι _ (Pi.single a 1)

theorem ι_eq_sum (η : ι → ℝ) (x : ι → ℝ) :
    CliffordAlgebra.ι (diagForm η) x = ∑ a, x a • gen η a := by
  have hx : x = ∑ a, x a • (Pi.single a 1 : ι → ℝ) := by
    ext b; simp [Finset.sum_apply, Pi.single_apply]
  conv_lhs => rw [hx]
  simp only [map_sum, map_smul, gen]

/-- Every element `g` of Mathlib's spin group rotates the generators, and the rotation preserves the
metric. -/
theorem isSpin_of_mem_spinGroup (η : ι → ℝ) (hη : ∀ a, η a * η a = 1)
    (g : CliffordAlgebra (diagForm η)) (hg : g ∈ spinGroup (diagForm η)) :
    ∃ K : ι → ι → ℝ, IsSpin η (gen η) g (star g) K := by
  have h1 : star g * g = 1 := spinGroup.star_mul_self_of_mem hg
  have h2 : g * star g = 1 := spinGroup.mul_star_self_of_mem hg
  let x : (CliffordAlgebra (diagForm η))ˣ := ⟨g, star g, h2, h1⟩
  have hx : (x : CliffordAlgebra (diagForm η)) ∈ spinGroup (diagForm η) := hg
  have hr : ∀ c, ∃ m : ι → ℝ, CliffordAlgebra.ι (diagForm η) m = g * gen η c * star g := by
    intro c
    have h := spinGroup.conjAct_smul_ι_mem_range_ι hx (Pi.single c 1)
    rw [ConjAct.units_smul_def, ConjAct.ofConjAct_toConjAct] at h
    exact h
  choose m hm using hr
  have hinj : Function.Injective (algebraMap ℝ (CliffordAlgebra (diagForm η))) := by
    have : Nontrivial (CliffordAlgebra (diagForm η)) := inferInstance
    exact (algebraMap ℝ (CliffordAlgebra (diagForm η))).injective
  -- conjugation preserves the bilinear form
  have hpol : ∀ c d, QuadraticMap.polar (diagForm η) (m c) (m d) =
      QuadraticMap.polar (diagForm η) (Pi.single c 1) (Pi.single d 1) := by
    intro c d
    apply hinj
    rw [← CliffordAlgebra.ι_mul_ι_add_swap, hm, hm]
    have e : g * gen η c * star g * (g * gen η d * star g) +
        g * gen η d * star g * (g * gen η c * star g) =
        g * (gen η c * gen η d + gen η d * gen η c) * star g := by
      calc _ = g * gen η c * (star g * g) * gen η d * star g +
            g * gen η d * (star g * g) * gen η c * star g := by noncomm_ring
        _ = _ := by rw [h1]; noncomm_ring
    rw [e, gen, gen, CliffordAlgebra.ι_mul_ι_add_swap, ← Algebra.commutes, mul_assoc, h2, mul_one]
  let N : Matrix ι ι ℝ := Matrix.of fun a c => m c a
  let D : Matrix ι ι ℝ := Matrix.diagonal η
  have hDD : D * D = 1 := by
    simp only [D, Matrix.diagonal_mul_diagonal, hη, Matrix.diagonal_one]
  have hN : N.transpose * D * N = D := by
    ext c d
    have h := hpol c d
    rw [polar_diagForm, polar_diagForm] at h
    have h' : ∑ a, η a * (m c a * m d a) =
        ∑ a, η a * ((Pi.single c 1 : ι → ℝ) a * (Pi.single d 1 : ι → ℝ) a) := by linarith
    have hl : (N.transpose * D * N) c d = ∑ a, η a * (m c a * m d a) := by
      rw [Matrix.mul_apply]
      simp only [D, Matrix.mul_diagonal, N, Matrix.transpose_apply, Matrix.of_apply]
      exact Finset.sum_congr rfl fun a _ => by ring
    rw [hl, h']
    by_cases hcd : c = d
    · subst hcd; simp [D, Pi.single_apply]
    · simp [D, Pi.single_apply, hcd, Ne.symm hcd]
  have hN' : N * D * N.transpose = D := by
    have e1 : (D * N.transpose * D) * N = 1 := by
      calc _ = D * (N.transpose * D * N) := by noncomm_ring
        _ = 1 := by rw [hN, hDD]
    have e2 : N * (D * N.transpose * D) = 1 := mul_eq_one_comm.mp e1
    calc _ = N * (D * N.transpose * D) * D := by
          calc _ = N * D * N.transpose * 1 := by rw [Matrix.mul_one]
            _ = _ := by rw [← hDD]; noncomm_ring
      _ = D := by rw [e2, Matrix.one_mul]
  refine ⟨fun a c => m c a, h1, fun c => ?_, fun a b => ?_⟩
  · rw [← hm, ι_eq_sum]
  · have h := congrFun (congrFun hN' a) b
    rw [Matrix.mul_apply] at h
    simp only [D, Matrix.mul_diagonal, N, Matrix.transpose_apply, Matrix.of_apply,
      Matrix.diagonal_apply] at h
    exact h

/-- An algebra map carries spin transformations to spin transformations. -/
theorem IsSpin.map {A B : Type*} [Ring A] [Algebra ℝ A] [Ring B] [Algebra ℝ B] {η : ι → ℝ}
    {e : ι → A} {u v : A} {K : ι → ι → ℝ} (h : IsSpin η e u v K) (ρ : A →ₐ[ℝ] B) :
    IsSpin η (fun a => ρ (e a)) (ρ u) (ρ v) K where
  inv := by rw [← map_mul, h.inv, map_one]
  rot c := by rw [← map_mul, ← map_mul, h.rot]; simp only [map_sum, map_smul]
  metric := h.metric

/-- Elements satisfying the Clifford relations define a representation of the Clifford algebra. -/
noncomputable def cliffordRep {A : Type*} [Ring A] [Algebra ℝ A] {η : ι → ℝ} {e : ι → A}
    (h : IsClifford η e) : CliffordAlgebra (diagForm η) →ₐ[ℝ] A :=
  CliffordAlgebra.lift _ ⟨∑ a, (LinearMap.proj a : (ι → ℝ) →ₗ[ℝ] ℝ).smulRight (e a), by
    intro x
    simp only [LinearMap.sum_apply, LinearMap.smulRight_apply, LinearMap.proj_apply]
    rw [Finset.sum_mul_sum]
    simp only [smul_mul_smul_comm]
    rw [symm_contract h (fun a b => x a * x b) (fun a b => mul_comm _ _), Algebra.algebraMap_eq_smul_one]
    simp only [diagForm, QuadraticMap.weightedSumSquares_apply, smul_eq_mul]⟩

theorem cliffordRep_gen {A : Type*} [Ring A] [Algebra ℝ A] {η : ι → ℝ} {e : ι → A}
    (h : IsClifford η e) (a : ι) : cliffordRep h (gen η a) = e a := by
  rw [cliffordRep, gen, CliffordAlgebra.lift_ι_apply, LinearMap.sum_apply, Finset.sum_eq_single a]
  · simp
  · intro b _ hb; simp [hb]
  · simp

/-- **Equivariance under Mathlib's spin group**, for the gamma matrices of `SplitGamma`. For `k = 7`
the group is `Spin(7,7)`. -/
theorem SplitGamma.shiab_spinGroup {k : ℕ} {s : ℝ} (G : SplitGamma k s)
    (g : CliffordAlgebra (diagForm G.ηR)) (hg : g ∈ spinGroup (diagForm G.ηR)) :
    ∃ K : G.I → G.I → ℝ, IsSpin G.ηR (gen G.ηR) g (star g) K ∧ ∀ ξ b,
      G.shiab (rot₂ K fun a b =>
        cliffordRep G.isClifford g * ξ a b * cliffordRep G.isClifford (star g)) b =
      rot₁ K (fun d =>
        cliffordRep G.isClifford g * G.shiab ξ d * cliffordRep G.isClifford (star g)) b := by
  obtain ⟨K, hK⟩ := isSpin_of_mem_spinGroup G.ηR G.sq g hg
  refine ⟨K, hK, fun ξ b => ?_⟩
  have h := hK.map (cliffordRep G.isClifford)
  simp only [cliffordRep_gen] at h
  exact shiab_spin comm_conjInv anti_conjInv anti_conjInv _ _ _ h ξ b

end GeometricUnity
