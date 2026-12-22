/-
Copyright (c) 2026 Nicholas Hernandez. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Nicholas Hernandez (with AI assistance)
-/
import GeometricUnity.Shiab

/-!
# What the shiab operator does to a Riemann curvature tensor

The draft says after (9.3) that the operator annihilates the Weyl part and keeps the analogues of
the Ricci and scalar curvatures. Here `ξ` is the spin curvature `¼ Σ R_abkl eᵏ eˡ` of an algebraic
curvature tensor `R`. The answer depends on which bracket is used where:

| brackets `β₁, β₂, β₃`            | result                              |
|----------------------------------|-------------------------------------|
| commutator, anti, anti           | Einstein tensor `Ric - ½ R g`       |
| commutator, any, commutator      | Ricci tensor only                   |
| commutator, commutator, anti     | Ricci tensor only                   |
| anti, anti, anti                 | scalar curvature term only          |

The convention is `e_a² = +η_a`. "Anti" is `i` times the anticommutator.
-/

namespace GeometricUnity

-- Real scalars act on `A` through its own `Algebra ℝ A` instance, not through `ℂ`.
attribute [-instance] Module.complexToReal Algebra.complexToReal

variable {ι : Type*} [Fintype ι] [DecidableEq ι]
variable {A : Type*} [Ring A] [Algebra ℂ A] [Algebra ℝ A] [IsScalarTower ℝ ℂ A]

/-- The metric as a matrix. -/
def gg (η : ι → ℝ) (a b : ι) : ℝ := if a = b then η a else 0

/-- Clifford relations `e_a e_b + e_b e_a = 2 g_ab`. -/
def IsClifford (η : ι → ℝ) (e : ι → A) : Prop :=
  ∀ a b, e a * e b + e b * e a = (2 * gg η a b) • (1 : A)

/-- The symmetries of a Riemann curvature tensor at a point. -/
structure IsCurvature (R : ι → ι → ι → ι → ℝ) : Prop where
  swap₁ : ∀ a b k l, R a b k l = -R b a k l
  swap₂ : ∀ a b k l, R a b k l = -R a b l k
  pair : ∀ a b k l, R a b k l = R k l a b
  bianchi : ∀ a b k l, R a b k l + R a k l b + R a l b k = 0

/-- Ricci tensor. -/
def ricci (η : ι → ℝ) (R : ι → ι → ι → ι → ℝ) (b l : ι) : ℝ := ∑ a, η a * R a b a l

/-- Scalar curvature. -/
def scal (η : ι → ℝ) (R : ι → ι → ι → ι → ℝ) : ℝ := ∑ a, η a * ricci η R a a

/-- The curvature acting on spinors. -/
noncomputable def spinCurv (e : ι → A) (R : ι → ι → ι → ι → ℝ) (a b : ι) : A :=
  (1 / 4 : ℝ) • ∑ k, ∑ l, R a b k l • (e k * e l)

section algebra
omit [Algebra ℂ A] [IsScalarTower ℝ ℂ A]

variable {η : ι → ℝ} {e : ι → A} {R : ι → ι → ι → ι → ℝ}

omit [Fintype ι] in
theorem comm_gen (h : IsClifford η e) (a k l : ι) :
    e a * (e k * e l) - e k * e l * e a = (2 * gg η a k) • e l - (2 * gg η a l) • e k := by
  calc _ = (e a * e k + e k * e a) * e l - e k * (e a * e l + e l * e a) := by noncomm_ring
    _ = _ := by rw [h a k, h a l]; simp only [smul_mul_assoc, mul_smul_comm, one_mul, mul_one]

theorem sum_gg_left (f : ι → A) (r : ι → ℝ) (a : ι) :
    ∑ k, (r k * (2 * gg η a k)) • f k = (2 * η a * r a) • f a := by
  rw [Finset.sum_eq_single a]
  · simp only [gg, if_true]; congr 1; ring
  · intro b _ hb; simp [gg, hb.symm]
  · simp

omit [DecidableEq ι] in
theorem cyc3 (f : ι → ι → ι → A) :
    ∑ a, ∑ b, ∑ c, f b c a = ∑ a, ∑ b, ∑ c, f a b c := by
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun b _ => Finset.sum_comm

/-- `Σ_kl r_kl [e_a, e_k e_l]` for antisymmetric `r`. -/
theorem sum_comm_gen (h : IsClifford η e) (r : ι → ι → ℝ) (hr : ∀ k l, r k l = -r l k) (a : ι) :
    ∑ k, ∑ l, r k l • (e a * (e k * e l) - e k * e l * e a) = ∑ l, (4 * η a * r a l) • e l := by
  simp only [comm_gen h, smul_sub, smul_smul, Finset.sum_sub_distrib]
  have h1 : ∑ k, ∑ l, (r k l * (2 * gg η a k)) • e l = ∑ l, (2 * η a * r a l) • e l := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun l _ => sum_gg_left (fun _ => e l) (fun k => r k l) a
  have h2 : ∑ k, ∑ l, (r k l * (2 * gg η a l)) • e k = ∑ l, (2 * η a * r l a) • e l :=
    Finset.sum_congr rfl fun k _ => sum_gg_left (fun _ => e k) (fun l => r k l) a
  rw [h1, h2, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [← sub_smul, hr l a]
  congr 1; ring

/-- Contracting with the commutator gives the Ricci tensor. -/
theorem contract₁_comm (h : IsClifford η e) (hR : IsCurvature R) (b : ι) :
    contract₁ (comm A) e (spinCurv e R) b = ∑ l, ricci η R b l • e l := by
  have h1 : ∀ a, comm A (e a) (spinCurv e R a b) = ∑ l, (η a * R a b a l) • e l := by
    intro a
    rw [spinCurv, map_smul]
    simp only [map_sum, map_smul, comm_apply]
    rw [sum_comm_gen h (R a b) (hR.swap₂ a b) a, Finset.smul_sum]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [smul_smul]; congr 1; ring
  simp only [contract₁, h1]
  rw [Finset.sum_comm]
  simp only [ricci, Finset.sum_smul]

theorem ricci_symm (hR : IsCurvature R) (a k : ι) : ricci η R a k = ricci η R k a :=
  Finset.sum_congr rfl fun b _ => by rw [hR.pair b a b k]

/-- First Bianchi identity in Clifford form: `Σ R_abkl e_b e_k e_l = -2 Σ Ric_ak e_k`. -/
theorem bianchi_clifford (h : IsClifford η e) (hR : IsCurvature R) (a : ι) :
    ∑ b, ∑ k, ∑ l, R a b k l • (e b * (e k * e l)) = (-2 : ℝ) • ∑ k, ricci η R a k • e k := by
  set S : A := ∑ b, ∑ k, ∑ l, R a b k l • (e b * (e k * e l)) with hS
  set P : A := ∑ k, ricci η R a k • e k with hP
  -- the commutator term, in each cyclic position
  have hC : ∑ b, ∑ k, ∑ l, R a b k l • (e b * (e k * e l) - e k * e l * e b) = (-4 : ℝ) • P := by
    simp only [sum_comm_gen h (R a _) (hR.swap₂ a _)]
    rw [Finset.sum_comm, hP, Finset.smul_sum]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [← Finset.sum_smul, smul_smul]
    congr 1
    rw [ricci, Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [hR.swap₁ a b b l]; ring
  have hD : ∑ b, ∑ k, ∑ l, R a b k l • (e l * (e b * e k) - e b * e k * e l) = (2 : ℝ) • P := by
    simp only [comm_gen h, smul_sub, smul_smul, Finset.sum_sub_distrib]
    have t1 : ∑ b, ∑ k, ∑ l, (R a b k l * (2 * gg η l b)) • e k = (2 : ℝ) • P := by
      rw [Finset.sum_comm, hP, Finset.smul_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [smul_smul, ricci, Finset.mul_sum, Finset.sum_smul]
      refine Finset.sum_congr rfl fun b _ => ?_
      have hg : ∀ l, gg η l b = gg η b l := fun l => by
        by_cases hlb : l = b
        · rw [hlb]
        · simp [gg, hlb, Ne.symm hlb]
      simp only [hg]
      rw [sum_gg_left (fun _ => e k) (fun l => R a b k l) b, hR.swap₁ a b k b, hR.swap₂ b a k b]
      congr 1; ring
    have t2 : ∑ b, ∑ k, ∑ l, (R a b k l * (2 * gg η l k)) • e b = 0 := by
      refine Finset.sum_eq_zero fun b _ => Finset.sum_eq_zero fun k _ => ?_
      have hg : ∀ l, gg η l k = gg η k l := fun l => by
        by_cases hlk : l = k
        · rw [hlk]
        · simp [gg, hlk, Ne.symm hlk]
      simp only [hg]
      rw [sum_gg_left (fun _ => e b) (fun l => R a b k l) k]
      have : R a b k k = 0 := by have := hR.swap₂ a b k k; linarith
      rw [this, mul_zero, zero_smul]
    rw [t1, t2, sub_zero]
  have r2 : ∑ b, ∑ k, ∑ l, R a k l b • (e b * (e k * e l)) =
      ∑ b, ∑ k, ∑ l, R a b k l • (e l * (e b * e k)) :=
    cyc3 fun b k l => R a b k l • (e l * (e b * e k))
  have r3 : ∑ b, ∑ k, ∑ l, R a l b k • (e b * (e k * e l)) =
      ∑ b, ∑ k, ∑ l, R a b k l • (e k * e l * e b) := by
    rw [← cyc3 fun b k l => R a b k l • (e k * e l * e b),
      ← cyc3 fun b k l => R a k l b • (e l * e b * e k)]
    simp only [mul_assoc]
  have h0 : S + ∑ b, ∑ k, ∑ l, R a b k l • (e l * (e b * e k)) +
      ∑ b, ∑ k, ∑ l, R a b k l • (e k * e l * e b) = 0 := by
    rw [hS, ← r2, ← r3]
    simp only [← Finset.sum_add_distrib, ← add_smul, hR.bianchi, zero_smul, Finset.sum_const_zero]
  simp only [smul_sub, Finset.sum_sub_distrib] at hC hD
  rw [← hS] at hC
  have hS' : ∑ b, ∑ k, ∑ l, R a b k l • (e b * e k * e l) = S := by
    rw [hS]; simp only [mul_assoc]
  rw [hS'] at hD
  have h3 : (3 : ℝ) • S = (3 : ℝ) • ((-2 : ℝ) • P) := by
    linear_combination (norm := module) h0 + hC - hD
  exact smul_right_injective A (three_ne_zero) h3

/-- A symmetric tensor contracted with `e_a e_k` gives its trace. -/
theorem symm_contract (h : IsClifford η e) (t : ι → ι → ℝ) (ht : ∀ a k, t a k = t k a) :
    ∑ a, ∑ k, t a k • (e a * e k) = (∑ a, η a * t a a) • (1 : A) := by
  have h1 : (2 : ℝ) • ∑ a, ∑ k, t a k • (e a * e k) = (2 : ℝ) • (∑ a, η a * t a a) • (1 : A) := by
    rw [two_smul]
    nth_rewrite 2 [Finset.sum_comm]
    have : ∀ a k, t a k • (e a * e k) + t k a • (e k * e a) = (t a k * (2 * gg η a k)) • (1 : A) := by
      intro a k
      rw [ht k a, ← smul_add, h a k, smul_smul]
    simp only [← Finset.sum_add_distrib, this]
    rw [smul_smul, Finset.mul_sum, Finset.sum_smul]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [sum_gg_left (fun _ => (1 : A)) (fun k => t a k) a]
    congr 1; ring
  exact smul_right_injective A two_ne_zero h1

/-- The full contraction gives the scalar curvature. -/
theorem full_contract (h : IsClifford η e) (hR : IsCurvature R) :
    ∑ a, ∑ b, e a * e b * spinCurv e R a b = (-(scal η R) / 2) • (1 : A) := by
  have h1 : ∀ a, ∑ b, e a * e b * spinCurv e R a b =
      (-1 / 2 : ℝ) • ∑ k, ricci η R a k • (e a * e k) := by
    intro a
    have : ∑ b, e a * e b * spinCurv e R a b =
        (1 / 4 : ℝ) • (e a * ∑ b, ∑ k, ∑ l, R a b k l • (e b * (e k * e l))) := by
      simp only [spinCurv, mul_smul_comm, Finset.mul_sum, Finset.smul_sum, mul_assoc]
    rw [this, bianchi_clifford h hR a, mul_smul_comm, smul_smul, Finset.mul_sum]
    simp only [mul_smul_comm]
    congr 1; norm_num
  simp only [h1]
  rw [← Finset.smul_sum, symm_contract h _ (ricci_symm hR), smul_smul]
  congr 1; rw [scal]; ring

theorem full_contract' (h : IsClifford η e) (hR : IsCurvature R) :
    ∑ a, ∑ b, spinCurv e R a b * (e a * e b) = (-(scal η R) / 2) • (1 : A) := by
  rw [← full_contract h hR]
  simp only [spinCurv, smul_mul_assoc, mul_smul_comm, ← Finset.smul_sum, Finset.sum_mul,
    Finset.mul_sum]
  congr 1
  calc ∑ a, ∑ b, ∑ k, ∑ l, R a b k l • (e k * e l * (e a * e b))
      = ∑ x : ι × ι, ∑ y : ι × ι, R x.1 x.2 y.1 y.2 • (e y.1 * e y.2 * (e x.1 * e x.2)) := by
        simp only [Fintype.sum_prod_type]
    _ = ∑ y : ι × ι, ∑ x : ι × ι, R x.1 x.2 y.1 y.2 • (e y.1 * e y.2 * (e x.1 * e x.2)) :=
        Finset.sum_comm
    _ = ∑ y : ι × ι, ∑ x : ι × ι, R y.1 y.2 x.1 x.2 • (e y.1 * e y.2 * (e x.1 * e x.2)) :=
        Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun x _ => by rw [hR.pair]
    _ = _ := by simp only [Fintype.sum_prod_type]

omit [DecidableEq ι] in
theorem spinCurv_swap (hR : IsCurvature R) (a b : ι) : spinCurv e R a b = -spinCurv e R b a := by
  simp only [spinCurv, hR.swap₁ a b, neg_smul, Finset.sum_neg_distrib, smul_neg]

omit [DecidableEq ι] in
/-- For a 2-form, `½[e_a,e_b]` may be replaced by `e_a e_b` in the contraction. -/
theorem contract₂_eq (β : Bracket A) (ξ : ι → ι → A) (hξ : ∀ a b, ξ a b = -ξ b a) :
    contract₂ β e ξ = (1 / 2 : ℝ) • ∑ a, ∑ b, β (e a * e b) (ξ a b) := by
  have h : ∑ a, ∑ b, β (e b * e a) (ξ a b) = -∑ a, ∑ b, β (e a * e b) (ξ a b) := by
    rw [Finset.sum_comm]
    simp only [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun a _ => by
      rw [hξ a b, map_neg]
  simp only [contract₂, sig, map_smul, map_sub, LinearMap.smul_apply, LinearMap.sub_apply,
    ← Finset.smul_sum, Finset.sum_sub_distrib]
  rw [h]
  module

/-- With a commutator inside, the scalar curvature term vanishes. -/
theorem contract₂_comm (h : IsClifford η e) (hR : IsCurvature R) :
    contract₂ (comm A) e (spinCurv e R) = 0 := by
  rw [contract₂_eq _ _ (spinCurv_swap hR)]
  simp only [comm_apply, Finset.sum_sub_distrib]
  rw [full_contract h hR, full_contract' h hR, sub_self, smul_zero]

end algebra

variable {η : ι → ℝ} {e : ι → A} {R : ι → ι → ι → ι → ℝ}

theorem contract₂_anti (h : IsClifford η e) (hR : IsCurvature R) :
    contract₂ (anti A) e (spinCurv e R) = (-(scal η R) / 2) • (Complex.I • (1 : A)) := by
  rw [contract₂_eq _ _ (spinCurv_swap hR)]
  simp only [anti_apply, ← Finset.smul_sum, Finset.sum_add_distrib]
  rw [full_contract h hR, full_contract' h hR, ← add_smul, real_smul_I, smul_smul]
  congr 1; ring

/-- `i{γ_b, -½R i} = R γ_b`. -/
theorem anti_scalar (r : ℝ) (x : A) : anti A x (r • (Complex.I • (1 : A))) = (-2 * r) • x := by
  rw [map_smul, anti_apply, mul_smul_comm, smul_mul_assoc, mul_one, one_mul, ← smul_add, smul_smul,
    Complex.I_mul_I, neg_one_smul, ← two_smul ℝ x]
  module

omit [Fintype ι] [DecidableEq ι] in
theorem comm_scalar (r : ℝ) (x : A) : comm A x (r • (Complex.I • (1 : A))) = 0 := by
  rw [map_smul, comm_apply, mul_smul_comm, smul_mul_assoc, mul_one, one_mul, sub_self, smul_zero]

/-- With an anticommutator, the "Ricci like" term vanishes (first Bianchi identity). -/
theorem contract₁_anti (h : IsClifford η e) (hR : IsCurvature R) (b : ι) :
    contract₁ (anti A) e (spinCurv e R) b = 0 := by
  have h1 : ∑ a, e a * spinCurv e R a b = (1 / 2 : ℝ) • ∑ k, ricci η R b k • e k := by
    have hflip : ∀ a, e a * spinCurv e R a b =
        (-1 / 4 : ℝ) • ∑ k, ∑ l, R b a k l • (e a * (e k * e l)) := by
      intro a
      have hk : ∀ k, e a * ∑ l, R a b k l • (e k * e l) =
          -∑ l, R b a k l • (e a * (e k * e l)) := by
        intro k
        rw [Finset.mul_sum, ← Finset.sum_neg_distrib]
        exact Finset.sum_congr rfl fun l _ => by rw [mul_smul_comm, hR.swap₁ a b k l, neg_smul]
      rw [spinCurv, mul_smul_comm, Finset.mul_sum]
      simp only [hk, Finset.sum_neg_distrib]
      module
    simp only [hflip]
    rw [← Finset.smul_sum, bianchi_clifford h hR b, smul_smul]
    congr 1; norm_num
  have h2 := contract₁_comm h hR b
  simp only [contract₁, comm_apply, Finset.sum_sub_distrib] at h2
  have h3 : ∑ a, spinCurv e R a b * e a = (-1 / 2 : ℝ) • ∑ k, ricci η R b k • e k := by
    rw [h1] at h2
    linear_combination (norm := module) -h2
  simp only [contract₁, anti_apply, ← Finset.smul_sum, Finset.sum_add_distrib]
  rw [h1, h3]
  have : (1 / 2 : ℝ) • ∑ k, ricci η R b k • e k + (-1 / 2 : ℝ) • ∑ k, ricci η R b k • e k = 0 := by
    module
  rw [this, smul_zero]

/-- **Mixed brackets give the Einstein tensor**, with exactly the draft's coefficient `½`:
`Σ_l (Ric_bl - ½ R g_bl) eˡ`. -/
theorem shiab_einstein (h : IsClifford η e) (hR : IsCurvature R) (b : ι) :
    shiab (comm A) (anti A) (anti A) (1 / 2) η e (spinCurv e R) b =
      ∑ l, (ricci η R b l - 1 / 2 * scal η R * gg η b l) • e l := by
  have hg : ∑ l, (1 / 2 * scal η R * gg η b l) • e l = (1 / 2 * scal η R * η b) • e b := by
    rw [Finset.sum_eq_single b]
    · simp [gg]
    · intro l _ hl; simp [gg, hl.symm]
    · simp
  simp only [sub_smul, Finset.sum_sub_distrib]
  rw [hg, shiab, contract₁_comm h hR, contract₂_anti h hR, anti_scalar]
  module

/-- With a commutator in the inner bracket, only the Ricci tensor is left, whatever the coefficient
and the outer bracket. In particular (9.3) with commutators throughout gives Ricci, not Einstein. -/
theorem shiab_inner_comm (h : IsClifford η e) (hR : IsCurvature R) (β : Bracket A) (c : ℝ) (b : ι) :
    shiab (comm A) β (comm A) c η e (spinCurv e R) b = ∑ l, ricci η R b l • e l := by
  rw [shiab, contract₂_comm h hR, map_zero, smul_zero, sub_zero, contract₁_comm h hR]

/-- With a commutator in the outer bracket the scalar term also drops out. -/
theorem shiab_outer_comm (h : IsClifford η e) (hR : IsCurvature R) (c : ℝ) (b : ι) :
    shiab (comm A) (comm A) (anti A) c η e (spinCurv e R) b = ∑ l, ricci η R b l • e l := by
  rw [shiab, contract₂_anti h hR, comm_scalar, smul_zero, sub_zero, contract₁_comm h hR]

/-- With anticommutators throughout, the Ricci tensor is lost and only the scalar term is left. -/
theorem shiab_all_anti (h : IsClifford η e) (hR : IsCurvature R) (c : ℝ) (b : ι) :
    shiab (anti A) (anti A) (anti A) c η e (spinCurv e R) b = (-c * scal η R * η b) • e b := by
  rw [shiab, contract₁_anti h hR, contract₂_anti h hR, anti_scalar]
  module

/-- **The Weyl part is annihilated**: if the Ricci tensor is zero, so is the result. -/
theorem shiab_ricci_flat (h : IsClifford η e) (hR : IsCurvature R) (h0 : ∀ a b, ricci η R a b = 0)
    (b : ι) : shiab (comm A) (anti A) (anti A) (1 / 2) η e (spinCurv e R) b = 0 := by
  have hs : scal η R = 0 := by simp [scal, h0]
  rw [shiab_einstein h hR]
  simp [h0, hs]

/-! ### The operator is not zero -/

/-- The curvature tensor of a space of constant curvature 1. -/
def constCurv (η : ι → ℝ) (a b k l : ι) : ℝ := gg η a k * gg η b l - gg η a l * gg η b k

omit [Fintype ι] in
theorem gg_symm (η : ι → ℝ) (a b : ι) : gg η a b = gg η b a := by
  by_cases h : a = b
  · rw [h]
  · simp [gg, h, Ne.symm h]

omit [Fintype ι] in
theorem constCurv_isCurvature (η : ι → ℝ) : IsCurvature (constCurv η) where
  swap₁ a b k l := by simp only [constCurv]; ring
  swap₂ a b k l := by simp only [constCurv]; ring
  pair a b k l := by
    simp only [constCurv]
    rw [gg_symm η k a, gg_symm η l b, gg_symm η k b, gg_symm η l a]; ring
  bianchi a b k l := by
    simp only [constCurv]
    rw [gg_symm η k b, gg_symm η l k, gg_symm η l b]; ring

theorem ricci_constCurv (hη : ∀ a, η a * η a = 1) (b l : ι) :
    ricci η (constCurv η) b l = ((Fintype.card ι : ℝ) - 1) * gg η b l := by
  have h1 : ∀ a, η a * constCurv η a b a l = gg η b l - η a * (gg η a l * gg η b a) := by
    intro a
    have : gg η a a = η a := by simp [gg]
    simp only [constCurv, this]
    linear_combination gg η b l * hη a
  have h2 : ∑ a, η a * (gg η a l * gg η b a) = gg η b l := by
    rw [Finset.sum_eq_single b]
    · have : gg η b b = η b := by simp [gg]
      rw [this]; linear_combination gg η b l * hη b
    · intro a _ ha; simp [gg, ha.symm]
    · simp
  simp only [ricci, h1, Finset.sum_sub_distrib, h2, Finset.sum_const, Finset.card_univ,
    nsmul_eq_mul]
  ring

/-- On constant curvature the "Ricci like" term is `(n-1) γ_b`, so it is nonzero for `n ≥ 2`. -/
theorem shiab_constCurv (h : IsClifford η e) (hη : ∀ a, η a * η a = 1) (b : ι) :
    contract₁ (comm A) e (spinCurv e (constCurv η)) b =
      (((Fintype.card ι : ℝ) - 1) * η b) • e b := by
  rw [contract₁_comm h (constCurv_isCurvature η)]
  simp only [ricci_constCurv hη]
  rw [Finset.sum_eq_single b]
  · simp [gg]
  · intro l _ hl; simp [gg, hl.symm]
  · simp

end GeometricUnity
