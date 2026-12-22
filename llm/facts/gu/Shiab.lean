/-
Copyright (c) 2026 Nicholas Hernandez. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Nicholas Hernandez (with AI assistance)
-/
import GeometricUnity.RealForm

/-!
# The shiab operator at one point (draft, equations (8.1), (9.2), (9.3), (12.25)-(12.27))

## Set-up

An algebra-valued 2-form is written in an orthonormal frame as `ξ : ι → ι → A`. The draft's target
is `Λ^(n-1)`. We use the draft's own contraction (12.25), `φ ∨ μ = ∗(φ ∧ ∗μ)`, so the output is
written as a 1-form `ι → A`; the Hodge star identifies the two. Overall signs from the star are not
tracked.

`e a` are the Clifford generators with upper index. The invariant elements are
`Φ¹ = Σ eᵃ ⊗ γ_a` and `Φ² = Σ_{a<b} eᵃ∧eᵇ ⊗ ½[γ_a, γ_b]`. That is a choice: the draft says only that
they are invariant, and other invariant elements exist (for example, these multiplied by the
Clifford volume form).

The draft's brackets may be commutators or `i` times anticommutators (after (8.1), and
(12.26)-(12.27)), and it does not say which one is meant where in (9.3). So the operator below takes
the three brackets `β₁ β₂ β₃` as arguments.
-/

namespace GeometricUnity

-- Real scalars act on `A` through its own `Algebra ℝ A` instance, not through `ℂ`.
attribute [-instance] Module.complexToReal Algebra.complexToReal

variable {ι : Type*} [Fintype ι]
variable {A : Type*} [Ring A] [Algebra ℂ A] [Algebra ℝ A] [IsScalarTower ℝ ℂ A]

/-- Real-bilinear products on `A`. -/
abbrev Bracket (A : Type*) [Ring A] [Algebra ℝ A] := A →ₗ[ℝ] A →ₗ[ℝ] A

/-- The commutator (12.26). -/
def comm (A : Type*) [Ring A] [Algebra ℝ A] : Bracket A :=
  LinearMap.mk₂ ℝ (fun x y => x * y - y * x)
    (by intro a b c; noncomm_ring)
    (by intro r a b; rw [smul_mul_assoc, mul_smul_comm, smul_sub])
    (by intro a b c; noncomm_ring)
    (by intro r a b; rw [smul_mul_assoc, mul_smul_comm, smul_sub])

omit [Algebra ℂ A] [IsScalarTower ℝ ℂ A] in
theorem comm_apply (x y : A) : comm A x y = x * y - y * x := rfl

/-- `i` times the anticommutator (12.27). -/
noncomputable def anti (A : Type*) [Ring A] [Algebra ℂ A] [Algebra ℝ A] [IsScalarTower ℝ ℂ A] :
    Bracket A :=
  LinearMap.mk₂ ℝ (fun x y => Complex.I • (x * y + y * x))
    (by intro a b c; rw [← smul_add]; congr 1; noncomm_ring)
    (by intro r a b; rw [smul_mul_assoc, mul_smul_comm, ← smul_add, real_smul_I])
    (by intro a b c; rw [← smul_add]; congr 1; noncomm_ring)
    (by intro r a b; rw [smul_mul_assoc, mul_smul_comm, ← smul_add, real_smul_I])

theorem anti_apply (x y : A) : anti A x y = Complex.I • (x * y + y * x) := rfl

section defs
omit [Algebra ℂ A] [IsScalarTower ℝ ℂ A]

/-- `½[e_a, e_b]`, the coefficients of `Φ²`. -/
noncomputable def sig (e : ι → A) (a b : ι) : A := (1 / 2 : ℝ) • (e a * e b - e b * e a)

/-- "Ricci like" term: contraction of `ξ` with `Φ¹`. -/
def contract₁ (β : Bracket A) (e : ι → A) (ξ : ι → ι → A) (b : ι) : A := ∑ a, β (e a) (ξ a b)

/-- "Ricci scalar like" term: contraction of `ξ` with `Φ²` (the sum over `a < b` is written as half
the sum over all `a, b`). -/
noncomputable def contract₂ (β : Bracket A) (e : ι → A) (ξ : ι → ι → A) : A :=
  (1 / 2 : ℝ) • ∑ a, ∑ b, β (sig e a b) (ξ a b)

/-- **The shiab operator (9.3) at a point**, with brackets `β₁ β₂ β₃` and coefficient `c`
(the draft has `c = 1/2`). `η` is the metric, used to lower the index on `e`. -/
noncomputable def shiab (β₁ β₂ β₃ : Bracket A) (c : ℝ) (η : ι → ℝ) (e : ι → A) (ξ : ι → ι → A)
    (b : ι) : A :=
  contract₁ β₁ e ξ b - c • β₂ (η b • e b) (contract₂ β₃ e ξ)

/-- The version with the extra field `ε`, whose inverse is `δ`: every `Φ` becomes `ε⁻¹ Φ ε`. -/
noncomputable def shiabε (β₁ β₂ β₃ : Bracket A) (c : ℝ) (η : ι → ℝ) (e : ι → A) (ε δ : A)
    (ξ : ι → ι → A) (b : ι) : A :=
  shiab β₁ β₂ β₃ c η (fun a => δ * e a * ε) ξ b

/-- A bracket compatible with conjugation by invertible elements. -/
def ConjInv (β : Bracket A) : Prop :=
  ∀ u v : A, v * u = 1 → ∀ x y, β (u * x * v) (u * y * v) = u * β x y * v

end defs

omit [Algebra ℂ A] [Algebra ℝ A] [IsScalarTower ℝ ℂ A] in
private theorem conj_mul {u v : A} (h : v * u = 1) (x y : A) :
    (u * x * v) * (u * y * v) = u * (x * y) * v := by
  calc _ = u * x * (v * u) * y * v := by noncomm_ring
    _ = _ := by rw [h]; noncomm_ring

omit [Algebra ℂ A] [IsScalarTower ℝ ℂ A] in
theorem comm_conjInv : ConjInv (comm A) := by
  intro u v h x y
  rw [comm_apply, comm_apply, conj_mul h, conj_mul h]; noncomm_ring

theorem anti_conjInv : ConjInv (anti A) := by
  intro u v h x y
  rw [anti_apply, anti_apply, conj_mul h, conj_mul h, mul_smul_comm, smul_mul_assoc]
  congr 1; noncomm_ring

section equivariance
omit [Algebra ℂ A] [IsScalarTower ℝ ℂ A]

omit [Fintype ι] in
theorem sig_conj {u v : A} (h : v * u = 1) (e : ι → A) (a b : ι) :
    sig (fun a => u * e a * v) a b = u * sig e a b * v := by
  simp only [sig]
  rw [conj_mul h, conj_mul h, mul_smul_comm, smul_mul_assoc]
  congr 1; noncomm_ring

/-- Conjugating the generators and the 2-form together conjugates the result. -/
theorem shiab_conj {β₁ β₂ β₃ : Bracket A} (h₁ : ConjInv β₁) (h₂ : ConjInv β₂) (h₃ : ConjInv β₃)
    (c : ℝ) (η : ι → ℝ) (e : ι → A) (ξ : ι → ι → A) {u v : A} (h : v * u = 1) (b : ι) :
    shiab β₁ β₂ β₃ c η (fun a => u * e a * v) (fun a b => u * ξ a b * v) b =
      u * shiab β₁ β₂ β₃ c η e ξ b * v := by
  have c2 : contract₂ β₃ (fun a => u * e a * v) (fun a b => u * ξ a b * v) =
      u * contract₂ β₃ e ξ * v := by
    simp only [contract₂, sig_conj h, h₃ u v h, Finset.mul_sum, Finset.sum_mul, mul_smul_comm,
      smul_mul_assoc]
  have c1 : contract₁ β₁ (fun a => u * e a * v) (fun a b => u * ξ a b * v) b =
      u * contract₁ β₁ e ξ b * v := by
    simp only [contract₁, h₁ u v h, Finset.mul_sum, Finset.sum_mul]
  have c3 : η b • (u * e b * v) = u * (η b • e b) * v := by
    rw [mul_smul_comm, smul_mul_assoc]
  simp only [shiab]
  rw [c1, c2, c3, h₂ u v h, mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc]

/-- **Gauge covariance.** For every invertible gauge element `h` with inverse `k`, replacing
`ε` by `ε h` and `ξ` by `h⁻¹ ξ h` replaces the result by `h⁻¹ (·) h`. This holds for *any* family
`e`; it is the extra field `ε` that does the work. -/
theorem shiabε_gauge {β₁ β₂ β₃ : Bracket A} (h₁ : ConjInv β₁) (h₂ : ConjInv β₂) (h₃ : ConjInv β₃)
    (c : ℝ) (η : ι → ℝ) (e : ι → A) (ε δ h k : A) (hk : h * k = 1) (ξ : ι → ι → A) (b : ι) :
    shiabε β₁ β₂ β₃ c η e (ε * h) (k * δ) (fun a b => k * ξ a b * h) b =
      k * shiabε β₁ β₂ β₃ c η e ε δ ξ b * h := by
  simp only [shiabε]
  rw [← shiab_conj h₁ h₂ h₃ c η _ ξ hk b]
  congr 1
  funext a
  noncomm_ring

/-- Rotation of the form indices by a matrix `K`. -/
def rot₂ (K : ι → ι → ℝ) (ξ : ι → ι → A) (a b : ι) : A := ∑ c, ∑ d, (K a c * K b d) • ξ c d

/-- Rotation of a 1-form. -/
def rot₁ (K : ι → ι → ℝ) (x : ι → A) (b : ι) : A := ∑ d, K b d • x d

/-- Contracting a rotated form is the same as contracting with counter-rotated generators. -/
theorem contract₁_rot (β : Bracket A) (K : ι → ι → ℝ) (e : ι → A) (ξ : ι → ι → A) (b : ι) :
    contract₁ β e (rot₂ K ξ) b = rot₁ K (contract₁ β (fun c => ∑ a, K a c • e a) ξ) b := by
  simp only [contract₁, rot₂, rot₁, map_sum, map_smul, LinearMap.sum_apply, LinearMap.smul_apply,
    Finset.smul_sum, smul_smul]
  calc ∑ a, ∑ c, ∑ d, (K a c * K b d) • β (e a) (ξ c d)
      = ∑ c, ∑ a, ∑ d, (K a c * K b d) • β (e a) (ξ c d) := Finset.sum_comm
    _ = ∑ c, ∑ d, ∑ a, (K a c * K b d) • β (e a) (ξ c d) :=
        Finset.sum_congr rfl fun c _ => Finset.sum_comm
    _ = ∑ d, ∑ c, ∑ a, (K a c * K b d) • β (e a) (ξ c d) := Finset.sum_comm
    _ = _ := by simp only [mul_comm]

theorem sig_rot (K : ι → ι → ℝ) (e : ι → A) (c d : ι) :
    sig (fun c => ∑ a, K a c • e a) c d = ∑ a, ∑ b, (K a c * K b d) • sig e a b := by
  have h1 : (∑ a, K a c • e a) * (∑ b, K b d • e b) = ∑ a, ∑ b, (K a c * K b d) • (e a * e b) := by
    rw [Finset.sum_mul_sum]
    simp only [smul_mul_smul_comm]
  have h2 : (∑ b, K b d • e b) * (∑ a, K a c • e a) = ∑ a, ∑ b, (K a c * K b d) • (e b * e a) := by
    rw [Finset.sum_mul_sum, Finset.sum_comm]
    simp only [smul_mul_smul_comm]
    exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by rw [mul_comm]
  simp only [sig]
  rw [h1, h2]
  simp only [← Finset.sum_sub_distrib, ← smul_sub, Finset.smul_sum]
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => smul_comm _ _ _

theorem contract₂_rot (β : Bracket A) (K : ι → ι → ℝ) (e : ι → A) (ξ : ι → ι → A) :
    contract₂ β e (rot₂ K ξ) = contract₂ β (fun c => ∑ a, K a c • e a) ξ := by
  simp only [contract₂, sig_rot, rot₂, map_sum, map_smul, LinearMap.sum_apply,
    LinearMap.smul_apply]
  congr 1
  calc ∑ a, ∑ b, ∑ c, ∑ d, (K a c * K b d) • β (sig e a b) (ξ c d)
      = ∑ a, ∑ c, ∑ b, ∑ d, (K a c * K b d) • β (sig e a b) (ξ c d) :=
        Finset.sum_congr rfl fun a _ => Finset.sum_comm
    _ = ∑ c, ∑ a, ∑ b, ∑ d, (K a c * K b d) • β (sig e a b) (ξ c d) := Finset.sum_comm
    _ = ∑ c, ∑ a, ∑ d, ∑ b, (K a c * K b d) • β (sig e a b) (ξ c d) :=
        Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun a _ => Finset.sum_comm
    _ = ∑ c, ∑ d, ∑ a, ∑ b, (K a c * K b d) • β (sig e a b) (ξ c d) :=
        Finset.sum_congr rfl fun c _ => Finset.sum_comm

variable [DecidableEq ι]

/-- `(u, v, K)` is a spin transformation: `u` is invertible with inverse `v`, conjugation by `u`
rotates the generators by `K`, and `K` preserves the metric. -/
structure IsSpin (η : ι → ℝ) (e : ι → A) (u v : A) (K : ι → ι → ℝ) : Prop where
  inv : v * u = 1
  rot : ∀ c, u * e c * v = ∑ a, K a c • e a
  metric : ∀ a b, ∑ d, K a d * η d * K b d = if a = b then η a else 0

/-- **Spin equivariance.** Rotating the form indices of `ξ` by `K` and conjugating its values by `u`
does the same to the output. This is the equivariance needed to pass to bundles associated with a
spin structure. It holds for every signature, every dimension and each choice of brackets. -/
theorem shiab_spin {β₁ β₂ β₃ : Bracket A} (h₁ : ConjInv β₁) (h₂ : ConjInv β₂) (h₃ : ConjInv β₃)
    (c : ℝ) (η : ι → ℝ) (e : ι → A) {u v : A} {K : ι → ι → ℝ} (h : IsSpin η e u v K)
    (ξ : ι → ι → A) (b : ι) :
    shiab β₁ β₂ β₃ c η e (rot₂ K fun a b => u * ξ a b * v) b =
      rot₁ K (fun d => u * shiab β₁ β₂ β₃ c η e ξ d * v) b := by
  have hlow : η b • e b = ∑ d, K b d • (η d • (u * e d * v)) := by
    simp only [h.rot, Finset.smul_sum, smul_smul]
    rw [Finset.sum_comm]
    simp only [← Finset.sum_smul]
    have : ∀ a, ∑ d, K b d * (η d * K a d) = if b = a then η b else 0 := fun a => by
      rw [← h.metric b a]; exact Finset.sum_congr rfl fun d _ => by ring
    simp only [this, ite_smul, zero_smul, Finset.sum_ite_eq, Finset.mem_univ, if_true]
  have hconj : ∀ d, u * shiab β₁ β₂ β₃ c η e ξ d * v =
      shiab β₁ β₂ β₃ c η (fun a => u * e a * v) (fun a b => u * ξ a b * v) d := fun d =>
    (shiab_conj h₁ h₂ h₃ c η e ξ h.inv d).symm
  have he : (fun a => u * e a * v) = fun c => ∑ a, K a c • e a := funext h.rot
  simp only [hconj]
  simp only [shiab, contract₁_rot, contract₂_rot, rot₁, smul_sub, Finset.sum_sub_distrib]
  rw [← he, hlow]
  congr 1
  simp only [map_sum, map_smul, LinearMap.sum_apply, LinearMap.smul_apply, Finset.smul_sum]
  exact Finset.sum_congr rfl fun d _ => smul_comm _ _ _

end equivariance

/-! ### The operator is real: it maps `u`-valued forms to `u`-valued forms -/

/-- A bracket under which the unitary Lie algebra is closed. -/
def PreservesU (τ : Adj A) (β : Bracket A) : Prop := ∀ x ∈ τ.u, ∀ y ∈ τ.u, β x y ∈ τ.u

theorem comm_preserves (τ : Adj A) : PreservesU τ (comm A) := by
  intro x hx y hy
  rw [Adj.mem_u] at *
  rw [comm_apply, τ.map_sub, τ.mul, τ.mul, hx, hy]; noncomm_ring

theorem anti_preserves (τ : Adj A) : PreservesU τ (anti A) := by
  intro x hx y hy
  rw [Adj.mem_u] at *
  rw [anti_apply, τ.smul, τ.add, τ.mul, τ.mul, hx, hy, Complex.conj_I, neg_smul]
  congr 2; noncomm_ring

/-- **No complexification needed.** If the generators and the values of `ξ` lie in the real Lie
algebra `τ.u` (for example `u(64,64)`), so do the values of the shiab operator. -/
theorem shiab_mem_u (τ : Adj A) {β₁ β₂ β₃ : Bracket A} (h₁ : PreservesU τ β₁)
    (h₂ : PreservesU τ β₂) (h₃ : PreservesU τ β₃) (c : ℝ) (η : ι → ℝ) (e : ι → A)
    (he : ∀ a, e a ∈ τ.u) (ξ : ι → ι → A) (hξ : ∀ a b, ξ a b ∈ τ.u) (b : ι) :
    shiab β₁ β₂ β₃ c η e ξ b ∈ τ.u := by
  have hs : ∀ a b, sig e a b ∈ τ.u := fun a b =>
    τ.u.smul_mem _ (comm_preserves τ _ (he a) _ (he b))
  refine τ.u.sub_mem (τ.u.sum_mem fun a _ => h₁ _ (he a) _ (hξ a b)) (τ.u.smul_mem _ ?_)
  refine h₂ _ (τ.u.smul_mem _ (he b)) _ (τ.u.smul_mem _ ?_)
  exact τ.u.sum_mem fun a _ => τ.u.sum_mem fun b _ => h₃ _ (hs a b) _ (hξ a b)

end GeometricUnity
