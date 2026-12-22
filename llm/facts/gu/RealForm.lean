/-
Copyright (c) 2026 Nicholas Hernandez. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Nicholas Hernandez (with AI assistance)
-/
import Mathlib

/-!
# Is a complexification needed? (Nguyen-Polya, section 3.1, equation (3.1))

The question: is there a natural *real* isomorphism between the real Clifford algebra (which is the
space of all forms, and in the relevant signature is a real matrix algebra) and the unitary Lie
algebra? The text can be read in more than one way, and the answer depends on the reading.

* `realFormEquiv`: as real representations of the spin group, **yes**. The map is
  `x ↦ (skew part of x) + i·(self-adjoint part of x)`. The factors of `i` are the ones in the
  draft's (3.27). No complexification of the unitary Lie algebra is involved.
* `real_matrices_not_unitary_stable`: with the full unitary group acting by conjugation on complex
  matrices, **no**: that action does not even preserve the real matrices.
* `no_bracket_embedding`: as Lie algebras, **no**, already for `2 × 2` matrices.
-/

namespace GeometricUnity

-- Real scalars act on `A` through its own `Algebra ℝ A` instance, not through `ℂ`.
attribute [-instance] Module.complexToReal Algebra.complexToReal

open Matrix

/-- A conjugate-linear anti-involution on a complex algebra: an abstract "adjoint".
For matrices, `X ↦ Xᴴ` gives `u(N)`, and `X ↦ J Xᴴ J` gives `u(p,q)`. -/
structure Adj (A : Type*) [Ring A] [Algebra ℂ A] where
  /-- the underlying map -/
  f : A → A
  add : ∀ x y, f (x + y) = f x + f y
  mul : ∀ x y, f (x * y) = f y * f x
  smul : ∀ (c : ℂ) x, f (c • x) = (starRingEnd ℂ c) • f x
  invol : ∀ x, f (f x) = x

section general

variable {A : Type*} [Ring A] [Algebra ℂ A] [Algebra ℝ A] [IsScalarTower ℝ ℂ A]

theorem real_smul_eq (r : ℝ) (x : A) : r • x = (r : ℂ) • x := by
  rw [← smul_one_smul ℂ r x, Complex.real_smul, mul_one]

theorem real_smul_I (r : ℝ) (x : A) : Complex.I • (r • x) = r • (Complex.I • x) := by
  rw [real_smul_eq r x, real_smul_eq r (Complex.I • x), smul_comm]

namespace Adj

variable (τ : Adj A)

theorem real_smul (r : ℝ) (x : A) : τ.f (r • x) = r • τ.f x := by
  rw [real_smul_eq, real_smul_eq, τ.smul, Complex.conj_ofReal]

theorem map_zero : τ.f 0 = 0 := by
  have h := τ.add 0 0
  rw [add_zero] at h
  exact left_eq_add.mp h

theorem map_neg (x : A) : τ.f (-x) = -τ.f x := by
  have h := τ.add x (-x)
  rw [add_neg_cancel, τ.map_zero] at h
  exact (neg_eq_of_add_eq_zero_right h.symm).symm

theorem map_sub (x y : A) : τ.f (x - y) = τ.f x - τ.f y := by
  rw [sub_eq_add_neg, τ.add, τ.map_neg, ← sub_eq_add_neg]

theorem map_sum {ι : Type*} (s : Finset ι) (g : ι → A) :
    τ.f (∑ i ∈ s, g i) = ∑ i ∈ s, τ.f (g i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [τ.map_zero]
  | insert a s ha ih => rw [Finset.sum_insert ha, Finset.sum_insert ha, τ.add, ih]

/-- The unitary Lie algebra of an adjoint: `{x | x† = -x}`, a real vector space. -/
def u : Submodule ℝ A where
  carrier := {x | τ.f x = -x}
  add_mem' := by
    intro x y hx hy
    change τ.f (x + y) = -(x + y)
    change τ.f x = -x at hx
    change τ.f y = -y at hy
    rw [τ.add, hx, hy, neg_add]
  zero_mem' := by simp [τ.map_zero]
  smul_mem' := by
    intro r x hx
    change τ.f (r • x) = -(r • x)
    change τ.f x = -x at hx
    rw [τ.real_smul, hx, smul_neg]

theorem mem_u {x : A} : x ∈ τ.u ↔ τ.f x = -x := Iff.rfl

end Adj

variable {B : Type*} [Ring B] [Algebra ℝ B]

/-- `B` is a real algebra with anti-involution `σ`, and `A` is its complexification, with the
conjugate-linear extension `τ` of `σ` as adjoint. -/
structure IsRealForm (τ : Adj A) (σ : B →ₗ[ℝ] B) (ρ : B →ₐ[ℝ] A) : Prop where
  anti : ∀ x y, σ (x * y) = σ y * σ x
  invol : ∀ x, σ (σ x) = x
  compat : ∀ x, τ.f (ρ x) = ρ (σ x)
  bij : Function.Bijective fun p : B × B => ρ p.1 + Complex.I • ρ p.2

/-- skew part -/
noncomputable def skewPart (σ : B →ₗ[ℝ] B) : B →ₗ[ℝ] B := (1 / 2 : ℝ) • (LinearMap.id - σ)
/-- self-adjoint part -/
noncomputable def symPart (σ : B →ₗ[ℝ] B) : B →ₗ[ℝ] B := (1 / 2 : ℝ) • (LinearMap.id + σ)

theorem skewPart_apply (σ : B →ₗ[ℝ] B) (x : B) : skewPart σ x = (1 / 2 : ℝ) • (x - σ x) := rfl
theorem symPart_apply (σ : B →ₗ[ℝ] B) (x : B) : symPart σ x = (1 / 2 : ℝ) • (x + σ x) := rfl

theorem skew_add_sym (σ : B →ₗ[ℝ] B) (x : B) : skewPart σ x + symPart σ x = x := by
  rw [skewPart_apply, symPart_apply]; module

variable {τ : Adj A} {σ : B →ₗ[ℝ] B} {ρ : B →ₐ[ℝ] A}

/-- The map `x ↦ (skew part) + i·(self-adjoint part)`. -/
noncomputable def realFormMap (h : IsRealForm τ σ ρ) : B →ₗ[ℝ] τ.u where
  toFun x := ⟨ρ (skewPart σ x) + Complex.I • ρ (symPart σ x), by
    rw [Adj.mem_u, τ.add, τ.smul, h.compat, h.compat, Complex.conj_I]
    have h1 : σ (skewPart σ x) = -skewPart σ x := by
      rw [skewPart_apply, map_smul, _root_.map_sub, h.invol]; module
    have h2 : σ (symPart σ x) = symPart σ x := by
      rw [symPart_apply, map_smul, _root_.map_add, h.invol, add_comm]
    rw [h1, h2, _root_.map_neg, neg_add, neg_smul]⟩
  map_add' x y := by
    apply Subtype.ext
    simp only [_root_.map_add, smul_add, Submodule.coe_add]
    abel
  map_smul' r x := by
    apply Subtype.ext
    simp only [map_smul, RingHom.id_apply, Submodule.coe_smul, smul_add]
    rw [real_smul_I]

theorem realFormMap_coe (h : IsRealForm τ σ ρ) (x : B) :
    (realFormMap h x : A) = ρ (skewPart σ x) + Complex.I • ρ (symPart σ x) := rfl

theorem realFormMap_bijective (h : IsRealForm τ σ ρ) : Function.Bijective (realFormMap h) := by
  constructor
  · rw [injective_iff_map_eq_zero]
    intro x hx
    have hx' : ρ (skewPart σ x) + Complex.I • ρ (symPart σ x) = 0 := by
      rw [← realFormMap_coe h, hx]; rfl
    have h0 : (skewPart σ x, symPart σ x) = ((0 : B), (0 : B)) := by
      apply h.bij.1
      simpa using hx'
    rw [Prod.mk.injEq] at h0
    rw [← skew_add_sym σ x, h0.1, h0.2, add_zero]
  · rintro ⟨y, hy⟩
    obtain ⟨⟨a, b⟩, hab⟩ := h.bij.2 y
    simp only at hab
    rw [Adj.mem_u, ← hab, τ.add, τ.smul, h.compat, h.compat, Complex.conj_I] at hy
    have h0 : (σ a, -σ b) = (-a, -b) := by
      apply h.bij.1
      simp only [_root_.map_neg, smul_neg]
      rw [neg_smul, neg_add] at hy
      exact hy
    rw [Prod.mk.injEq, neg_inj] at h0
    refine ⟨a + b, Subtype.ext ?_⟩
    rw [realFormMap_coe]
    have h1 : skewPart σ (a + b) = a := by
      rw [skewPart_apply, _root_.map_add, h0.1, h0.2]; module
    have h2 : symPart σ (a + b) = b := by
      rw [symPart_apply, _root_.map_add, h0.1, h0.2]; module
    rw [h1, h2]
    exact hab

/-- **The real isomorphism.** A real algebra with anti-involution is isomorphic, as a real vector
space, to the unitary Lie algebra of its complexification. -/
noncomputable def realFormEquiv (h : IsRealForm τ σ ρ) : B ≃ₗ[ℝ] τ.u :=
  LinearEquiv.ofBijective (realFormMap h) (realFormMap_bijective h)

/-- **It is equivariant** under conjugation by every `g` with `σ g * g = 1`. The spin group consists
of such elements. -/
theorem realFormEquiv_equivariant (h : IsRealForm τ σ ρ) (g : B) (x : B) :
    (realFormEquiv h (g * x * σ g) : A) = ρ g * (realFormEquiv h x : A) * ρ (σ g) := by
  change (realFormMap h _ : A) = ρ g * (realFormMap h x : A) * ρ (σ g)
  have hs : σ (g * x * σ g) = g * σ x * σ g := by
    rw [h.anti, h.anti, h.invol, mul_assoc]
  rw [realFormMap_coe, realFormMap_coe, skewPart_apply, symPart_apply, hs, skewPart_apply,
    symPart_apply]
  simp only [map_smul, _root_.map_add, _root_.map_sub, map_mul, mul_add, add_mul, mul_sub, sub_mul,
    mul_smul_comm, smul_mul_assoc]

end general

/-! ### Mathlib's own Clifford algebra and spin group -/

/-- The canonical anti-involution of a real Clifford algebra (the "adjoint" described after (3.27)
in the draft), as a linear map. -/
noncomputable def cliffordConj {V : Type*} [AddCommGroup V] [Module ℝ V] (Q : QuadraticForm ℝ V) :
    CliffordAlgebra Q →ₗ[ℝ] CliffordAlgebra Q :=
  CliffordAlgebra.reverse ∘ₗ CliffordAlgebra.involute.toLinearMap

/-- **Answer for the spin group, any dimension and signature.** If the complex algebra `A` with
adjoint `τ` is the complexification of the real Clifford algebra of `Q`, then the Clifford algebra
is isomorphic, over the reals and compatibly with Mathlib's `spinGroup Q`, to the unitary Lie
algebra `τ.u`. -/
theorem clifford_iso_unitary {V : Type*} [AddCommGroup V] [Module ℝ V] (Q : QuadraticForm ℝ V)
    {A : Type*} [Ring A] [Algebra ℂ A] [Algebra ℝ A] [IsScalarTower ℝ ℂ A] (τ : Adj A)
    (ρ : CliffordAlgebra Q →ₐ[ℝ] A) (h : IsRealForm τ (cliffordConj Q) ρ) :
    ∃ L : CliffordAlgebra Q ≃ₗ[ℝ] τ.u, ∀ g ∈ spinGroup Q, ∀ x,
      star g * g = 1 ∧ (L (g * x * star g) : A) = ρ g * (L x : A) * ρ (star g) :=
  ⟨realFormEquiv h, fun g hg x =>
    ⟨spinGroup.star_mul_self_of_mem hg, realFormEquiv_equivariant h g x⟩⟩

/-! ### The case in the text: real matrices and `u(N)` -/

section matrices

open scoped ComplexOrder

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- Conjugate transpose; its unitary Lie algebra is `u(N)`. -/
def adjCT (n : Type*) [Fintype n] [DecidableEq n] : Adj (Matrix n n ℂ) where
  f X := Xᴴ
  add := conjTranspose_add
  mul := conjTranspose_mul
  smul c X := by rw [conjTranspose_smul]; rfl
  invol := conjTranspose_conjTranspose

/-- Real matrices inside complex matrices. -/
noncomputable def realToComplex (n : Type*) [Fintype n] [DecidableEq n] :
    Matrix n n ℝ →ₐ[ℝ] Matrix n n ℂ := Complex.ofRealAm.mapMatrix

theorem realToComplex_apply (X : Matrix n n ℝ) (i j : n) :
    realToComplex n X i j = (X i j : ℂ) := rfl

theorem complexify_bijective : Function.Bijective
    fun p : Matrix n n ℝ × Matrix n n ℝ =>
      realToComplex n p.1 + Complex.I • realToComplex n p.2 := by
  constructor
  · rintro ⟨a, b⟩ ⟨c, d⟩ h
    have h' : ∀ i j, (a i j : ℂ) + Complex.I * (b i j : ℂ) = (c i j : ℂ) + Complex.I * (d i j : ℂ) :=
      fun i j => congrFun (congrFun h i) j
    refine Prod.ext ?_ ?_
    · ext i j; simpa using congrArg Complex.re (h' i j)
    · ext i j; simpa using congrArg Complex.im (h' i j)
  · intro X
    refine ⟨(X.map Complex.re, X.map Complex.im), ?_⟩
    ext i j
    change ((X i j).re : ℂ) + Complex.I * ((X i j).im : ℂ) = X i j
    rw [mul_comm]
    exact Complex.re_add_im _

/-- Real `N × N` matrices with transpose are a real form of complex matrices with `ᴴ`. -/
theorem isRealForm_matrix (n : Type*) [Fintype n] [DecidableEq n] :
    IsRealForm (adjCT n) (transposeLinearEquiv n n ℝ ℝ).toLinearMap (realToComplex n) where
  anti x y := transpose_mul x y
  invol := transpose_transpose
  compat x := by
    ext i j
    change star ((x j i : ℝ) : ℂ) = ((x j i : ℝ) : ℂ)
    exact Complex.conj_ofReal _
  bij := complexify_bijective

/-- **Real `N × N` matrices are naturally isomorphic to `u(N)` over the reals.**
The isomorphism respects conjugation by all of `O(N)`. For `N = 128` this is the pair of spaces in
Nguyen-Polya section 3.1; `N = 2` is the smallest case. -/
theorem real_matrices_iso_unitary (n : Type*) [Fintype n] [DecidableEq n] :
    ∃ L : Matrix n n ℝ ≃ₗ[ℝ] (adjCT n).u, ∀ g x : Matrix n n ℝ, gᵀ * g = 1 →
      (L (g * x * gᵀ) : Matrix n n ℂ) =
        realToComplex n g * (L x : Matrix n n ℂ) * realToComplex n gᵀ :=
  ⟨realFormEquiv (isRealForm_matrix n), fun g x _ =>
    realFormEquiv_equivariant (isRealForm_matrix n) g x⟩

/-- `u(N)` has real dimension `N²`. -/
theorem finrank_unitary (N : ℕ) : Module.finrank ℝ (adjCT (Fin N)).u = N ^ 2 := by
  rw [← (realFormEquiv (isRealForm_matrix (Fin N))).finrank_eq, Module.finrank_matrix]
  simp [sq]

/-- **The reading with the full unitary group is false.** For `N ≥ 2`, conjugation by `U(N)` does not
preserve the real matrices inside the complex ones, so they are not a sub-representation of `U(N)`
at all (whereas `u(N)` is one). -/
theorem real_matrices_not_unitary_stable [Nontrivial n] :
    ∃ (g : Matrix n n ℂ) (X : Matrix n n ℝ), gᴴ * g = 1 ∧
      ∀ Y : Matrix n n ℝ, g * realToComplex n X * gᴴ ≠ realToComplex n Y := by
  obtain ⟨i, j, hij⟩ := exists_pair_ne n
  refine ⟨diagonal fun k => if k = i then Complex.I else 1, single i j 1, ?_, fun Y hY => ?_⟩
  · rw [diagonal_conjTranspose, diagonal_mul_diagonal, ← diagonal_one]
    congr 1
    funext k
    by_cases hk : k = i <;> simp [hk]
  · have h := congrFun (congrFun hY i) j
    rw [diagonal_conjTranspose, mul_diagonal, diagonal_mul, realToComplex_apply,
      realToComplex_apply] at h
    have h2 := congrArg Complex.im h
    simp [hij.symm] at h2

/-- **The Lie algebra reading is false.** For `N ≥ 2`, no real-linear injective map from real
`N × N` matrices to `u(N)` respects commutators. In particular the two are not isomorphic as Lie
algebras. -/
theorem no_bracket_embedding [Nontrivial n] (L : Matrix n n ℝ →ₗ[ℝ] Matrix n n ℂ)
    (hu : ∀ x, L x ∈ (adjCT n).u) (hL : ∀ x y, L (x * y - y * x) = L x * L y - L y * L x) :
    ¬ Function.Injective L := by
  intro hinj
  obtain ⟨i, j, hij⟩ := exists_pair_ne n
  let H : Matrix n n ℝ := single i i 1 - single j j 1
  let X : Matrix n n ℝ := single i j 1
  have hHX : H * X - X * H = (2 : ℝ) • X := by
    simp only [H, X, sub_mul, mul_sub, single_mul_single_same, single_mul_single_of_ne _ _ _ _ hij.symm,
      mul_one]
    rw [two_smul]; abel
  have h1 : L H * L X - L X * L H = (2 : ℝ) • L X := by rw [← hL, hHX, map_smul]
  have h2 : trace ((L H * L X - L X * L H) * L X) = 0 := by
    rw [sub_mul, trace_sub, trace_mul_cycle (L X) (L H) (L X), Matrix.mul_assoc, Matrix.mul_assoc,
      trace_mul_comm (L X) (L X * L H), Matrix.mul_assoc, trace_mul_comm (L X) (L H * L X),
      Matrix.mul_assoc, sub_self]
  rw [h1, smul_mul_assoc, trace_smul, smul_eq_zero] at h2
  have h3 : trace ((L X)ᴴ * L X) = 0 := by
    have : (L X)ᴴ = -L X := hu X
    rw [this, neg_mul, trace_neg, h2.resolve_left two_ne_zero, neg_zero]
  have h4 : L X = 0 := trace_conjTranspose_mul_self_eq_zero_iff.mp h3
  have h5 : X = 0 := hinj (by rw [h4, map_zero])
  have h6 : X i j = 0 := by rw [h5]; rfl
  simp [X] at h6

end matrices

end GeometricUnity
