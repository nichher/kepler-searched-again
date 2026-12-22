/-
Copyright (c) 2026 Nicholas Hernandez. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Nicholas Hernandez (with AI assistance)
-/
import GeometricUnity.RealForm

/-!
# Explicit gamma matrices for split signature, and `U(64,64)`

For every `k` we build `2k` real matrices of size `2^k` satisfying the Clifford relations of
signature `(k,k)`, together with a matrix `J` that makes all of them "skew". For `k = 7` this is the
14-dimensional case: `128 × 128` matrices, as in (3.18), and the `J`-unitary Lie algebra is the
`u(64,64)` of (3.27). For `k = 1` it is the smallest case, dimension 2.
-/

namespace GeometricUnity

-- Real scalars act on `A` through its own `Algebra ℝ A` instance, not through `ℂ`.
attribute [-instance] Module.complexToReal Algebra.complexToReal

open Matrix

/-- `2k` real gamma matrices of size `2^k` for signature `(k,k)`, with a form `J` such that
`J γᵀ Jᵀ = s γ` for all of them. -/
structure SplitGamma (k : ℕ) (s : ℝ) where
  /-- indices of the spinor space -/
  S : Type
  /-- indices of the vector space -/
  I : Type
  [fS : Fintype S]
  [dS : DecidableEq S]
  [fI : Fintype I]
  [dI : DecidableEq I]
  /-- signs of the metric -/
  η : I → ℤ
  /-- gamma matrices -/
  γ : I → Matrix S S ℝ
  /-- the form -/
  J : Matrix S S ℝ
  card_S : Fintype.card S = 2 ^ k
  card_pos : (Finset.univ.filter fun i => η i = 1).card = k
  card_neg : (Finset.univ.filter fun i => η i = -1).card = k
  sign : ∀ i, η i = 1 ∨ η i = -1
  clifford : ∀ i j, γ i * γ j + γ j * γ i = if i = j then (2 * (η i : ℝ)) • 1 else 0
  J_orth : J * Jᵀ = 1
  J_symm : Jᵀ = J ∨ Jᵀ = -J
  J_gamma : ∀ i, J * (γ i)ᵀ * Jᵀ = s • γ i
  J_trace : k ≠ 0 → trace J = 0

attribute [instance] SplitGamma.fS SplitGamma.dS SplitGamma.fI SplitGamma.dI

/-- Dimension 0. -/
def SplitGamma.zero (s : ℝ) : SplitGamma 0 s where
  S := Unit
  I := Empty
  η := fun i => i.elim
  γ := fun i => i.elim
  J := 1
  card_S := by simp
  card_pos := by simp
  card_neg := by simp
  sign := fun i => i.elim
  clifford := fun i => i.elim
  J_orth := by simp
  J_symm := by simp
  J_gamma := fun i => i.elim
  J_trace := fun h => (h rfl).elim

/-- From signature `(k,k)` to `(k+1,k+1)`: the matrices double in size and `s` changes sign. -/
def SplitGamma.step {k : ℕ} {s : ℝ} (hs : s * s = 1) (G : SplitGamma k s) :
    SplitGamma (k + 1) (-s) where
  S := G.S ⊕ G.S
  I := G.I ⊕ Bool
  η := Sum.elim G.η fun b => if b then 1 else -1
  γ := Sum.elim (fun i => fromBlocks (G.γ i) 0 0 (-G.γ i))
    fun b => if b then fromBlocks 0 1 1 0 else fromBlocks 0 1 (-1) 0
  J := fromBlocks 0 G.J (-(s • G.J)) 0
  card_S := by rw [Fintype.card_sum, G.card_S, pow_succ]; ring
  card_pos := by
    have h := G.card_pos
    rw [Finset.card_filter] at h ⊢
    rw [Fintype.sum_sum_type]
    simp only [Sum.elim_inl, Sum.elim_inr]
    simp
    convert h using 2
    split_ifs <;> simp [*]
  card_neg := by
    have h := G.card_neg
    rw [Finset.card_filter] at h ⊢
    rw [Fintype.sum_sum_type]
    simp only [Sum.elim_inl, Sum.elim_inr]
    simp
    convert h using 2
    split_ifs <;> simp [*]
  sign := by
    rintro (i | b)
    · exact G.sign i
    · cases b <;> simp
  clifford := by
    rintro (i | b) (j | c)
    · have h := G.clifford i j
      simp only [Sum.elim_inl, fromBlocks_multiply, fromBlocks_add, Matrix.mul_zero,
        Matrix.zero_mul, add_zero, zero_add, neg_mul_neg, h, Sum.inl.injEq]
      split_ifs with hij
      · rw [← fromBlocks_one, fromBlocks_smul, smul_zero]
      · exact fromBlocks_zero
    · cases c <;> simp [fromBlocks_multiply, fromBlocks_add]
    · cases b <;> simp [fromBlocks_multiply, fromBlocks_add]
    · cases b <;> cases c <;>
        simp [fromBlocks_multiply, fromBlocks_add, ← fromBlocks_one, fromBlocks_smul, two_smul,
          neg_add, ← sub_eq_add_neg] <;>
        simp only [fromBlocks_neg, neg_zero, neg_add, sub_eq_add_neg]
  J_orth := by
    rw [fromBlocks_transpose, fromBlocks_multiply]
    simp [G.J_orth, smul_smul, hs, fromBlocks_one]
  J_symm := by
    rcases mul_self_eq_one_iff.mp hs with rfl | rfl <;> rcases G.J_symm with h | h <;>
      simp [fromBlocks_transpose, h, fromBlocks_neg]
  J_gamma := by
    rintro (i | b)
    · have h := G.J_gamma i
      simp only [Sum.elim_inl, fromBlocks_transpose, fromBlocks_multiply, transpose_zero,
        transpose_neg, transpose_smul, Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add,
        Matrix.mul_neg, Matrix.neg_mul, neg_neg, Matrix.smul_mul, Matrix.mul_smul, h, smul_smul,
        neg_smul, fromBlocks_smul, smul_zero, smul_neg, hs, one_smul]
      simp only [fromBlocks_neg, neg_zero, neg_neg]
    · cases b <;>
        simp [fromBlocks_transpose, fromBlocks_multiply, G.J_orth, fromBlocks_smul] <;>
        simp only [fromBlocks_neg, neg_zero, neg_neg]
  J_trace := by
    intro _
    simp [Matrix.trace, Fintype.sum_sum_type]

/-- Such matrices exist for every `k`, with either sign `s`. -/
theorem SplitGamma.nonempty (k : ℕ) : Nonempty (SplitGamma k 1) ∧ Nonempty (SplitGamma k (-1)) := by
  induction k with
  | zero => exact ⟨⟨.zero 1⟩, ⟨.zero (-1)⟩⟩
  | succ k ih =>
    obtain ⟨⟨a⟩, ⟨b⟩⟩ := ih
    refine ⟨⟨?_⟩, ⟨a.step (by norm_num)⟩⟩
    have c := b.step (by norm_num)
    rwa [neg_neg] at c

/-- **The 14-dimensional case**: 14 real `128 × 128` gamma matrices of signature `(7,7)`, all skew
for one form `J`. -/
theorem exists_gamma_seven_seven : ∃ G : SplitGamma 7 (-1),
    Fintype.card G.S = 128 ∧ trace G.J = 0 := by
  obtain ⟨G⟩ := (SplitGamma.nonempty 7).2
  exact ⟨G, by rw [G.card_S]; rfl, G.J_trace (by norm_num)⟩

namespace SplitGamma

variable {k : ℕ} {s : ℝ} (G : SplitGamma k s)

/-- `J² = ±1`, so conjugating twice by `J` does nothing. -/
theorem J_conj_twice (X : Matrix G.S G.S ℝ) : G.J * (G.J * Xᵀ * G.Jᵀ)ᵀ * G.Jᵀ = X := by
  have h1 := G.J_orth
  rw [transpose_mul, transpose_mul, transpose_transpose, transpose_transpose]
  have h2 : G.J * G.J * (G.Jᵀ * G.Jᵀ) = 1 := by
    rw [Matrix.mul_assoc, ← Matrix.mul_assoc G.J G.Jᵀ, h1, Matrix.one_mul, h1]
  rcases G.J_symm with h | h
  · rw [h] at h1 ⊢
    calc G.J * (G.J * (X * G.J)) * G.J = (G.J * G.J) * X * (G.J * G.J) := by noncomm_ring
      _ = X := by rw [h1]; simp
  · rw [h] at h1 ⊢
    have h3 : G.J * G.J = -1 := by rw [← h1]; simp
    calc G.J * (G.J * (X * -G.J)) * -G.J = (G.J * G.J) * X * (G.J * G.J) := by noncomm_ring
      _ = X := by rw [h3]; simp

/-- The real adjoint `X ↦ J Xᵀ Jᵀ`. -/
def realAdj : Matrix G.S G.S ℝ →ₗ[ℝ] Matrix G.S G.S ℝ where
  toFun X := G.J * Xᵀ * G.Jᵀ
  map_add' x y := by rw [transpose_add, Matrix.mul_add, Matrix.add_mul]
  map_smul' r x := by
    rw [transpose_smul, Matrix.mul_smul, Matrix.smul_mul, RingHom.id_apply]

theorem Jt_J : G.Jᵀ * G.J = 1 := mul_eq_one_comm.mp G.J_orth

/-- The complex adjoint `X ↦ J Xᴴ Jᵀ`. With `H = J` or `H = iJ` (whichever is Hermitian) this is
`X ↦ H Xᴴ H⁻¹`, so its unitary Lie algebra is that of the Hermitian form `H`. As `H² = 1` and
`tr H = 0` for `k ≥ 1`, that form has as many plus as minus signs: this is `u(64,64)` for `k = 7`. -/
noncomputable def adj : Adj (Matrix G.S G.S ℂ) where
  f X := realToComplex G.S G.J * Xᴴ * realToComplex G.S G.Jᵀ
  add x y := by rw [conjTranspose_add, Matrix.mul_add, Matrix.add_mul]
  mul x y := by
    have h : realToComplex G.S G.Jᵀ * realToComplex G.S G.J = 1 := by
      rw [← map_mul, G.Jt_J, map_one]
    rw [conjTranspose_mul]
    calc _ = realToComplex G.S G.J * yᴴ * 1 * xᴴ * realToComplex G.S G.Jᵀ := by noncomm_ring
      _ = _ := by rw [← h]; noncomm_ring
  smul c x := by rw [conjTranspose_smul, Matrix.mul_smul, Matrix.smul_mul]; rfl
  invol X := by
    have hct : ∀ Y : Matrix G.S G.S ℝ, (realToComplex G.S Y)ᴴ = realToComplex G.S Yᵀ :=
      (isRealForm_matrix G.S).compat
    rw [conjTranspose_mul, conjTranspose_mul, conjTranspose_conjTranspose, hct, hct,
      transpose_transpose]
    have key : ∀ e : ℝ, e * e = 1 → G.Jᵀ = e • G.J → realToComplex G.S G.J *
        (realToComplex G.S G.J * (X * realToComplex G.S G.Jᵀ)) * realToComplex G.S G.Jᵀ = X := by
      intro e he h
      have hJJ : realToComplex G.S G.J * realToComplex G.S G.J = e • 1 := by
        have h1 := G.J_orth
        rw [h, Matrix.mul_smul] at h1
        rw [← map_mul]
        have h2 : G.J * G.J = e • 1 := by rw [← h1, smul_smul, he, one_smul]
        rw [h2, map_smul, map_one]
      rw [h, map_smul]
      simp only [Matrix.mul_smul, Matrix.smul_mul, smul_smul, he, one_smul]
      calc _ = (realToComplex G.S G.J * realToComplex G.S G.J) * X *
            (realToComplex G.S G.J * realToComplex G.S G.J) := by noncomm_ring
        _ = X := by
          rw [hJJ, Matrix.smul_mul, Matrix.one_mul, Matrix.mul_smul, Matrix.mul_one, smul_smul, he,
            one_smul]
    rcases G.J_symm with h | h
    · exact key 1 (by norm_num) (by rw [one_smul]; exact h)
    · exact key (-1) (by norm_num) (by rw [neg_one_smul]; exact h)

theorem isRealForm : IsRealForm G.adj G.realAdj (realToComplex G.S) where
  anti x y := by
    change G.J * (x * y)ᵀ * G.Jᵀ = G.J * yᵀ * G.Jᵀ * (G.J * xᵀ * G.Jᵀ)
    rw [transpose_mul]
    calc _ = G.J * yᵀ * 1 * xᵀ * G.Jᵀ := by noncomm_ring
      _ = _ := by rw [← G.Jt_J]; noncomm_ring
  invol := G.J_conj_twice
  compat x := by
    change realToComplex G.S G.J * (realToComplex G.S x)ᴴ * realToComplex G.S G.Jᵀ =
      realToComplex G.S (G.J * xᵀ * G.Jᵀ)
    rw [map_mul, map_mul]
    rw [show (realToComplex G.S x)ᴴ = realToComplex G.S xᵀ from (isRealForm_matrix G.S).compat x]
  bij := complexify_bijective

/-- With `s = -1` the gamma matrices themselves lie in the unitary Lie algebra, with no `i`. -/
theorem gamma_mem_u (G : SplitGamma k (-1)) (i : G.I) : realToComplex G.S (G.γ i) ∈ G.adj.u := by
  rw [Adj.mem_u, G.isRealForm.compat]
  change realToComplex G.S (G.J * (G.γ i)ᵀ * G.Jᵀ) = _
  rw [G.J_gamma, neg_one_smul, map_neg]

end SplitGamma

/-- **Split-signature version.** Real `128 × 128` matrices (the real Clifford algebra of signature
`(7,7)`, by (3.18)) are isomorphic over the reals to `u(64,64)`, compatibly with conjugation by every
real `g` with `g† g = 1`; products of two unit vectors, which generate the spin group, are such.
The same holds for every signature `(k,k)`, in particular `k = 1`. -/
theorem split_real_iso_unitary {k : ℕ} (G : SplitGamma k (-1)) :
    ∃ L : Matrix G.S G.S ℝ ≃ₗ[ℝ] G.adj.u, ∀ g x : Matrix G.S G.S ℝ, G.realAdj g * g = 1 →
      (L (g * x * G.realAdj g) : Matrix G.S G.S ℂ) =
        realToComplex G.S g * (L x : Matrix G.S G.S ℂ) * realToComplex G.S (G.realAdj g) :=
  ⟨realFormEquiv G.isRealForm, fun g x _ => realFormEquiv_equivariant G.isRealForm g x⟩

/-- `u(64,64)` has real dimension `2^14`. -/
theorem finrank_u64_64 (G : SplitGamma 7 (-1)) : Module.finrank ℝ G.adj.u = 2 ^ 14 := by
  rw [← (realFormEquiv G.isRealForm).finrank_eq, Module.finrank_matrix, G.card_S]
  simp

end GeometricUnity
