/-
Copyright (c) 2026 Nicholas Hernandez. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Nicholas Hernandez (with AI assistance)
-/
import GeometricUnity.Einstein
import GeometricUnity.Gamma
import GeometricUnity.NoGo

/-!
# Main statement: a pointwise shiab operator for `u(64,64)` in signature `(7,7)`

This puts the pieces together for the case the draft uses.
-/

namespace GeometricUnity

-- Real scalars act on `A` through its own `Algebra ℝ A` instance, not through `ℂ`.
attribute [-instance] Module.complexToReal Algebra.complexToReal

variable {k : ℕ}

/-- The signs of the metric as real numbers. -/
def SplitGamma.ηR {s : ℝ} (G : SplitGamma k s) (i : G.I) : ℝ := G.η i

/-- The gamma matrices as complex matrices. -/
noncomputable def SplitGamma.e {s : ℝ} (G : SplitGamma k s) (i : G.I) : Matrix G.S G.S ℂ :=
  realToComplex G.S (G.γ i)

theorem SplitGamma.isClifford {s : ℝ} (G : SplitGamma k s) : IsClifford G.ηR G.e := by
  intro a b
  simp only [SplitGamma.e, SplitGamma.ηR, gg]
  rw [← map_mul, ← map_mul, ← map_add, G.clifford]
  split_ifs with h
  · rw [map_smul, map_one]
  · rw [map_zero, mul_zero, zero_smul]

theorem SplitGamma.sq {s : ℝ} (G : SplitGamma k s) (a : G.I) : G.ηR a * G.ηR a = 1 := by
  rcases G.sign a with h | h <;> simp [SplitGamma.ηR, h]

theorem SplitGamma.card_I {s : ℝ} (G : SplitGamma k s) : Fintype.card G.I = 2 * k := by
  have h := Finset.card_union_of_disjoint (s := Finset.univ.filter fun i => G.η i = 1)
    (t := Finset.univ.filter fun i => G.η i = -1) (by
      rw [Finset.disjoint_filter]; intro i _ h1 h2; rw [h1] at h2; norm_num at h2)
  rw [G.card_pos, G.card_neg, ← Finset.filter_or, Finset.filter_true_of_mem fun i _ => G.sign i,
    Finset.card_univ] at h
  omega

/-- The operator (9.3) for `G`, in the bracket choice that gives the Einstein tensor. -/
noncomputable def SplitGamma.shiab {s : ℝ} (G : SplitGamma k s)
    (ξ : G.I → G.I → Matrix G.S G.S ℂ) (b : G.I) : Matrix G.S G.S ℂ :=
  GeometricUnity.shiab (comm _) (anti _) (anti _) (1 / 2) G.ηR G.e ξ b

/-- **Pointwise existence, 14 dimensions, signature `(7,7)`, spinors of size 128.**
There are gamma matrices for which the operator (9.3), with mixed brackets,

1. sends `u(64,64)`-valued 2-forms to `u(64,64)`-valued forms, with no complexification;
2. commutes with every spin transformation;
3. sends a spin curvature to its Einstein tensor `Ric - ½ R g`;
4. is not zero.

What this does *not* say: that this is the operator the author had in mind (the draft says the
original is lost), that it is unique, or anything about bundles, field equations or physics. -/
theorem pointwise_shiab_exists : ∃ G : SplitGamma 7 (-1),
    Fintype.card G.I = 14 ∧ Fintype.card G.S = 128 ∧
    (∀ ξ, (∀ a b, ξ a b ∈ G.adj.u) → ∀ b, G.shiab ξ b ∈ G.adj.u) ∧
    (∀ u v K, IsSpin G.ηR G.e u v K → ∀ ξ b,
      G.shiab (rot₂ K fun a b => u * ξ a b * v) b = rot₁ K (fun d => u * G.shiab ξ d * v) b) ∧
    (∀ R, IsCurvature R → ∀ b, G.shiab (spinCurv G.e R) b =
      ∑ l, (ricci G.ηR R b l - 1 / 2 * scal G.ηR R * gg G.ηR b l) • G.e l) ∧
    (∃ ξ b, (∀ a b, ξ a b ∈ G.adj.u) ∧ G.shiab ξ b ≠ 0) := by
  obtain ⟨G, hS, -⟩ := exists_gamma_seven_seven
  have hI : Fintype.card G.I = 14 := G.card_I
  have he : ∀ a, G.e a ∈ G.adj.u := G.gamma_mem_u
  refine ⟨G, hI, hS, ?_, ?_, ?_, ?_⟩
  · intro ξ hξ b
    exact shiab_mem_u G.adj (comm_preserves _) (anti_preserves _) (anti_preserves _) _ _ _ he ξ hξ b
  · intro u v K h ξ b
    exact shiab_spin comm_conjInv anti_conjInv anti_conjInv _ _ _ h ξ b
  · intro R hR b
    exact shiab_einstein G.isClifford hR b
  · have hne : Nonempty G.I := Fintype.card_pos_iff.mp (by rw [hI]; norm_num)
    obtain ⟨b⟩ := hne
    refine ⟨spinCurv G.e (constCurv G.ηR), b, ?_, ?_⟩
    · -- `¼ Σ R_abkl e_k e_l` is a combination of commutators because `R` is antisymmetric in `k,l`
      intro a b
      have hswap := (constCurv_isCurvature G.ηR).swap₂ a b
      have h : spinCurv G.e (constCurv G.ηR) a b =
          (1 / 8 : ℝ) • ∑ k, ∑ l, constCurv G.ηR a b k l • comm _ (G.e k) (G.e l) := by
        have h2 : ∑ k, ∑ l, constCurv G.ηR a b k l • (G.e l * G.e k) =
            -∑ k, ∑ l, constCurv G.ηR a b k l • (G.e k * G.e l) := by
          rw [Finset.sum_comm]
          simp only [← Finset.sum_neg_distrib, ← neg_smul]
          exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => by
            rw [hswap l k]
        simp only [comm_apply, smul_sub, Finset.sum_sub_distrib]
        rw [h2, spinCurv]
        module
      rw [h]
      exact G.adj.u.smul_mem _ (G.adj.u.sum_mem fun k _ => G.adj.u.sum_mem fun l _ =>
        G.adj.u.smul_mem _ (comm_preserves _ _ (he k) _ (he l)))
    · -- the Einstein tensor of constant curvature is `(13 - 91) γ_b`
      have hsc : scal G.ηR (constCurv G.ηR) = 182 := by
        have : ∀ a, G.ηR a * ricci G.ηR (constCurv G.ηR) a a = 13 := by
          intro a
          have hg : gg G.ηR a a = G.ηR a := by simp [gg]
          rw [ricci_constCurv G.sq, hI, hg]
          have := G.sq a
          push_cast
          linear_combination 13 * this
        simp only [scal, this, Finset.sum_const, Finset.card_univ, hI, nsmul_eq_mul]
        norm_num
      have hval : G.shiab (spinCurv G.e (constCurv G.ηR)) b = (-78 * G.ηR b) • G.e b := by
        rw [SplitGamma.shiab, shiab_einstein G.isClifford (constCurv_isCurvature _),
          Finset.sum_eq_single b]
        · rw [ricci_constCurv G.sq, hsc, hI]
          simp only [gg, if_true]
          congr 1; push_cast; ring
        · intro l _ hl
          rw [ricci_constCurv G.sq]
          simp [gg, hl.symm]
        · simp
      rw [hval]
      intro h0
      have h1 : G.e b * G.e b = G.ηR b • (1 : Matrix G.S G.S ℂ) := by
        have h2 := G.isClifford b b
        rw [← two_smul ℝ, mul_smul] at h2
        have h3 := smul_right_injective (Matrix G.S G.S ℂ) (two_ne_zero (α := ℝ)) h2
        simpa [gg] using h3
      have h4 : (-78 * G.ηR b) • (G.e b * G.e b) = 0 := by
        rw [← smul_mul_assoc, h0, zero_mul]
      have hNS : Nonempty G.S := Fintype.card_pos_iff.mp (by rw [hS]; norm_num)
      rw [h1, smul_smul, mul_assoc, G.sq, mul_one] at h4
      exact absurd ((smul_eq_zero.mp h4).resolve_left (by norm_num)) one_ne_zero

end GeometricUnity
