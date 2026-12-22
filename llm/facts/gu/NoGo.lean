/-
Copyright (c) 2026 Nicholas Hernandez. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Nicholas Hernandez (with AI assistance)
-/
import Mathlib

/-!
# Two no-go statements for equivariant contractions

`-1` is a rotation when the dimension is even. It acts as `+1` on 2-forms and as `-1` on forms of
odd degree. So a linear map from 2-forms to 13-forms, with coefficients on which `-1` acts
trivially, cannot commute with rotations unless it is zero. This covers two situations:

* the gauge group acts on the coefficients independently of rotations (this is the "incompatibility
  of contraction and gauge covariance" that section 8 of the draft starts from);
* the coefficients are the spin Lie algebra `Λ²` itself, instead of the full unitary Lie algebra
  (Nguyen-Polya, end of section 3.2).
-/

namespace GeometricUnity

open TensorProduct

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- `-1` acts on `k`-forms as `(-1)^k`. -/
theorem map_neg_id (k : ℕ) :
    exteriorPower.map k (-LinearMap.id : V →ₗ[ℝ] V) = ((-1 : ℝ) ^ k) • LinearMap.id := by
  apply exteriorPower.linearMap_ext
  refine AlternatingMap.ext fun v => ?_
  simp only [LinearMap.compAlternatingMap_apply, exteriorPower.map_apply_ιMulti,
    LinearMap.smul_apply, LinearMap.id_apply]
  have h : (⇑(-LinearMap.id : V →ₗ[ℝ] V) ∘ v) = fun i => (-1 : ℝ) • v i := by
    funext i; simp
  rw [h]
  have := (exteriorPower.ιMulti ℝ k (M := V)).toMultilinearMap.map_smul_univ (fun _ => (-1 : ℝ)) v
  simpa using this

/-- A rotation of the quadratic space `(V, Q)`: preserves `Q`, determinant one. -/
def IsRotation (Q : QuadraticForm ℝ V) (g : V →ₗ[ℝ] V) : Prop :=
  (∀ v, Q (g v) = Q v) ∧ LinearMap.det g = 1

/-- In even dimension `-1` is a rotation, whatever the signature. -/
theorem neg_id_isRotation (Q : QuadraticForm ℝ V) (h : Even (Module.finrank ℝ V)) :
    IsRotation Q (-LinearMap.id) := by
  refine ⟨fun v => by simp, ?_⟩
  have : (-LinearMap.id : V →ₗ[ℝ] V) = (-1 : ℝ) • LinearMap.id := by simp
  rw [this, LinearMap.det_smul, LinearMap.det_id, mul_one, h.neg_one_pow]

private theorem zero_of_eq_neg {W : Type*} [AddCommMonoid W] [Module ℝ W] {x : W}
    (h : x = (-1 : ℝ) • x) : x = 0 := by
  have h1 : x + (-1 : ℝ) • x = 0 := by
    have h2 : (1 : ℝ) • x + (-1 : ℝ) • x = 0 := by rw [← add_smul, add_neg_cancel, zero_smul]
    rwa [one_smul] at h2
  rw [← h] at h1
  calc x = ((1 / 2 : ℝ) * 2) • x := by norm_num
    _ = (1 / 2 : ℝ) • (x + x) := by rw [mul_smul, two_smul]
    _ = 0 := by rw [h1, smul_zero]

/-- **No contraction without the extra field.** Let rotations act on forms only. In even dimension,
the only linear map from `W`-valued 2-forms to `W'`-valued forms of odd degree `l` that commutes with
all rotations is zero. `W` and `W'` are arbitrary, so this covers `u(64,64)` with `l = 13`. -/
theorem no_contraction_trivial_coeff (Q : QuadraticForm ℝ V) (hV : Even (Module.finrank ℝ V))
    {W W' : Type*} [AddCommGroup W] [Module ℝ W] [AddCommGroup W'] [Module ℝ W']
    {l : ℕ} (hl : Odd l) (T : (⋀[ℝ]^2 V) ⊗[ℝ] W →ₗ[ℝ] (⋀[ℝ]^l V) ⊗[ℝ] W')
    (hT : ∀ g, IsRotation Q g → ∀ x, T ((exteriorPower.map 2 g).rTensor W x) =
      (exteriorPower.map l g).rTensor W' (T x)) : T = 0 := by
  refine LinearMap.ext fun x => ?_
  rw [LinearMap.zero_apply]
  have h := hT _ (neg_id_isRotation Q hV) x
  rw [map_neg_id, map_neg_id, hl.neg_one_pow] at h
  rw [(even_two).neg_one_pow, one_smul, LinearMap.rTensor_id, LinearMap.id_apply,
    LinearMap.rTensor_smul, LinearMap.rTensor_id, LinearMap.smul_apply, LinearMap.id_apply] at h
  exact zero_of_eq_neg h

/-- **No contraction with coefficients in the spin Lie algebra.** The same with `Λ²V` (the adjoint
representation of the spin group) as coefficients, now also rotated. -/
theorem no_contraction_spin_coeff (Q : QuadraticForm ℝ V) (hV : Even (Module.finrank ℝ V))
    {l : ℕ} (hl : Odd l) (T : (⋀[ℝ]^2 V) ⊗[ℝ] (⋀[ℝ]^2 V) →ₗ[ℝ] (⋀[ℝ]^l V) ⊗[ℝ] (⋀[ℝ]^2 V))
    (hT : ∀ g, IsRotation Q g → ∀ x,
      T (TensorProduct.map (exteriorPower.map 2 g) (exteriorPower.map 2 g) x) =
        TensorProduct.map (exteriorPower.map l g) (exteriorPower.map 2 g) (T x)) : T = 0 := by
  refine LinearMap.ext fun x => ?_
  rw [LinearMap.zero_apply]
  have h := hT _ (neg_id_isRotation Q hV) x
  rw [map_neg_id, map_neg_id, hl.neg_one_pow] at h
  rw [(even_two).neg_one_pow, one_smul, TensorProduct.map_id, LinearMap.id_apply,
    TensorProduct.map_smul_left, TensorProduct.map_id, LinearMap.smul_apply,
    LinearMap.id_apply] at h
  exact zero_of_eq_neg h

end GeometricUnity
