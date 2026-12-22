/-
Copyright (c) 2026 Nicholas Hernandez. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: Nicholas Hernandez (with AI assistance)
-/
import GeometricUnity.Dimensions
import GeometricUnity.Signature
import GeometricUnity.Checkerboard
import GeometricUnity.Main
import GeometricUnity.Hodge
import GeometricUnity.SpinGroup

/-!
# Axiom check

The build fails here if a main theorem depends on anything beyond Lean's three standard axioms.
In particular it fails on unfinished proofs. The lists are also printed in the CI log.
-/

open Lean Elab Command in
/-- Print the axioms of a theorem and fail if one is not standard. -/
elab "#check_axioms " ids:ident+ : command => do
  for id in ids do
    let n ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo id
    let axs ← liftCoreM <| collectAxioms n
    for a in axs do
      unless [``propext, ``Classical.choice, ``Quot.sound].contains a do
        throwErrorAt id "{n} depends on the axiom {a}"
    logInfoAt id m!"{n}: {axs.toList}"

namespace GeometricUnity

#check_axioms finrank_symBilin_four finrank_base_prod_fibre finrank_two_forms finrank_thirteen_forms
  sum_forms degrees_gl64 degrees_so64_64
#check_axioms fibre_signature_as_written fibre_signature_flipped total_signature_seven_seven
  total_signature_five_nine total_signature_four_ten total_signature_six_eight
#check_axioms clifford_iso_unitary real_matrices_iso_unitary finrank_unitary
  real_matrices_not_unitary_stable no_bracket_embedding
#check_axioms exists_gamma_seven_seven split_real_iso_unitary finrank_u64_64 adj_prod degree_pattern
#check_axioms no_contraction_trivial_coeff no_contraction_spin_coeff
#check_axioms shiabε_gauge shiab_spin shiab_mem_u shiab_einstein shiab_inner_comm shiab_outer_comm
  shiab_all_anti shiab_ricci_flat pointwise_shiab_exists
#check_axioms hodgeStar_map toTop_rot isSpin_of_mem_spinGroup SplitGamma.shiab_spinGroup

end GeometricUnity

#print axioms GeometricUnity.pointwise_shiab_exists
