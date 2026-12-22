# geometric-unity-lean

Computer-checked mathematics about one ingredient of Eric Weinstein's *Geometric Unity*: the "shiab" operator.

**Lean checks mathematics, not physics.** Nothing here shows that Geometric Unity describes nature, or that it does not. The authors of the papers cited have not seen or endorsed this project.

## The question

Geometric Unity needs an operation that shrinks a curvature the way Einstein's equations do, while respecting a much larger symmetry. The 2021 draft calls it the shiab operator. An earlier response by Timothy Nguyen and Theo Polya argued that it cannot be defined without switching from real to complex numbers in a way that causes trouble later.

We asked: **at a single point of space, can the operator be defined as described?**

## The short answer

**Yes, at a single point, once some choices are made that the draft leaves open.**

- The operator exists with real symmetry group `U(64,64)`. It respects the spin group, and it is not zero. The complexification objection does not block it.
- The draft allows two kinds of bracket and does not say which goes where in its formula. With the right mix, the result is exactly Einstein's tensor. With the ordinary commutator everywhere, the scalar curvature part disappears, and only the Ricci tensor is left.
- The objection is right in other readings. The two spaces it compares are different as Lie algebras, and different once the full unitary group acts on them. And no such operator exists if the symmetry is cut down to the spin group alone.

This does not show that the operator is the one its author intended, since the draft says the original can no longer be located. It says nothing yet about curved space as a whole.

## What is checked

**W** is Weinstein's [April 2021 draft](https://geometricunity.org/). **NP** is [Nguyen and Polya, February 2021](https://files.timothynguyen.org/geometric_unity.pdf), which responds to an earlier video, not to the draft.

| Statement | Status | Source | Lean name |
|---|---|---|---|
| Metrics at a point of a 4-dimensional space form a 10-dimensional family, and 4 + 10 = 14 | Proved | W section 3; NP 2.1 | `finrank_symBilin_four`, `finrank_base_prod_fibre` |
| The trace formula gives the fibre signature (4,6) | False as written: it gives (3,7). True after the sign flip that the draft goes on to make | W (3.8), (3.9) | `fibre_signature_as_written`, `fibre_signature_flipped` |
| The 14-dimensional metric can have signature (7,7) | Proved; it takes two sign choices. The others give (5,9), (4,10) and (6,8) | W section 3.5 | `total_signature_seven_seven` |
| There are 14 real gamma matrices of size 128 with signature (7,7) | Proved | W (3.18) | `exists_gamma_seven_seven` |
| The list of form degrees that need a factor `i` | Proved; the draft's list is correct | W (3.27), footnote 3 | `adj_prod`, `degree_pattern` |
| No natural real isomorphism between the real Clifford algebra and the unitary Lie algebra | **False** if "natural" means compatible with the spin group | NP 3.1 | `clifford_iso_unitary`, `real_matrices_iso_unitary`, `split_real_iso_unitary` |
| The same, with the full unitary group `U(N)` acting by conjugation | **True** for every size from 2 up: real matrices are not even preserved | NP 3.1 | `real_matrices_not_unitary_stable` |
| The same, as Lie algebras, for `u(N)` | **True** for every size from 2 up | NP 3.1 | `no_bracket_embedding` |
| With only the spin group as symmetry, the operator cannot be defined | **True**: any such operator is zero | NP 3.2 | `no_contraction_spin_coeff` |
| Contraction conflicts with gauge symmetry unless an extra field is added | **True**: without it, any such operator is zero | W section 8 | `no_contraction_trivial_coeff` |
| With the extra field `ε`, the operator respects gauge symmetry | Proved | W (8.1), (9.3) | `shiabε_gauge` |
| The operator exists at a point for `u(64,64)`, respects `Spin(7,7)` and is not zero | Proved | W (9.2), (9.3) | `pointwise_shiab_exists`, `SplitGamma.shiab_spinGroup` |
| Rewriting the output as a 13-form keeps the rotation symmetry | Proved | W (9.2), (12.25) | `hodgeStar_map`, `toTop_rot` |
| It gives the Einstein tensor and removes the Weyl part | True for one choice of brackets. With commutators only, it gives Ricci | W (9.3) and the text after it | `shiab_einstein`, `shiab_inner_comm`, `shiab_ricci_flat` |
| How many choices of the invariant element Φ¹ exist | Open | W Definition 8.1 | `Open.InvariantOneForms` |
| A version on a whole 14-dimensional manifold | Not attempted; Mathlib lacks the tools | W section 9 | none |

"Proved" means Lean has checked it, using only its three standard axioms. How a formula from a paper was translated into Lean is still a human judgement; [PLAN.md](PLAN.md) lists the choices made.

## Layout

- `GeometricUnity/`: proved results. The build fails if any proof is incomplete.
- `Open/`: statements that are not proved, written as definitions so that they claim nothing.
- `PLAN.md`: scope, sources, and the choices the texts leave open.

## Building

The project uses Lean 4.37.1 and Mathlib v4.37.1, both pinned.

```
lake exe cache get
lake build
```

Every push is built on GitHub, and a separate step checks which axioms the proofs use.

## Credits and licence

Author: Nicholas Hernandez, with AI assistance. The Lean code and the documentation were written largely by an AI model (Claude). Lean has checked the proofs; the translation from the papers has not been reviewed by an outside expert. Corrections are welcome.

Licence: Apache 2.0, the same as Mathlib.
