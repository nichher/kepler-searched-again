# Plan and scope

**What this can and cannot show.** Lean checks mathematics, not physics. Nothing here shows that Geometric Unity describes nature, or that it does not. The authors of the papers cited here have not seen or endorsed this project.

The aim is narrow: take the "shiab" operator from Geometric Unity, state it precisely at a single point, and find out whether it can be defined as described.

## Sources

- **[W]** Eric Weinstein, *Geometric Unity: Author's Working Draft, v1.0*, 1 April 2021, from [geometricunity.org](https://geometricunity.org/).
- **[NP]** Timothy Nguyen and Theo Polya, *A Response to Geometric Unity*, 23 February 2021, [PDF](https://files.timothynguyen.org/geometric_unity.pdf).

[NP] was written before [W]. It responds to a 2020 video, so it uses positive-definite metrics, `Spin(14)` and `U(128)`, where [W] uses signature `(7,7)`, `Spin(7,7)` and `U(64,64)`. Where the two seem to disagree, the reason may simply be that the setting changed.

A web search in December 2026 turned up no newer version by the author. It did turn up unreviewed preprints by other people that use the name. We looked at two. One, ["Mathematical Rescue"](https://doi.org/10.13140/RG.2.2.17374.34881) (July 2025), calls the operator undefined and proposes a "regularisation" without defining the operator algebraically. The other, first circulated as "Geometric Unity I" and now called ["KT Foundations I"](https://doi.org/10.5281/zenodo.17252988) (May 2026), had "Shiab Uniqueness" in an earlier title, but the operator is not mentioned in the text of the current version that we could read. We did not find the earlier version and have not assessed it. Neither is used here.

## What is precise enough to formalise

| Item | Source | Status here |
|---|---|---|
| Metrics on a 4-dimensional space form a 10-dimensional family; 4 + 10 = 14 | [W] section 3; [NP] 2.1 | proved |
| Signature of the 14-dimensional metric | [W] (3.8), (3.9), section 3.5 | proved for all four sign choices |
| Real `128 × 128` gamma matrices of signature (7,7) | [W] (3.18) | constructed |
| Which degrees of forms need a factor `i` inside `u(64,64)` | [W] (3.27), footnote 3 | proved |
| Is complexification needed to compare forms with the unitary Lie algebra? | [NP] 3.1, (3.1) | depends on the reading; each reading settled |
| Can the gauge group be cut down to the spin group? | [NP] 3.2 | no, not with an equivariant operator; proved |
| The operator (9.3) at one point | [W] (9.2), (9.3) | defined, with the open choices as parameters |

## Choices the texts leave open

[W] describes a family of operators (section 8), gives one candidate (section 9.1), and says in footnote 10 that the operator originally chosen can no longer be located. So there is no single "the" shiab operator to formalise. For the candidate (9.3), these choices remain:

1. **Brackets.** After (8.1), a bracket may be a commutator or `i` times an anticommutator. (9.3) contains three brackets and does not say which is which. We keep all three as parameters. The choice changes the result (see the README).
2. **The invariant elements Φ¹ and Φ².** Definition 8.1 asks only that they be invariant. We use the simplest ones, `Σ eᵃ ⊗ γ_a` and `Σ_{a<b} eᵃ∧eᵇ ⊗ ½[γ_a, γ_b]`. Others exist, such as these multiplied by the Clifford volume element.
3. **Normalisation.** The size of Φ¹ and Φ² and the coefficient `½` go together. With our normalisation, `½` is the right coefficient.
4. **Signs.** We use `γ_a² = +g_aa`. We do not track overall signs from the Hodge star.
5. **Signature.** `(7,7)` needs two sign choices, which [W] says are not forced.

## What is not precise enough, or not attempted

- **Physics claims**: field equations matching known physics, particle content, quantum theory. [NP] sections 3.2 (anomaly) and 3.3 (supersymmetry) make physics arguments that are also outside this project.
- **Uniqueness**: whether some principle, such as the Bianchi identity mentioned in [W] section 8.2, picks out one operator.
- **Bundles**: see below.

## Method for the shiab operator

A 2-form with values in an algebra is written by its components `ξ a b` in an orthonormal frame. The output is written as a 1-form using the draft's own contraction (12.25), then turned into a 13-form with Mathlib's Hodge star. We prove that this last step respects rotations.

The operator is defined for any dimension, signature and algebra. The 14-dimensional case is a special case, not a separate computation, and so is the smallest case, dimension 2.

## Bundles: what Mathlib has (v4.37.1, December 2026)

Present: smooth manifolds, smooth vector bundles, covariant derivatives on vector bundles, torsion, the Levi-Civita connection of a Riemannian (positive-definite) metric, differential forms on normed spaces, Clifford algebras, the spin group as a set of algebra elements, exterior powers and the Hodge star on them.

We did not find: principal bundles, associated bundles, connections on principal bundles, curvature of a connection, spin structures, spinor bundles, or pseudo-Riemannian Levi-Civita connections.

So a global version needs substantial groundwork first. The pointwise equivariance theorem is the algebraic input it would use. Extending the operator to a 14-dimensional manifold also needs a spin structure and a global choice of the field `ε`, neither of which is formalised here.

## Next steps

1. Decide the statement in `Open/`: how many invariant choices of Φ¹ are there?
2. Prove that the form `J` has signature exactly (64,64). At present we prove that it squares to ±1, is symmetric or antisymmetric, and has trace zero, which implies it on paper.
3. Vector-bundle version, once a spin structure can be stated in Mathlib.
