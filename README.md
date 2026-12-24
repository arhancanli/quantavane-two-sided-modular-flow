# Modular flow on one side and on both sides of a horizon

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
Outside a horizon the vacuum is a thermal state: the flow of the boost is the modular flow of the state. Take a flow that only looks like a boost near the edge of a region.

1. Is it the modular flow of some state of the algebra of the region?
2. Is there **one** vector whose modular flow is the given flow on both sides of the edge?

Jensen, Sorce and Speranza ([arXiv:2306.01837](https://arxiv.org/abs/2306.01837)) use such flows for subregions in quantum gravity. Question 2 is their equation (2.6). It also asks whether a static spacetime with a bifurcate Killing horizon has a Hartle–Hawking state if its two wedges are different.

## Results
Free scalar field, spacetime dimension 3 or 4, a slice with vanishing second fundamental form, lapse N, spatial operator A, n = D − 1.

- **One side.** If the lapse agrees with that of a boost to a fixed finite order at the edge (for D = 4 the edge must also satisfy a condition), the flow is the modular flow of a weight. It is the modular flow of a normal state exactly if the lowest eigenvalue of the energy form is positive, for example for every mass m > 0 with the minimal stress tensor.
- **Both sides.** Let the lowest eigenvalue be positive on both sides. One vector exists if and only if the two-sided generator has an eigenvector. It exists if a reflection exchanges the two sides.
- **The obstruction.** If two lapses N₀, N₁ that differ in a compact part of the region both have such a vector, with the same flow outside, then Tr(exp(−τA₁) − exp(−τA₀)) = 0 for every τ > 0. In particular ∫(N₁⁻ⁿ − N₀⁻ⁿ) dv = 0. So of the lapses N₀ + sη with η ≥ 0 at most one has such a vector.
- **Example.** Raise the lapse in a compact part of one static patch of dS₃ or dS₄. The result is a spacetime with one static bifurcate horizon and one surface gravity, without wedge reflection. Each wedge has its thermal state, but a massive field has no Hadamard state, quasi-free or not, that is invariant under the Killing flow.

## Why it is true
A vector for a system and its complement gives two density matrices with the same eigenvalues. Raising the lapse on one side lowers the local temperature there and changes the eigenvalues; if nothing changes on the other side, no vector is left. For a field the list of eigenvalues is infinite, but its change is finite: it is the relative trace above.

## What is known, and credit
- **Kay and Lupo** ([arXiv:1502.06582](https://arxiv.org/abs/1502.06582)) conjectured that Kruskal spacetime with a box in one wedge has no isometry-invariant Hadamard state, and proved a statement of this kind for a massless field in 1+1 dimensions with one accelerated mirror.
- **Caminiti, Capeccia, Ciambelli and Myers** ([arXiv:2502.02633](https://arxiv.org/abs/2502.02633)): in two-dimensional conformal field theory a flow on both sides comes from one vector if two regularised integrals of the inverse flow vanish, eq. (2.8), the purity condition. Our volume condition is its counterpart in dimension 3 and 4. It is necessary; we do not know whether the full trace identity is sufficient.
- **With a reflection**, for Killing flows: Kay (1985), Sanders ([arXiv:1310.5537](https://arxiv.org/abs/1310.5537), Theorem 3.5), Gérard ([arXiv:1608.06739](https://arxiv.org/abs/1608.06739)). Uniqueness of invariant states, and spacetimes without any: Kay and Wald (1991), who also note that an analytic spacetime of this kind always has the reflection. Our example is not analytic.
- **Speranza** ([arXiv:2504.07630](https://arxiv.org/abs/2504.07630)) states the conjecture for one side with a weight in place of a state; this is the form proved here for free fields.
- Up to any small error a vector always exists: Connes and Størmer (1978) and Longo, van Luijk, Stottmeister and Wilming ([arXiv:2612.30990](https://arxiv.org/abs/2612.30990)).
- That only modular flows give a crossed product with a trace: Jensen, Raju and Speranza ([arXiv:2412.21185](https://arxiv.org/abs/2412.21185), Theorem 1).
- What was searched, and the gaps of the search, are stated in Section 1.5 of the paper.

Related papers of this project: [quantavane-modular-flow-edge](https://github.com/arhancanli/quantavane-modular-flow-edge) shows when such a flow acts at all (the edge must be umbilic for D ≥ 4). [quantavane-graviton-flow](https://github.com/arhancanli/quantavane-graviton-flow) is about gravitons.

## What it does not say
- Nothing about interacting fields, gravitons, the gravitational constraints or generalised entropy.
- For the paper of Jensen, Sorce and Speranza: the one-sided form of their conjecture, which is the input they name for the type II algebra, **holds** in the static patch for every lapse considered here. Only the operator equation with one vector for both sides does not, if the other side is left as it is. The vector field on the other side is auxiliary in their construction.
- The trace condition is necessary; it is not shown to be sufficient.
- Section 2 of the paper lists the limits.

## Programs
The proofs do not depend on them. Python 3.9 or newer with numpy and scipy. Each ends with one line `RESULT ALL CHECKS PASSED`; each contains controls that must fail.

| Program | What it tests |
|---|---|
| `programs/check_trace.py` | the relative trace for dS₃ and dS₄ by a sum over angular momenta: volume law, sign, a closed formula; floating point |
| `programs/check_algebra.py` | the formulas of the main estimate, the algebra of the trace lemma (exact), the formula for the intertwiner |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content. Corrections are welcome: arhan@quantavane.com.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
