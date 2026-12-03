# QualitativeLoopAnalysis.jl

Levins' loop analysis of qualitative interaction networks [PucciaLevins1985](@cite):
what can be predicted about a system of interacting variables (species in a food web,
genes in a regulatory network, components of a social–ecological system) when only the
**signs** of the interactions are known.

## Conventions

A network is a signed community matrix `A`, with entries in `{-1, 0, +1}`.

* **`A[i, j]` is the effect of variable `j` on variable `i`.** In the graph, a nonzero
  `A[i, j]` is the edge `j → i`. Diagonal entries are self-effects, usually
  self-damping (`-1`).
* **Results are indexed `[response, press]`.** Column `j` of every matrix describes a
  sustained positive input ("press") to variable `j`.

A press `u` moves the equilibrium by ``Δx^* = \operatorname{adj}(-A)\,u / \det(-A)``.
For a stable system `det(-A) > 0`, so the direction of each response is the sign of the
corresponding entry of `adj(-A)` ([`net_response`](@ref)). Each entry is a net count of
pathways, each counted as `±1`. The **absolute-feedback matrix** `T`
([`absolute_feedback`](@ref)) counts the same pathways regardless of sign, using
permanents computed by MatrixPermanents.jl. The ratio is the **weighted prediction**
``W = |\operatorname{adj}(-A)| / T`` [Dambacher2002](@cite): `1` when every pathway
agrees, `0` when they cancel exactly. Dambacher, Li & Rossignol proposed `W ≥ 1/2` as
the threshold for sign determinacy, in models of any size [Dambacher2003a](@cite); later
applications use it in the same way [Fabian2021](@cite). It is the default
threshold of [`prediction_table`](@ref). It indicates a high probability of the
predicted sign, not a guarantee.

## Example: omnivory

A self-limited resource (1), a herbivore that eats it (2), and an omnivore that eats
both (3):

```@example omnivory
using QualitativeLoopAnalysis

A = [-1 -1 -1;
      1  0 -1;
      1  1 -1]
sd = SignedDigraph(A; nodes = ["Resource", "Herbivore", "Omnivore"])
net_response(sd)
```

```@example omnivory
absolute_feedback(sd)
```

```@example omnivory
weighted_prediction(sd)
```

Two predictions are completely ambiguous (`W = 0`, `T = 2`). A press on the resource
feeds the herbivore directly but also feeds the omnivore that eats it, and which
effect wins depends on the interaction strengths. The same holds for the omnivore's
response to a press on the herbivore.

```@example omnivory
filter(r -> r.outcome == :ambiguous, prediction_table(sd))
```

The feedback at each level, and how strongly each depends on the interaction strengths
[Dambacher2003b](@cite):

```@example omnivory
check_stability(sd)
```

## Exactness

All counts are exact `BigInt`s: determinants by fraction-free elimination
[Bareiss1968](@cite), permanents by MatrixPermanents.jl, and weighted predictions as
`Rational{BigInt}`, so a value lying exactly on a threshold is never rounded across it.
Feedback levels come from the characteristic and permanental polynomials, recovered
exactly from `n + 1` evaluations, without enumerating loops.

## Related software

* [LoopAnalyst](https://cran.r-project.org/package=LoopAnalyst) (R) implements Levins'
  loop analysis, including the adjoint and absolute-feedback matrices and weighted
  predictions.
* [QPress](https://github.com/SWotherspoon/QPress) (R) assesses press perturbations by
  simulation: it samples interaction strengths and keeps the stable systems.
* [PressPurt](https://cran.r-project.org/package=PressPurt) (R and Python) studies the
  indeterminacy of press responses through the sensitivity of each interaction.
