# QualitativeLoopAnalysis.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://randsley.github.io/QualitativeLoopAnalysis.jl/dev/)
[![Build Status](https://github.com/randsley/QualitativeLoopAnalysis.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/randsley/QualitativeLoopAnalysis.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

Levins' loop analysis of qualitative interaction networks: what can be predicted about
a food web, a gene-regulatory network or a social–ecological system when only the
**signs** of the interactions are known.

```julia
julia> using QualitativeLoopAnalysis

julia> A = [-1 -1 -1;      # resource: self-limited, eaten by 2 and 3
             1  0 -1;      # herbivore: gains from 1, eaten by 3
             1  1 -1];     # omnivore: gains from 1 and 2, self-limited

julia> sd = SignedDigraph(A; nodes = ["Resource", "Herbivore", "Omnivore"]);

julia> net_response(sd)            # adj(-A): column j = response to a press on j
3×3 Matrix{BigInt}:
 1  -2   1
 0   2  -2
 1   0   1

julia> weighted_prediction(sd)     # |adj(-A)| / T: 1 = determined, 0 = ambiguous
3×3 Matrix{Rational{BigInt}}:
 1  1  1
 0  1  1
 1  0  1
```

`A[i, j]` is the effect of variable `j` on variable `i`, and results are indexed
`[response, press]`.

* **Net responses to press perturbations**: `net_response`, `press_response`.
* **Absolute feedback** (the total number of pathways behind each response, from
  permanents of minors) and **weighted predictions**: `absolute_feedback`,
  `weighted_prediction`, `prediction_table`.
* **Feedback at each level** and its weighted form, with Routh–Hurwitz checks:
  `level_feedback`, `absolute_level_feedback`, `weighted_feedback`, `check_stability`.
* **Exact throughout**: determinants by fraction-free elimination, permanents by
  [MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl), weighted
  values as `Rational{BigInt}`. Sparse and modular networks use MatrixPermanents'
  block decomposition and frontier methods.
* Networks are `SignedDigraph`s, which pair the matrix with a Graphs.jl directed graph.

See the [documentation](https://randsley.github.io/QualitativeLoopAnalysis.jl/dev/).

## Installation

The package is not yet registered, and neither is its dependency MatrixPermanents.jl,
so add both from GitHub, dependency first:

```julia
using Pkg
Pkg.add(url = "https://github.com/randsley/MatrixPermanents.jl")
Pkg.add(url = "https://github.com/randsley/QualitativeLoopAnalysis.jl")
```

## Related software

* [LoopAnalyst](https://cran.r-project.org/package=LoopAnalyst) (R) implements Levins'
  loop analysis, including the adjoint and absolute-feedback matrices and weighted
  predictions. QualitativeLoopAnalysis.jl computes the same quantities in exact
  arithmetic, with structure-aware permanent methods for larger sparse networks.
* [QPress](https://github.com/SWotherspoon/QPress) (R) assesses press perturbations by
  simulation, sampling interaction strengths and keeping the stable systems: a
  complementary approach to the analytic predictions here.
* [PressPurt](https://cran.r-project.org/package=PressPurt) (R and Python) studies the
  indeterminacy of press responses through the sensitivity of each interaction.

## Citing

If you use QualitativeLoopAnalysis.jl in your work, please cite it using the metadata in
[`CITATION.cff`](CITATION.cff).
