# Design note: QualitativeLoopAnalysis.jl

`QualitativeLoopAnalysis.jl` implements Levins' loop analysis of qualitative
(sign-only) interaction networks, built on Graphs.jl and MatrixPermanents.jl. The name
gives the method (loop analysis) and its setting (qualitative), and the word
"Qualitative" keeps it apart from the Julia packages about code loops
(`LoopVectorization`, `LLVMLoopInfo`) and loop integrals in physics (`LoopTools`).
No registered package in General has this name or a close one (checked 2026-12-03).

The package separates two kinds of computation on a signed community matrix:

* **signed algebra**: exact adjugates, determinants and characteristic-polynomial
  coefficients, which give the *net* response to a perturbation and the feedback at
  each level;
* **unsigned counting**: permanents of 0/1 matrices, which count the *total* number of
  terms behind each of those net values.

The ratio of the two is the weighted prediction of Dambacher, Li & Rossignol (2002),
a measure of how reliably the sign of a predicted response holds when the
interaction strengths are unknown.

---

## Mathematical background and conventions

**Community matrix.** For a system of `n` interacting variables, `A` is the `n × n`
signed community matrix with entries in `{-1, 0, +1}`. **Convention: `a_ij` is the
direct effect of variable `j` on variable `i`.** In the graph, a nonzero `a_ij` is
therefore the edge `j → i`. A nonzero diagonal entry `a_ii` is a self-effect, usually
self-damping (`-1`), and appears as a self-loop. Every function in the package uses
this convention; getting it backwards transposes every result.

**Press perturbations.** A sustained ("press") input `u` shifts the equilibrium by

$$\Delta x^* = -A^{-1} u = \frac{\operatorname{adj}(-A)}{\det(-A)}\, u .$$

So the sign of the response of `i` to a press on `j` is the sign of
`adj(-A)[i, j]` **only when `det(-A) > 0`**. That holds for every stable system: the
constant term of the characteristic polynomial of a stable matrix is positive. The
package checks `det(-A)`. If it is zero, the system has no unique equilibrium
response. If it is negative, the system is unstable and the signs flip, so the package
raises an error by default (or returns the signed result with a warning, if asked to).

**Net response matrix `N`.** `N = adj(-A)`, with entries

$$N_{ij} = (-1)^{i+j} \det\bigl(M_{ji}(-A)\bigr),$$

where `M_ji` deletes row `j` and column `i`. `N[i, j]` is the net number of
complementary feedback terms from a press on `j` to the response of `i`.

**Absolute-feedback matrix `T`.** `T[i, j]` counts all those terms regardless of sign:
it is the permanent of the same minor of the unsigned matrix `|A|`,

$$T_{ij} = \operatorname{per}\bigl(M_{ji}(|A|)\bigr).$$

Every term of the expansion of `det(M_ji(-A))` is `±1`, so `|N_ij| ≤ T_ij`, with
equality exactly when all terms have the same sign.

**Weighted prediction `W`.** `W[i, j] = |N[i, j]| / T[i, j]`, a number in `[0, 1]`:

* `W = 1`: every pathway agrees, and the sign of the response is fully determined;
* `W = 0` with `T > 0`: positive and negative pathways cancel exactly, so the sign
  depends entirely on the unknown interaction strengths;
* `T = 0`: there is no pathway, and the response is zero whatever the strengths.

Dambacher, Li & Rossignol (2003, *Ecological Modelling*) proposed `W ≥ 0.5` as the
threshold for sign determinacy in models of any size. This attribution is confirmed
through later papers that cite it, e.g. Fábián (2021, *Community Ecology* 22:441–451,
doi:10.1007/s42974-021-00068-1); the 2003 full text was not available to check
directly.

**Feedback at each level.** Levins' feedback at level `k` is

$$F_k = (-1)^{k+1} \sum_{|S| = k} \det(A_{SS}),$$

the sum over all principal `k × k` submatrices, which are the coefficients of the
characteristic polynomial. These are **determinants**. The matching total number of
terms is the sum of the **permanents** of the same principal submatrices of `|A|`.
The ratio of the two is a weighted feedback, an analogue of `W` for stability
(Dambacher, Luh, Li & Rossignol 2003).

---

## Where MatrixPermanents.jl fits

* **Exact, overflow-safe counts.** `permanent(BigInt, M)` returns the exact number of
  terms. With `permanent(M)` on a `Matrix{Int}`, the result is an `Int`, and an
  `OverflowError` is raised rather than a wrong value returned.
* **Sparse webs.** Community matrices of food webs and regulatory networks are sparse,
  and often modular. MatrixPermanents splits a matrix with zeros into its
  fully indecomposable blocks (the fine Dulmage–Mendelsohn decomposition), which can be
  smaller than the connected components, and `permanent` with `method = :auto` can use
  the `:frontier` method for sparse or banded structure inside a block. Models well
  beyond the reach of a dense `2^n` method therefore stay fast.
* **No cancellation question arises.** Every permanent here is of a 0/1 matrix, so all
  of its terms are nonnegative. The benefit is exactness and speed, not avoiding
  floating-point cancellation.
* **Threads and GPUs.** `threads = true` (the default) applies to the single
  `permanent_minors` call, or to each `permanent` call where the minors are computed
  separately (see "Cost"). GPU backends bring nothing at these sizes. The `backend`
  keyword is passed through only because it costs nothing.

The calls used are `permanent_minors(BigInt, A; threads = true)`, which returns the
permanents of all `n²` minors at once, `permanent(BigInt, M; method = :auto,
threads = true, backend = nothing)` and `MatrixPermanents.plan(BigInt, A)`. The
permanent of the 0 × 0 matrix is 1, so a one-variable model needs no special case.

**Exact determinants.** `LinearAlgebra.det` on a `Matrix{Int}` goes through
floating-point LU (`det([-1 -1 0; 1 0 -1; 0 1 -1])` returns `-2.0::Float64`). The
package instead computes every determinant by fraction-free Bareiss elimination in
`BigInt` (`_bareiss_det`), which is exact and does not depend on how `LinearAlgebra`
handles `BigInt`. The feedback levels come from the characteristic and permanental
polynomials, whose coefficients are recovered exactly from `n + 1` evaluations by
solving a Vandermonde system in `Rational{BigInt}` (`_coefficients_from_values`).

**Cost.** For a nonsingular `-A`, `N` comes from one in-place fraction-free Gauss–Jordan
elimination, in `O(n³)` operations (`_adjugate`). A singular `-A` has no inverse to
scale, so `N` then takes `n²` determinants of size `n − 1`. For `T` there are two routes:

* one `permanent_minors` call, about `b² 2^b` for each fully indecomposable block of `b`
  variables, whatever the sparsity inside the block;
* one `permanent` call for each of the `n²` minors, which can use the `:frontier` and
  `:treewidth` methods inside a block.

With `method = :auto` and no `backend`, `absolute_feedback` takes the first route when
the largest block has at most 16 variables. For larger blocks it compares `n²` times
the cost that `plan` estimates for `per(|A|)` with half of `Σ b² 2^b`; the half is fitted
to timings with 1 and 4 threads. Blocks above 62 variables, which `permanent_minors`
refuses, always take the second route. Any other `method`, or a `backend`, also does.

Times for `absolute_feedback` in ms, before (separate minors) and after, on an Apple
silicon Mac, Julia 1.13.5, MatrixPermanents 0.2.3 (2026-12-30). The "before" column is
for 4 threads; it differs little with 1.

| network | n | route | before | after, 4 threads | after, 1 thread |
|---|---|---|---|---|---|
| density 0.8 | 8 | all minors | 0.29 | 0.011 | 0.011 |
| density 0.8 | 16 | all minors | 34 | 1.1 | 2.9 |
| web, 5 links per variable | 12 | all minors | 1.9 | 0.17 | 0.17 |
| web, 5 links per variable | 16 | all minors | 51 | 1.0 | 2.9 |
| web, 5 links per variable | 20 | all minors | 187 | 23 | 75 |
| web, 3 links per variable | 20 | separate | 13 | 13 | 12 |
| chain | 16 | all minors | 4.2 | 1.0 | 2.9 |
| chain | 20 | separate | 10 | 11 | 10 |
| modules of 5 | 30 | all minors | 29 | 0.25 | 0.25 |

On the chain of 20, `permanent_minors` would have taken 26 ms with 4 threads and 76 ms
with 1, and the gap grows as `2^n`.

---

## Core type

```julia
module QualitativeLoopAnalysis

using Graphs: Graphs, AbstractGraph, SimpleDiGraph, add_edge!, edges, is_directed, nv,
              src, dst
using LinearAlgebra: LinearAlgebra
using MatrixPermanents: MatrixPermanents, permanent, permanent_minors

"""
    SignedDigraph

A qualitative interaction network: a directed graph and the signed community matrix
`A` (entries in `{-1, 0, +1}`), with `A[i, j]` the effect of `j` on `i`, so that
every nonzero `A[i, j]` is the edge `j → i` of `graph`.
"""
struct SignedDigraph{G <: AbstractGraph{Int}}
    graph::G
    A::Matrix{Int8}
    nodes::Vector{String}
end
```

Graphs.jl has no `AbstractDiGraph` type: direction is a trait. The constructors
therefore take any `AbstractGraph{Int}` and check `is_directed(g)`.

Constructors and accessors:

* `SignedDigraph(A::AbstractMatrix{<:Integer}; nodes = string.(1:n))` checks that `A`
  is square with entries in `{-1, 0, 1}`, and builds the `SimpleDiGraph` with an edge
  `j → i` for each nonzero `A[i, j]` (self-loops included).
* `SignedDigraph(g::AbstractGraph, signs::AbstractDict{Tuple{Int,Int},<:Integer};
  nodes = …)` takes a directed graph and a sign for each edge `(src, dst)`, and
  requires `is_directed(g)` and a sign for every edge.
* `community_matrix(sd)` returns `A`, `unsigned_matrix(sd)` returns `abs.(A)`, and
  `node_names(sd)` returns the names of the variables.

Storing `A` as `Matrix{Int8}` reflects that only signs are stored. All counting is
done in `BigInt`.

---

## Public API

### 1. Net responses

* `net_response(sd)` returns `N = adj(-A)` as a `Matrix{BigInt}`, indexed
  `[response, press]`. It is exact in `BigInt`: one fraction-free elimination when `det(-A) ≠ 0`, and a
  separate determinant for each cofactor otherwise.
* `press_response(sd, u::AbstractVector{<:Integer}; require_stable = true)` returns the
  signs of the predicted response to the press vector `u`, as
  `sign.(N * u) .* sign(det(-A))`. It throws an `ArgumentError` if `det(-A) = 0`, and
  also if `det(-A) < 0`, unless `require_stable = false`, which warns instead.
* `check_stability(sd; kwargs...)` returns a named tuple: `det_negA` (`det(-A)`), the
  level-wise feedback `feedback` (`F_1, …, F_n`), its weighted form `weighted`,
  `necessary` (every `F_k < 0`, the Routh–Hurwitz necessary condition for the
  unit-strength system) and `sign_determined` (every weighted feedback equals `-1`, so
  the necessary condition holds for all interaction strengths). It is a
  necessary-condition check for stability, not a proof of it.

### 2. Absolute feedback and weighted predictions

* `absolute_feedback(sd; method = :auto, threads = true, backend = nothing)` returns
  `T` as a `Matrix{BigInt}`, with `T[i, j] = per(minor(|A|, j, i))`. The default
  arguments choose between one `permanent_minors` call and a `permanent` call for each
  minor (see "Cost"); any other `method`, or a `backend`, is passed to `permanent`.
* `weighted_prediction(sd; kwargs...)` returns `W` as a `Matrix{Rational{BigInt}}`,
  with `W[i, j] = |N[i, j]| // T[i, j]`, and `0 // 1` where `T[i, j] = 0`. Rationals
  keep values exactly at a threshold such as `1 // 2` from being rounded across it.
* `prediction_table(sd; threshold = 1 // 2, kwargs...)` gives one row per
  `(response, press)` pair: `N`, `T`, `W`, and a qualitative outcome (other keywords are
  passed to `absolute_feedback`):
  - `:positive` or `:negative` when `W ≥ threshold`;
  - `:ambiguous` when `W < threshold` and `T > 0`;
  - `:none` when `T = 0`.

### 3. Feedback and stability diagnostics

* `level_feedback(sd)` returns the vector `F_1, …, F_n` of Levins' feedback, computed
  from the characteristic-polynomial coefficients of `A` in exact arithmetic.
* `absolute_level_feedback(sd; kwargs...)` returns the total term count at each level,
  the sum of the permanents of the principal `k × k` submatrices of `|A|`: the
  coefficients of the permanental polynomial `per(xI + |A|)`.
* `weighted_feedback(sd; kwargs...)` returns, for each level `k`, `F_k` divided by that
  total term count, as a `Rational{BigInt}` (`0 // 1` for a level with no terms). It
  is a diagnostic of how strongly the feedback at each level depends on the
  interaction strengths.

No function enumerates cycles: cycle enumeration in Graphs.jl takes exponential time,
and the determinant and permanent formulas count the same terms without listing them.

---

## Worked example: omnivory

Variable 1 is a self-limited resource. Variable 2 is a herbivore that eats 1, and
variable 3 an omnivore that eats both 1 and 2. Columns are presses, rows are
responses.

```julia
A = [-1 -1 -1;      # resource: self-limited, eaten by 2 and 3
      1  0 -1;      # herbivore: gains from 1, eaten by 3
      1  1 -1]      # omnivore: gains from 1 and 2, self-limited

sd = SignedDigraph(A; nodes = ["Resource", "Herbivore", "Omnivore"])

N = net_response(sd)          # adj(-A)
T = absolute_feedback(sd)
W = weighted_prediction(sd)
```

Computed with MatrixPermanents.jl and exact `BigInt` determinants. `det(-A) = 2`,
and with all interaction strengths equal to 1, the largest real part of the
eigenvalues is −0.64.

```
N = adj(-A)      T                W
 1  -2   1       1  2  1          1  1  1
 0   2  -2       2  2  2          0  1  1
 1   0   1       1  2  1          1  0  1
```

Two entries are completely ambiguous: `N = 0` while `T = 2`, so one positive and one
negative pathway cancel.

* **Press on the resource (column 1), response of the herbivore.** More resource
  feeds the herbivore directly, but it also feeds the omnivore, which eats the
  herbivore. Which effect wins depends on the interaction strengths.
* **Press on the herbivore (column 2), response of the omnivore.** The structure has
  the same form, and the same ambiguity.

Every other prediction has `W = 1`. This is the classic indeterminacy of omnivory
that the weighted-prediction method was designed to expose.

---

## Design choices

1. **Topology and signs kept together.** The `SimpleDiGraph` gives access to Graphs.jl
   for connectivity, strongly connected components and plotting. The matrix `A` is
   the single source of truth for signs, so the two cannot disagree.
2. **MatrixPermanents keywords passed through.** `absolute_feedback` and
   `weighted_prediction` pass `threads`, any `method` other than `:auto`, and `backend`
   to MatrixPermanents unchanged, so users can force `:frontier` or `threads = false`
   without the package re-implementing anything.
3. **Exact throughout.** Determinants in `BigInt`, permanents in `BigInt`, `W` in
   `Rational{BigInt}`, and conversion to `Float64` only for display or plotting.
4. **Explicit conventions.** The `j → i` edge direction, the `[response, press]`
   indexing and the `det(-A) > 0` requirement are stated in the docstrings they
   concern. The constructors check that graph and matrix agree on edge direction, and
   `press_response` checks `det(-A)`.

---

## Future work

See [`roadmap.md`](roadmap.md).

---

## Related software

No Julia package does loop analysis. In other languages:

* **LoopAnalyst** (R, CRAN) implements Levins' loop analysis: community matrices, the
  adjoint and absolute-feedback matrices, weighted predictions and feedback. It is the
  closest counterpart. QualitativeLoopAnalysis.jl differs in computing every count
  exactly, in `BigInt`, with MatrixPermanents.jl's structure-aware methods, so larger
  and sparser networks stay tractable.
* **QPress** (R) assesses press perturbations by simulation: it samples interaction
  strengths, keeps the stable systems and reports the proportion of sign outcomes.
  That approach is complementary to the analytic weighted predictions here, and could
  be added later as a separate function.
* **PressPurt** (R and Python) studies the indeterminacy of press-perturbation
  responses from a quantitative matrix, through the sensitivity of each entry.

The README and the manual carry a short version of this section, so that users, and registry
reviewers, can see how the package relates to these tools.

---

## References

* J. M. Dambacher, H. W. Li and P. A. Rossignol, *Relevance of community structure in
  assessing indeterminacy of ecological predictions*, Ecology 83 (2002) 1372–1385,
  doi:10.1890/0012-9658(2002)083[1372:ROCSIA]2.0.CO;2.
* J. M. Dambacher, H. W. Li and P. A. Rossignol, *Qualitative predictions in model
  ecosystems*, Ecological Modelling 161 (2003) 79–93,
  doi:10.1016/S0304-3800(02)00295-8.
* J. M. Dambacher, H.-K. Luh, H. W. Li and P. A. Rossignol, *Qualitative stability
  and ambiguity in model ecosystems*, The American Naturalist 161 (2003) 876–888,
  doi:10.1086/367590.
* P. J. Puccia and R. Levins, *Qualitative Modeling of Complex Systems*, Harvard
  University Press (1985).
