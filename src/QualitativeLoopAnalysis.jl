"""
    QualitativeLoopAnalysis

Levins' loop analysis of qualitative (sign-only) interaction networks.

A network is a signed community matrix `A`, with `A[i, j] ∈ {-1, 0, +1}` the direct
effect of variable `j` on variable `i`, held in a [`SignedDigraph`](@ref) together with
its directed graph (an edge `j → i` for every nonzero `A[i, j]`). From it the package
computes, in exact integer arithmetic:

* the net responses to press perturbations, `adj(-A)` ([`net_response`](@ref),
  [`press_response`](@ref));
* the absolute-feedback matrix of total term counts, from permanents of the minors of
  `|A|` ([`absolute_feedback`](@ref)), computed with MatrixPermanents.jl;
* the weighted predictions `|adj(-A)| / T` and their qualitative reading
  ([`weighted_prediction`](@ref), [`prediction_table`](@ref));
* the feedback at each level and its weighted form ([`level_feedback`](@ref),
  [`weighted_feedback`](@ref), [`check_stability`](@ref)).

References: Puccia & Levins (1985); Dambacher, Li & Rossignol (2002, 2003);
Dambacher, Luh, Li & Rossignol (2003).
"""
module QualitativeLoopAnalysis

using Graphs: Graphs, AbstractGraph, SimpleDiGraph, add_edge!, edges, is_directed, nv,
              src, dst
using LinearAlgebra: LinearAlgebra
using MatrixPermanents: MatrixPermanents, permanent, permanent_minors

export SignedDigraph, community_matrix, unsigned_matrix, node_names
export net_response, press_response, absolute_feedback, weighted_prediction,
       prediction_table
export level_feedback, absolute_level_feedback, weighted_feedback, check_stability

include("exact.jl")
include("types.jl")
include("predictions.jl")
include("feedback.jl")

end
