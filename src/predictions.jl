# Press-perturbation predictions: net responses adj(-A), absolute feedback T and the
# weighted predictions W = |adj(-A)| / T (Dambacher, Li & Rossignol 2002).

"""
    net_response(sd::SignedDigraph) -> Matrix{BigInt}

The adjoint matrix `N = adj(-A)`, indexed `[response, press]`:

```math
N_{ij} = (-1)^{i+j} \\det M_{ji}(-A),
```

where `M_ji` deletes row `j` and column `i`. Since ``Δx^* = \\operatorname{adj}(-A)\\,u /
\\det(-A)``, `N[i, j]` gives the direction of the response of variable `i` to a positive
press on variable `j` whenever `det(-A) > 0`, which holds for every stable system. It
is also the net number of complementary feedback terms behind that response, each
counted as `±1`. Computed with exact `BigInt` determinants.

# Examples
```jldoctest
julia> net_response(SignedDigraph([-1 -1; 1 0]))
2×2 Matrix{BigInt}:
 0  -1
 1   1
```
"""
function net_response(sd::SignedDigraph)
    n = nv(sd)
    negA = -Int.(sd.A)
    return [(-1)^(i + j) * _bareiss_det(_minor(negA, j, i)) for i in 1:n, j in 1:n]
end

"""
    absolute_feedback(sd::SignedDigraph; method = :auto, threads = true, backend = nothing)
        -> Matrix{BigInt}

The absolute-feedback matrix `T`, indexed `[response, press]` like
[`net_response`](@ref): `T[i, j]` is the total number of complementary feedback terms
behind the response of `i` to a press on `j`, regardless of their signs,

```math
T_{ij} = \\operatorname{per} M_{ji}(|A|).
```

It satisfies `abs(N[i, j]) ≤ T[i, j]`, with equality exactly when all terms have the
same sign. The permanents are computed exactly by MatrixPermanents.jl.

With the default `method = :auto` and no `backend`, all of them come from one call of
`permanent_minors(BigInt, …)`, except for networks with a large sparse block, where
computing each minor separately, with `permanent`'s frontier and tree-decomposition
methods, is estimated to be faster. The result is the same either way. Any other `method`, or a
`backend`, is passed with `threads` to `permanent(BigInt, …)` for each minor.

# Examples
```jldoctest
julia> absolute_feedback(SignedDigraph([-1 -1; 1 0]))
2×2 Matrix{BigInt}:
 0  1
 1  1
```
"""
function absolute_feedback(sd::SignedDigraph; method::Symbol = :auto, threads::Bool = true,
                           backend = nothing)
    U = unsigned_matrix(sd)
    if method === :auto && backend === nothing && _prefer_all_minors(U)
        # D[j, i] deletes row j and column i, so T is its transpose
        return permutedims(permanent_minors(BigInt, U; threads))
    end
    return _separate_minors(U; method, threads, backend)
end

# T with one `permanent` call for each minor.
function _separate_minors(U::AbstractMatrix; kwargs...)
    n = size(U, 1)
    return [permanent(BigInt, _minor(U, j, i); kwargs...) for i in 1:n, j in 1:n]
end

# Whether one `permanent_minors` call is expected to beat n² `permanent` calls. It costs
# about b² 2^b for each fully indecomposable block of b variables, whatever the sparsity,
# while `permanent` exploits sparsity within a block. Up to b = 16 it was faster in every
# network measured. Beyond that, compare it with n² times the planned cost of per(U),
# close to that of each minor. The factor 1/2 is fitted to timings on an Apple silicon
# Mac with 1 and 4 threads (dev/notes/design.md, "Cost").
function _prefer_all_minors(U::AbstractMatrix)
    n = size(U, 1)
    n <= 16 && return true
    p = MatrixPermanents.plan(BigInt, U)
    d = p.decomposition
    # without a perfect matching, permanent_minors calls `permanent` on the nonzero minors only
    d !== nothing && !d.perfect_matching && return true
    sizes = d === nothing ? [n] : d.block_sizes
    maximum(sizes) <= 16 && return true
    maximum(sizes) > 62 && return false           # refused by permanent_minors
    return n^2 * p.cost >= sum(b -> b^2 * 2.0^b, sizes) / 2
end

"""
    weighted_prediction(sd::SignedDigraph; kwargs...) -> Matrix{Rational{BigInt}}

The weighted predictions `W[i, j] = abs(N[i, j]) // T[i, j]` of Dambacher, Li &
Rossignol (2002), with `N` from [`net_response`](@ref) and `T` from
[`absolute_feedback`](@ref), and `0 // 1` where `T[i, j] = 0`. Indexed
`[response, press]`.

`W = 1` means every pathway agrees and the sign of the response is fully determined.
`W = 0` with `T > 0` means positive and negative pathways cancel, so the sign depends
entirely on the unknown interaction strengths. Exact rationals keep values that sit
exactly on a threshold such as `1//2` from being rounded across it. Keyword arguments
are passed to [`absolute_feedback`](@ref).
"""
function weighted_prediction(sd::SignedDigraph; kwargs...)
    N = net_response(sd)
    T = absolute_feedback(sd; kwargs...)
    return _weights(N, T)
end

_weights(N, T) = [iszero(t) ? zero(Rational{BigInt}) : abs(x) // t for (x, t) in zip(N, T)]

"""
    press_response(sd::SignedDigraph, u::AbstractVector{<:Integer}; require_stable = true)
        -> Vector{Int}

The predicted direction (`-1`, `0` or `+1`) of the equilibrium response of every
variable to the press perturbation `u` (for example, `u = [0, 1, 0]` for a positive
press on variable 2): the signs of ``Δx^* = \\operatorname{adj}(-A)\\,u / \\det(-A)``.

These signs are those of the unit-strength system: each nonzero interaction counts as
`±1`. Use [`weighted_prediction`](@ref) to see how far they hold for other strengths.

`det(-A) = 0` throws an `ArgumentError`: the equilibrium response is not unique. A
negative `det(-A)` means the system is unstable. Then `require_stable = true` (the
default) throws an `ArgumentError`, and `require_stable = false` warns and returns the
signs including the factor `sign(det(-A))`.
"""
function press_response(sd::SignedDigraph, u::AbstractVector{<:Integer};
                        require_stable::Bool = true)
    n = nv(sd)
    length(u) == n || throw(DimensionMismatch("u has length $(length(u)), the network has $n variables"))
    d = _bareiss_det(-Int.(sd.A))
    iszero(d) && throw(ArgumentError("det(-A) = 0: the equilibrium response is not unique"))
    if d < 0
        require_stable &&
            throw(ArgumentError("det(-A) = $d < 0: the system is unstable, so press " *
                                "responses are not equilibrium predictions " *
                                "(pass require_stable = false to compute them anyway)"))
        @warn "det(-A) = $d < 0: the system is unstable"
    end
    return Int.(sign.(net_response(sd) * BigInt.(u)) .* sign(d))
end

"""
    prediction_table(sd::SignedDigraph; threshold = 1//2, kwargs...) -> Vector{NamedTuple}

One row for each pair (response `i`, press `j`), with fields

* `response`, `press`: the variable names;
* `net`: `N[i, j]` from [`net_response`](@ref);
* `total`: `T[i, j]` from [`absolute_feedback`](@ref);
* `weight`: `W[i, j]` from [`weighted_prediction`](@ref);
* `outcome`: `:positive` or `:negative` when `W ≥ threshold`, `:ambiguous` when
  `W < threshold` and `T > 0`, and `:none` when `T = 0` (no pathway, so no response).

`threshold` must lie in `(0, 1]`. The default `1/2` is the threshold for sign
determinacy proposed by Dambacher, Li & Rossignol (2003); it indicates a high
probability of the predicted sign, not a guarantee. Other keyword
arguments are passed to [`absolute_feedback`](@ref). Rows are ordered by press, then
by response.
"""
function prediction_table(sd::SignedDigraph; threshold::Real = 1 // 2, kwargs...)
    0 < threshold <= 1 || throw(ArgumentError("threshold must lie in (0, 1], got $threshold"))
    N = net_response(sd)
    T = absolute_feedback(sd; kwargs...)
    W = _weights(N, T)
    n = nv(sd)
    rows = NamedTuple{(:response, :press, :net, :total, :weight, :outcome),
                      Tuple{String, String, BigInt, BigInt, Rational{BigInt}, Symbol}}[]
    for j in 1:n, i in 1:n
        outcome = iszero(T[i, j]) ? :none :
                  W[i, j] >= threshold ? (N[i, j] > 0 ? :positive : :negative) :
                  :ambiguous
        push!(rows, (response = sd.nodes[i], press = sd.nodes[j], net = N[i, j],
                     total = T[i, j], weight = W[i, j], outcome = outcome))
    end
    return rows
end
