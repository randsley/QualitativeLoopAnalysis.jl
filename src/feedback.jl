# Levins' feedback at each level, its total term counts and the weighted feedback
# (Puccia & Levins 1985; Dambacher, Luh, Li & Rossignol 2003).

"""
    level_feedback(sd::SignedDigraph) -> Vector{BigInt}

Levins' feedback `F_1, …, F_n` of the unit-strength system,

```math
F_k = (-1)^{k+1} \\sum_{|S| = k} \\det A_{SS},
```

the sum over all principal `k × k` submatrices. Each term of `F_k` is the product of a
set of disjoint loops covering `k` variables, counted as `±1`. Equivalently,
`det(xI - A) = x^n - F_1 x^(n-1) - … - F_n`, so `F_k = -c_k` for the coefficients `c_k`
of the characteristic polynomial. They are recovered exactly from `n + 1` integer
determinants, without enumerating loops.

# Examples
```jldoctest
julia> level_feedback(SignedDigraph([-1 -1; 1 0]))
2-element Vector{BigInt}:
 -1
 -1
```
"""
function level_feedback(sd::SignedDigraph)
    n = nv(sd)
    A = Int.(sd.A)
    c = _coefficients_from_values(n) do x
        _bareiss_det(x * LinearAlgebra.I(n) - A)
    end
    return -c[2:end]
end

"""
    absolute_level_feedback(sd::SignedDigraph; method = :auto, threads = true,
                            backend = nothing) -> Vector{BigInt}

The total number of terms in each level of feedback, regardless of sign:

```math
|F|_k = \\sum_{|S| = k} \\operatorname{per} |A|_{SS},
```

so that `abs(F_k) ≤ |F|_k`. These are the coefficients of the permanental polynomial
`per(xI + |A|) = Σ_k |F|_k x^(n-k)`, recovered exactly from its values at
`x = 0, …, n`, each an integer permanent computed by `MatrixPermanents.permanent`
(keyword arguments are passed to it).
"""
function absolute_level_feedback(sd::SignedDigraph; method::Symbol = :auto,
                                 threads::Bool = true, backend = nothing)
    n = nv(sd)
    U = unsigned_matrix(sd)
    c = _coefficients_from_values(n) do x
        permanent(BigInt, U + x * LinearAlgebra.I(n); method, threads, backend)
    end
    return c[2:end]
end

"""
    weighted_feedback(sd::SignedDigraph; kwargs...) -> Vector{Rational{BigInt}}

The weighted feedback `F_k // |F|_k` at each level `k = 1, …, n` (Dambacher, Luh, Li &
Rossignol 2003), with [`level_feedback`](@ref) and [`absolute_level_feedback`](@ref),
and `0 // 1` when a level has no terms. A value of `-1` means every term at that level
is negative, so `F_k < 0` for all interaction strengths; values near `0` mean the sign
of `F_k` depends on the strengths. Keyword arguments are passed to
[`absolute_level_feedback`](@ref).
"""
function weighted_feedback(sd::SignedDigraph; kwargs...)
    F = level_feedback(sd)
    T = absolute_level_feedback(sd; kwargs...)
    return _level_weights(F, T)
end

_level_weights(F, T) = [iszero(t) ? zero(Rational{BigInt}) : f // t for (f, t) in zip(F, T)]

"""
    check_stability(sd::SignedDigraph; kwargs...) -> NamedTuple

A summary of the stability conditions on the feedback levels, with fields

* `det_negA`: `det(-A)`, which equals `-F_n`;
* `feedback`: `F_1, …, F_n` from [`level_feedback`](@ref);
* `weighted`: the weighted feedback from [`weighted_feedback`](@ref);
* `necessary`: whether every `F_k < 0` for the unit-strength system. By the
  Routh–Hurwitz criterion this is necessary for stability of that system (all
  characteristic-polynomial coefficients positive), but not sufficient;
* `sign_determined`: whether every term at every level is negative (`weighted` all
  equal to `-1`), so that the necessary condition holds for all interaction strengths.

Keyword arguments are passed to [`absolute_level_feedback`](@ref).
"""
function check_stability(sd::SignedDigraph; kwargs...)
    F = level_feedback(sd)
    W = _level_weights(F, absolute_level_feedback(sd; kwargs...))
    return (det_negA = -F[end], feedback = F, weighted = W,
            necessary = all(<(0), F), sign_determined = all(==(-1), W))
end
