# Exact integer linear algebra used throughout: determinants by fraction-free
# elimination, minors, and exact recovery of polynomial coefficients from values.

"""
    _bareiss_det(M::AbstractMatrix{<:Integer}) -> BigInt

Exact determinant of an integer matrix by Bareiss' fraction-free Gaussian elimination
(Bareiss 1968): every intermediate value is itself a minor of `M`, so all divisions are
exact and the entries stay integers. The 0 × 0 determinant is 1.
"""
function _bareiss_det(M::AbstractMatrix{<:Integer})
    n = size(M, 1)
    size(M, 2) == n || throw(DimensionMismatch("matrix is not square: $(size(M))"))
    n == 0 && return big(1)
    A = BigInt.(M)
    s = 1
    prev = big(1)
    for k in 1:(n - 1)
        if iszero(A[k, k])
            p = findfirst(i -> !iszero(A[i, k]), (k + 1):n)
            p === nothing && return big(0)
            p += k
            for j in 1:n
                A[k, j], A[p, j] = A[p, j], A[k, j]
            end
            s = -s
        end
        for i in (k + 1):n, j in (k + 1):n
            A[i, j] = div(A[i, j] * A[k, k] - A[i, k] * A[k, j], prev)
        end
        prev = A[k, k]
    end
    return s * A[n, n]
end

# The submatrix of M without row r and column c.
_minor(M::AbstractMatrix, r::Int, c::Int) =
    M[[i for i in axes(M, 1) if i != r], [j for j in axes(M, 2) if j != c]]

"""
    _adjugate(M::AbstractMatrix{<:Integer}) -> Matrix{BigInt}

Exact adjugate of a square integer matrix, `adj(M) * M == det(M) * I`. For a
nonsingular `M` it comes from one in-place fraction-free Gauss–Jordan elimination, in
`O(n^3)` operations. As in [`_bareiss_det`](@ref QualitativeLoopAnalysis._bareiss_det),
every intermediate value is a minor of `M` up to sign, so all divisions are exact. A
singular `M` has no inverse to scale, so its cofactors are computed one by one.
"""
function _adjugate(M::AbstractMatrix{<:Integer})
    n = size(M, 1)
    size(M, 2) == n || throw(DimensionMismatch("matrix is not square: $(size(M))"))
    R = _scaled_inverse(M)
    return R === nothing ? _adjugate_by_minors(M) : R
end

# Each cofactor as a separate determinant: valid for every square matrix.
_adjugate_by_minors(M::AbstractMatrix{<:Integer}) =
    BigInt[(-1)^(i + j) * _bareiss_det(_minor(M, j, i)) for i in axes(M, 1), j in axes(M, 2)]

# det(M) M⁻¹ by fraction-free Gauss–Jordan elimination, or `nothing` if M is singular.
# After step k, columns 1:k hold the corresponding columns of the scaled inverse, and
# the eliminated columns, `prev` times the identity, are not stored.
function _scaled_inverse(M::AbstractMatrix{<:Integer})
    n = size(M, 1)
    A = BigInt.(M)
    swaps = Tuple{Int, Int}[]
    prev = big(1)
    for k in 1:n
        p = findfirst(i -> !iszero(A[i, k]), k:n)
        p === nothing && return nothing
        p += k - 1
        if p != k
            for j in 1:n
                A[k, j], A[p, j] = A[p, j], A[k, j]
            end
            push!(swaps, (k, p))
        end
        pivot = A[k, k]
        for j in 1:n
            j == k && continue
            a = A[k, j]
            for i in 1:n
                i == k && continue
                A[i, j] = div(A[i, j] * pivot - A[i, k] * a, prev)
            end
        end
        for i in 1:n
            A[i, k] = i == k ? prev : -A[i, k]
        end
        prev = pivot
    end
    # A = det(PM) (PM)⁻¹ for the row permutation P: undo P on the columns, and its sign
    for (k, p) in Iterators.reverse(swaps), i in 1:n
        A[i, k], A[i, p] = A[i, p], A[i, k]
    end
    return isodd(length(swaps)) ? -A : A
end

"""
    _coefficients_from_values(f, n) -> Vector{BigInt}

Coefficients `c[1:n+1]` of a polynomial `p(x) = Σ_k c[k+1] x^(n-k)` of degree at most
`n` with integer coefficients, recovered exactly from its values `f(0), …, f(n)` by
solving the Vandermonde system in rational arithmetic. Throws if a coefficient is not
an integer, which would mean `f` is not such a polynomial.
"""
function _coefficients_from_values(f, n::Int)
    xs = 0:n
    V = Rational{BigInt}[big(x)^(n - k) for x in xs, k in 0:n]
    y = Rational{BigInt}[f(x) for x in xs]
    c = V \ y
    all(isone ∘ denominator, c) ||
        error("internal error: non-integer polynomial coefficient")
    return numerator.(c)
end
