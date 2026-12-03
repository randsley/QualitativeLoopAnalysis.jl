"""
    SignedDigraph(A::AbstractMatrix{<:Integer}; nodes = string.(1:size(A, 1)))
    SignedDigraph(g::AbstractGraph, signs::AbstractDict; nodes = string.(1:nv(g)))

A qualitative interaction network: a directed graph together with its signed community
matrix `A`.

**Convention.** `A[i, j] ∈ {-1, 0, +1}` is the sign of the direct effect of variable `j`
on variable `i`, so every nonzero `A[i, j]` is the edge `j → i` of the graph. A nonzero
diagonal entry is a self-effect (usually self-damping, `-1`) and appears as a self-loop.

The first form builds the graph from `A`. The second takes a directed graph `g` and a
dictionary `signs` that maps each edge `(source, target)` of `g` to `-1` or `+1`; every
edge needs a sign, and every key must be an edge.

`nodes` gives a name to each variable.

# Examples
```jldoctest
julia> sd = SignedDigraph([-1 -1; 1 0]; nodes = ["prey", "predator"])
SignedDigraph with 2 variables and 3 interactions

julia> community_matrix(sd)
2×2 Matrix{Int8}:
 -1  -1
  1   0
```
"""
struct SignedDigraph{G <: AbstractGraph{Int}}
    graph::G
    A::Matrix{Int8}
    nodes::Vector{String}

    function SignedDigraph{G}(graph::G, A::Matrix{Int8}, nodes::Vector{String}) where {G}
        n = size(A, 1)
        size(A, 2) == n || throw(ArgumentError("community matrix must be square, got $(size(A))"))
        n >= 1 || throw(ArgumentError("a network needs at least one variable"))
        is_directed(graph) || throw(ArgumentError("the graph must be directed"))
        nv(graph) == n ||
            throw(ArgumentError("graph has $(nv(graph)) vertices, matrix has $n rows"))
        length(nodes) == n ||
            throw(ArgumentError("$(length(nodes)) node names for $n variables"))
        allunique(nodes) || throw(ArgumentError("node names must be unique"))
        all(x -> -1 <= x <= 1, A) ||
            throw(ArgumentError("community matrix entries must be -1, 0 or +1"))
        E = Set((src(e), dst(e)) for e in edges(graph))
        nz = Set((j, i) for i in 1:n, j in 1:n if !iszero(A[i, j]))
        E == nz || throw(ArgumentError("the graph's edges j → i must be exactly the " *
                                       "nonzero entries A[i, j]"))
        return new{G}(graph, A, nodes)
    end
end

SignedDigraph(graph::G, A::Matrix{Int8}, nodes::Vector{String}) where {G <: AbstractGraph{Int}} =
    SignedDigraph{G}(graph, A, nodes)

function SignedDigraph(A::AbstractMatrix{<:Integer}; nodes = string.(1:size(A, 1)))
    n = size(A, 1)
    size(A, 2) == n || throw(ArgumentError("community matrix must be square, got $(size(A))"))
    all(x -> -1 <= x <= 1, A) ||
        throw(ArgumentError("community matrix entries must be -1, 0 or +1"))
    g = SimpleDiGraph(n)
    for i in 1:n, j in 1:n
        iszero(A[i, j]) || add_edge!(g, j, i)
    end
    return SignedDigraph(g, Matrix{Int8}(A), collect(String, nodes))
end

function SignedDigraph(g::AbstractGraph, signs::AbstractDict; nodes = string.(1:nv(g)))
    is_directed(g) || throw(ArgumentError("the graph must be directed"))
    n = nv(g)
    A = zeros(Int8, n, n)
    E = Set{Tuple{Int, Int}}()
    for e in edges(g)
        key = (src(e), dst(e))
        push!(E, key)
        haskey(signs, key) || throw(ArgumentError("no sign given for edge $(key[1]) → $(key[2])"))
        s = signs[key]
        s in (-1, 1) || throw(ArgumentError("sign of edge $(key[1]) → $(key[2]) must be -1 or +1, got $s"))
        A[key[2], key[1]] = s
    end
    for key in keys(signs)
        key in E || throw(ArgumentError("signs has an entry for $key, which is not an edge of the graph"))
    end
    return SignedDigraph(g, A, collect(String, nodes))
end

"""
    community_matrix(sd::SignedDigraph) -> Matrix{Int8}

A copy of the signed community matrix `A`, with `A[i, j]` the effect of `j` on `i`.
"""
community_matrix(sd::SignedDigraph) = copy(sd.A)

"""
    unsigned_matrix(sd::SignedDigraph) -> Matrix{Int}

The 0/1 matrix `|A|`: which interactions exist, regardless of sign.
"""
unsigned_matrix(sd::SignedDigraph) = Int.(abs.(sd.A))

"""
    node_names(sd::SignedDigraph) -> Vector{String}

The names of the variables, in matrix order.
"""
node_names(sd::SignedDigraph) = copy(sd.nodes)

Graphs.nv(sd::SignedDigraph) = size(sd.A, 1)

function Base.show(io::IO, sd::SignedDigraph)
    n = size(sd.A, 1)
    m = count(!iszero, sd.A)
    print(io, "SignedDigraph with $n variable", n == 1 ? "" : "s", " and $m interaction",
          m == 1 ? "" : "s")
end
