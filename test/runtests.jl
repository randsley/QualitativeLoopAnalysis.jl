using QualitativeLoopAnalysis
using QualitativeLoopAnalysis: _adjugate, _adjugate_by_minors, _bareiss_det, _minor,
                               _prefer_all_minors, _scaled_inverse, _separate_minors
using Graphs
using LinearAlgebra
using Random
using Test
using Aqua

# Brute-force references, independent of the package's algorithms.
function perms(n)
    n == 0 && return [Int[]]
    out = Vector{Int}[]
    for p in perms(n - 1), k in 0:(n - 1)
        q = copy(p)
        insert!(q, k + 1, n)
        push!(out, q)
    end
    return out
end
parity(p) = iseven(count(i < j && p[i] > p[j] for i in eachindex(p) for j in eachindex(p))) ? 1 : -1
brute_det(M) = sum(parity(p) * prod(M[i, p[i]] for i in eachindex(p); init = big(1))
                   for p in perms(size(M, 1)); init = big(0))
brute_per(M) = sum(prod(M[i, p[i]] for i in eachindex(p); init = big(1))
                   for p in perms(size(M, 1)); init = big(0))
subsets(n, k) = k == 0 ? [Int[]] :
                [vcat(s, j) for j in 1:n for s in subsets(j - 1, k - 1)]

# The networks and matrices recorded from the R package LoopAnalyst (loopanalyst/generate.R).
function read_loopanalyst(path)
    networks = Pair{String, Dict{String, Matrix{Float64}}}[]
    rows = Vector{Float64}[]
    key = ""
    function finish()
        isempty(rows) || (last(networks).second[key] = permutedims(reduce(hcat, rows)))
        empty!(rows)
    end
    for line in eachline(path)
        (isempty(strip(line)) || startswith(line, "#")) && continue
        if startswith(line, "network ")
            finish()
            push!(networks, line[9:end] => Dict{String, Matrix{Float64}}())
        elseif line in ("A", "adjoint", "T", "wfm")
            finish()
            key = line
        else
            push!(rows, parse.(Float64, split(line)))
        end
    end
    finish()
    return networks
end

random_signed(rng, n; density = 0.5) =
    [rand(rng) < density ? rand(rng, (-1, 1)) : 0 for _ in 1:n, _ in 1:n]

@testset "QualitativeLoopAnalysis" begin
    @testset "exact determinant" begin
        rng = Xoshiro(1)
        @test _bareiss_det(zeros(Int, 0, 0)) == 1
        for n in 1:6, _ in 1:20
            M = rand(rng, -3:3, n, n)
            @test _bareiss_det(M) == brute_det(M)
        end
        @test _bareiss_det([0 1; 1 0]) == -1                 # needs a row swap
        @test _bareiss_det([1 2; 2 4]) == 0
        @test_throws DimensionMismatch _bareiss_det(ones(Int, 2, 3))
    end

    @testset "exact adjugate" begin
        brute_adj(M) = [(-1)^(i + j) * brute_det(_minor(M, j, i))
                        for i in axes(M, 1), j in axes(M, 2)]
        rng = Xoshiro(2)
        singular = 0
        for n in 1:6, _ in 1:30
            M = rand(rng, -1:1, n, n)                       # many zero pivots
            d = brute_det(M)
            @test (_scaled_inverse(M) === nothing) == iszero(d)
            @test _adjugate(M) == brute_adj(M)
            singular += iszero(d)
        end
        @test 20 < singular < 160                           # both routes are exercised
        @test _adjugate(fill(5, 1, 1)) == fill(1, 1, 1)
        @test _adjugate(zeros(Int, 1, 1)) == fill(1, 1, 1)
        @test _adjugate([0 1; 1 0]) == [0 -1; -1 0]         # one row swap
        P = [0 1 0; 0 0 1; 1 0 0]                           # two row swaps
        @test _adjugate(P) == P'
        @test _adjugate([1 2; 2 4]) == [4 -2; -2 1]         # rank n - 1
        @test _adjugate(ones(Int, 4, 4)) == zeros(Int, 4, 4)  # rank n - 2 or less
        # values beyond Int64
        B = rand(rng, -9:9, 25, 25)
        d = _bareiss_det(B)
        @test abs(d) > typemax(Int64)
        @test _adjugate(B) * B == B * _adjugate(B) == d * I
        @test _adjugate(B) == _adjugate_by_minors(B)
        @test _adjugate(B) isa Matrix{BigInt}
        @test_throws DimensionMismatch _adjugate(ones(Int, 2, 3))
    end

    @testset "SignedDigraph" begin
        A = [-1 -1 0; 1 0 -1; 0 1 -1]
        sd = SignedDigraph(A; nodes = ["a", "b", "c"])
        @test community_matrix(sd) == A
        @test community_matrix(sd) isa Matrix{Int8}
        @test unsigned_matrix(sd) == abs.(A)
        @test node_names(sd) == ["a", "b", "c"]
        @test nv(sd) == 3
        # A[i, j] ≠ 0 is the edge j → i
        @test has_edge(sd.graph, 1, 2) && has_edge(sd.graph, 2, 1)   # a ⇄ b
        @test has_edge(sd.graph, 2, 3) && has_edge(sd.graph, 3, 2)
        @test has_edge(sd.graph, 1, 1) && !has_edge(sd.graph, 2, 2)  # self-loops
        @test !has_edge(sd.graph, 1, 3) && !has_edge(sd.graph, 3, 1)
        @test sprint(show, sd) == "SignedDigraph with 3 variables and 6 interactions"

        # from a graph and edge signs: herbivore (2) eats plant (1)
        g = SimpleDiGraph(2)
        add_edge!(g, 1, 2); add_edge!(g, 2, 1); add_edge!(g, 1, 1)
        sd2 = SignedDigraph(g, Dict((1, 2) => 1, (2, 1) => -1, (1, 1) => -1))
        @test community_matrix(sd2) == [-1 -1; 1 0]

        @test_throws ArgumentError SignedDigraph([1 2; 0 0])
        @test_throws ArgumentError SignedDigraph(ones(Int, 2, 3))
        @test_throws ArgumentError SignedDigraph(zeros(Int, 0, 0))
        @test_throws ArgumentError SignedDigraph([0 1; 1 0]; nodes = ["a"])
        @test_throws ArgumentError SignedDigraph([0 1; 1 0]; nodes = ["a", "a"])
        @test_throws ArgumentError SignedDigraph(g, Dict((1, 2) => 1, (2, 1) => -1))
        @test_throws ArgumentError SignedDigraph(g, Dict((1, 2) => 1, (2, 1) => -1,
                                                         (1, 1) => -1, (2, 2) => -1))
        @test_throws ArgumentError SignedDigraph(g, Dict((1, 2) => 2, (2, 1) => -1,
                                                         (1, 1) => -1))
        @test_throws ArgumentError SignedDigraph(SimpleGraph(2), Dict{Tuple{Int, Int}, Int}())
        h = SimpleDiGraph(2); add_edge!(h, 1, 2)
        @test_throws ArgumentError SignedDigraph(h, Int8[0 0; 0 0], ["a", "b"])
    end

    @testset "omnivory: the worked example" begin
        A = [-1 -1 -1; 1 0 -1; 1 1 -1]
        sd = SignedDigraph(A; nodes = ["Resource", "Herbivore", "Omnivore"])
        N = net_response(sd)
        T = absolute_feedback(sd)
        W = weighted_prediction(sd)
        @test N == [1 -2 1; 0 2 -2; 1 0 1]
        @test T == [1 2 1; 2 2 2; 1 2 1]
        @test W == [1 1 1; 0 1 1; 1 0 1]
        @test eltype(W) == Rational{BigInt}
        tab = prediction_table(sd)
        @test length(tab) == 9
        row(r, p) = only(filter(t -> t.response == r && t.press == p, tab))
        @test row("Herbivore", "Resource").outcome == :ambiguous
        @test row("Omnivore", "Herbivore").outcome == :ambiguous
        @test row("Resource", "Herbivore").outcome == :negative
        @test row("Omnivore", "Resource").outcome == :positive
        @test count(t -> t.outcome == :ambiguous, tab) == 2
        @test press_response(sd, [1, 0, 0]) == [1, 0, 1]
        @test press_response(sd, [0, 1, 0]) == [-1, 1, 0]
        @test_throws ArgumentError prediction_table(sd; threshold = 0)
        @test_throws ArgumentError prediction_table(sd; threshold = 3 // 2)
        @test_throws DimensionMismatch press_response(sd, [1, 0])
    end

    @testset "agreement with LoopAnalyst" begin
        networks = read_loopanalyst(joinpath(@__DIR__, "loopanalyst", "reference.txt"))
        @test length(networks) == 8
        @testset "$name" for (name, ref) in networks
            sd = SignedDigraph(Int.(ref["A"]))
            T = absolute_feedback(sd)
            @test net_response(sd) == ref["adjoint"]        # same orientation, not transposed
            @test T == ref["T"]
            # LoopAnalyst gives weight 1 where there is no pathway (T = 0), this package 0
            W = [iszero(t) ? 1 // 1 : w for (w, t) in zip(weighted_prediction(sd), T)]
            @test all(abs.(W .- ref["wfm"]) .<= 1e-8)       # recorded to 8 decimals
        end
        # some of them would detect a transposed convention
        @test any(ref["T"] != ref["T"]' for (_, ref) in networks)
    end

    @testset "identities on random networks" begin
        rng = Xoshiro(7)
        for n in 1:6, _ in 1:15
            A = random_signed(rng, n)
            sd = SignedDigraph(A)
            N = net_response(sd)
            T = absolute_feedback(sd)
            d = _bareiss_det(-A)
            @test N * (-A) == d * I                         # adjugate identity
            @test all(abs.(N) .<= T)
            U = abs.(A)
            @test T == [brute_per(_minor(U, j, i)) for i in 1:n, j in 1:n]
            @test absolute_feedback(sd; method = :ryser, threads = false) == T
            # feedback levels against the principal-minor definitions
            F = level_feedback(sd)
            AF = absolute_level_feedback(sd)
            for k in 1:n
                S = subsets(n, k)
                @test F[k] == (-1)^(k + 1) * sum(brute_det(A[s, s]) for s in S)
                @test AF[k] == sum(brute_per(U[s, s]) for s in S)
            end
            @test all(abs.(F) .<= AF)
            st = check_stability(sd)
            @test st.det_negA == d
            @test st.feedback == F
            @test st.weighted == weighted_feedback(sd) ==
                  [iszero(t) ? 0 // 1 : f // t for (f, t) in zip(F, AF)]
            @test st.sign_determined == all(==(-1), st.weighted)
            @test st.necessary == all(<(0), F)
        end
    end

    @testset "absolute feedback: both routes" begin
        chain(n) = [abs(i - j) <= 1 ? 1 : 0 for i in 1:n, j in 1:n]
        # a sparse chain is computed minor by minor; T[i, i] is a product of the
        # permanents of two shorter chains, which are Fibonacci numbers
        n = 40
        U = chain(n)
        @test !_prefer_all_minors(U)
        T = absolute_feedback(SignedDigraph(U))
        fib = BigInt[1, 1]
        while length(fib) < n
            push!(fib, fib[end] + fib[end - 1])
        end
        @test [T[i, i] for i in 1:n] == [fib[i] * fib[n - i + 1] for i in 1:n]
        @test T == T'
        # one dense block
        rng = Xoshiro(11)
        V = [i == j || rand(rng) < 0.8 ? 1 : 0 for i in 1:17, j in 1:17]
        @test _prefer_all_minors(V)
        @test absolute_feedback(SignedDigraph(V)) == _separate_minors(V)
        # all columns equal: `permanent` has a fast method for each minor
        @test !_prefer_all_minors(ones(Int, 17, 17))
        @test absolute_feedback(SignedDigraph(ones(Int, 17, 17))) == fill(factorial(big(16)), 17, 17)
        # many small blocks, linked one way: the index order of T matters
        M = zeros(Int, 24, 24)
        for s in 1:4:24
            M[s:(s + 3), s:(s + 3)] .= 1
            s > 1 && (M[s, s - 1] = 1)
        end
        @test _prefer_all_minors(M)
        TM = absolute_feedback(SignedDigraph(M))
        @test TM == _separate_minors(M)
        @test TM != TM'
        # no perfect matching: rows 1 and 2 both have only column 1
        Z = chain(18)
        Z[1:2, :] .= 0
        Z[1:2, 1] .= 1
        @test _prefer_all_minors(Z)
        TZ = absolute_feedback(SignedDigraph(Z))
        @test TZ == _separate_minors(Z)
        @test any(!iszero, TZ)
        @test_throws ArgumentError absolute_feedback(SignedDigraph(U[1:3, 1:3]); method = :nonsense)
    end

    @testset "stability and press responses" begin
        # predator–prey with self-limited prey: stable for all strengths
        sd = SignedDigraph([-1 -1; 1 0])
        st = check_stability(sd)
        @test st.feedback == [-1, -1]
        @test st.weighted == [-1, -1]
        @test st.necessary && st.sign_determined
        @test press_response(sd, [1, 0]) == [0, 1]           # prey press feeds predator
        # positive feedback: det(-A) < 0
        unstable = SignedDigraph([1 0; 0 -1])
        @test check_stability(unstable).det_negA < 0
        @test !check_stability(unstable).necessary
        @test_throws ArgumentError press_response(unstable, [1, 0])
        @test (@test_logs (:warn,) press_response(unstable, [1, 0]; require_stable = false)) ==
              [-1, 0]                                         # Δx = -A⁻¹u = (-1, 0)
        # no self-limitation anywhere: det(-A) = 0
        singular = SignedDigraph([0 -1 0; 1 0 -1; 0 1 0])
        @test_throws ArgumentError press_response(singular, [1, 0, 0])
        # a single self-limited variable
        one_var = SignedDigraph(fill(-1, 1, 1))
        @test net_response(one_var) == fill(1, 1, 1)
        @test absolute_feedback(one_var) == fill(1, 1, 1)
        @test level_feedback(one_var) == [-1]
        @test press_response(one_var, [1]) == [1]
    end

    @testset "Aqua" begin
        Aqua.test_all(QualitativeLoopAnalysis)
    end
end
