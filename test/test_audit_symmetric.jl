using Test
using Kiwi
using LinearAlgebra

# Independent cross-checks of src/symmetric.jl, src/plethysms.jl and
# src/cosh_product.jl.  Reference values are computed here by brute force
# (explicit permutations, power-sum expansions of Schur functions, explicit
# products of binomials over weight multisets) rather than by the code under test.

module AuditSymHelpers
using Kiwi
const K = Kiwi

# ----- symmetric group --------------------------------------------------------
function all_perms(n)
    v = collect(1:n); out = Vector{Vector{Int}}()
    function rec(k)
        if k > n
            push!(out, copy(v)); return
        end
        for i in k:n
            v[k], v[i] = v[i], v[k]; rec(k + 1); v[k], v[i] = v[i], v[k]
        end
    end
    rec(1)
    return out
end

function cycle_type(p)
    n = length(p); seen = falses(n); ct = Int[]
    for i in 1:n
        seen[i] && continue
        l = 0; j = i
        while !seen[j]
            seen[j] = true; j = p[j]; l += 1
        end
        push!(ct, l)
    end
    return sort(ct, rev = true)
end

conj_partition(λ::Vector{Int}) = [count(x -> x >= j, λ) for j in 1:(isempty(λ) ? 0 : λ[1])]

zee(μ) = (m = Dict{Int, Int}(); for p in μ; m[p] = get(m, p, 0) + 1; end;
          prod((big(p)^c * factorial(big(c)) for (p, c) in m); init = big(1)))

χ(λ, μ) = K.character(SymmetricIrrep(λ), ConjugacyClass(μ))

# Littlewood–Richardson coefficient from symmetric group characters
function lr(λ, μ, ν)
    m = sum(μ; init = 0); k = sum(ν; init = 0)
    s = big(0) // 1
    for α in all_partitions(m), β in all_partitions(k)
        s += χ(λ, vcat(α.parts, β.parts)) * χ(μ, α.parts) * χ(ν, β.parts) // (zee(α.parts) * zee(β.parts))
    end
    @assert denominator(s) == 1
    return Int(numerator(s))
end

# ----- representations --------------------------------------------------------
zero_rep(g) = Rep(g, Dict{Irrep, Int}())
trivial(g) = Irrep(g, zeros(Int, lie_rank(g)))
rdim(R) = sum((big(dimension(i)) * m for (i, m) in R.components); init = big(0))
clean(R) = filter(p -> p.second != 0, R.components)
tp(A, B) = (isempty(A.components) || isempty(B.components)) ? zero_rep(A.algebra) : tensor_product(A, B)
pl(V::Rep, λ) = isempty(λ) ? Rep(trivial(V.algebra)) : plethysm(V, SymmetricIrrep(λ))

function content_dim(d, λ)
    num = big(1); den = big(1); p = Partition(λ)
    for i in 1:length(λ), j in 1:λ[i]
        num *= d + j - i; den *= hook_length(p, i, j)
    end
    return div(num, den)
end

function weights_of(R::Rep)
    d = Dict{Vector{Int}, BigInt}()
    for (ir, m) in R.components, (w, c) in character(ir).weights
        k = Int.(w.coordinates); d[k] = get(d, k, 0) + big(m) * c
    end
    filter!(p -> p.second != 0, d)
    return d
end

function wmul(a, b)
    d = Dict{Vector{Int}, BigInt}()
    for (x, c) in a, (y, e) in b
        k = x .+ y; d[k] = get(d, k, 0) + c * e
    end
    filter!(p -> p.second != 0, d)
    return d
end

# Weight multiset of s_λ[V] from s_λ = Σ_μ χ^λ(μ) p_μ / z_μ, p_k[V] = ψᵏ(V)
function schur_weights(Vd, λ)
    n = sum(λ); r = length(first(keys(Vd)))
    tot = Dict{Vector{Int}, Rational{BigInt}}()
    for μ in all_partitions(n)
        c = χ(λ, μ.parts); c == 0 && continue
        p = Dict(zeros(Int, r) => big(1))
        for k in μ.parts
            p = wmul(p, Dict(k .* x => v for (x, v) in Vd))
        end
        for (x, v) in p
            tot[x] = get(tot, x, 0) + c * v // zee(μ.parts)
        end
    end
    out = Dict{Vector{Int}, BigInt}()
    for (x, v) in tot
        v == 0 && continue
        @assert denominator(v) == 1
        out[x] = numerator(v)
    end
    return out
end

# Frobenius–Schur indicator from the trivial content of S²V and Λ²V
function fs_brute(V)
    t = trivial(V.algebra)
    return get(symmetric_power(2, V).components, t, 0) - get(antisymmetric_power(2, V).components, t, 0)
end

# ----- cosh_product by brute force ---------------------------------------------
lexpos(w) = (i = findfirst(!=(0), w); i !== nothing && w[i] > 0)

# 2^{m₀} ∏_{w ∈ Φ⁺} (e^{w/2} + e^{-w/2}) expanded explicitly (doubled coordinates)
# and decomposed by peeling off highest weights.
function brute_cosh(R::Rep; half::Bool = true)
    g = R.algebra; n = lie_rank(g)
    wd = weights_of(R)
    m0 = get(wd, zeros(Int, n), big(0))
    poly = Dict(zeros(Int, n) => big(2)^m0)
    for (w, c) in wd
        all(iszero, w) && continue
        half && !lexpos(w) && continue
        for _ in 1:c
            np = Dict{Vector{Int}, BigInt}()
            for (x, v) in poly, s in (1, -1)
                y = x .+ s .* w; np[y] = get(np, y, 0) + v
            end
            poly = np
        end
    end
    @assert all(x -> all(iseven, x), keys(poly))
    P = Dict(x .÷ 2 => v for (x, v) in poly if v != 0)
    Ci = inv(Rational{Int}.(cartan_matrix(g)))
    height(x) = sum(transpose(Ci) * x)          # sum of simple-root coordinates
    out = Dict{Vector{Int}, BigInt}()
    while !isempty(P)
        doms = [x for x in keys(P) if all(>=(0), x)]
        x = doms[argmax([height(d) for d in doms])]
        c = P[x]
        out[x] = c
        for (w, mm) in character(Irrep(g, x)).weights
            k = Int.(w.coordinates)
            P[k] = get(P, k, 0) - c * mm
            P[k] == 0 && delete!(P, k)
        end
    end
    return out
end

kiwi_cosh(R; kw...) = Dict(ir.dynkin_labels => big(m) for (ir, m) in cosh_product(R; kw...).components)

# su(2): exact cosh_product of [N] via 1-d polynomial arithmetic
function brute_cosh_su2(N)
    poly = Dict(0 => big(2)^(iseven(N) ? 1 : 0))
    for w in N:-2:1
        np = Dict{Int, BigInt}()
        for (x, v) in poly, s in (1, -1)
            np[x + s * w] = get(np, x + s * w, 0) + v
        end
        poly = np
    end
    P = Dict(x ÷ 2 => v for (x, v) in poly)
    return Dict(k => P[k] - get(P, k + 2, big(0)) for k in keys(P)
                if k >= 0 && P[k] - get(P, k + 2, big(0)) != 0)
end

zero_weight_mult(r::Irrep) = get(character(r).weights, Weight(r.algebra, zeros(Int, lie_rank(r.algebra))), 0)
end # module

using .AuditSymHelpers
const AH = AuditSymHelpers

@testset "Audit: symmetric/plethysm/cosh" begin

    @testset "Partitions: validation and edge cases" begin
        @test_throws ArgumentError Partition([3, -1])
        @test_throws ArgumentError SymmetricIrrep([-2])
        @test all_partitions(-1) == Partition[]
        @test all_partitions(0) == [Partition(Int[])]
        @test [length(all_partitions(n)) for n in 0:12] == [1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42, 56, 77]
        # all partitions distinct and of the right size
        for n in 1:10
            ps = all_partitions(n)
            @test length(unique(ps)) == length(ps)
            @test all(p -> partition_size(p) == n && issorted(p.parts, rev = true), ps)
        end
        # S₀: one irrep, one class, trivial character
        t = character_table(0)
        @test length(t) == 1 && only(values(t)) == 1
        @test dimension(SymmetricIrrep(Int[])) == 1
        @test conjugacy_class_size(ConjugacyClass(Int[])) == 1
    end

    @testset "Large n (no Int overflow of n!)" begin
        @test dimension(SymmetricIrrep([21])) == 1
        @test dimension(SymmetricIrrep(fill(1, 25))) == 1
        @test dimension(SymmetricIrrep([24, 1])) == 24
        @test dimension(SymmetricIrrep([11, 10])) == binomial(21, 10) - binomial(21, 9)
        @test conjugacy_class_size(ConjugacyClass([21])) == factorial(20)
        @test conjugacy_class_size(ConjugacyClass([22])) == factorial(big(21))
        @test conjugacy_class_size(ConjugacyClass(fill(1, 30))) == 1
        @test conjugacy_class_size(ConjugacyClass([2, fill(1, 28)...])) == binomial(30, 2)
    end

    @testset "Class sizes vs explicit permutations" begin
        for n in 1:7
            counts = Dict{Vector{Int}, Int}()
            for p in AH.all_perms(n)
                c = AH.cycle_type(p); counts[c] = get(counts, c, 0) + 1
            end
            @test all(conjugacy_class_size(ConjugacyClass(μ)) == counts[μ.parts] for μ in all_partitions(n))
        end
    end

    @testset "Character table: orthogonality, dimensions, sign twist" begin
        for n in 1:8
            P = all_partitions(n); N = factorial(n)
            X = [AH.χ(λ.parts, μ.parts) for λ in P, μ in P]
            z = [N ÷ conjugacy_class_size(ConjugacyClass(μ)) for μ in P]
            # row orthogonality  Σ_μ |C_μ| χ^λ(μ) χ^ν(μ) = n! δ
            @test X * transpose(X .// transpose(z)) == I(length(P))
            # column orthogonality  Σ_λ χ^λ(μ) χ^λ(ν) = z_μ δ
            @test X' * X == Diagonal(z)
            # χ(1) = hook length dimension, Σ dim² = n!
            id = findfirst(μ -> μ.parts == fill(1, n), P)
            @test all(X[i, id] == dimension(SymmetricIrrep(P[i])) for i in eachindex(P))
            @test sum(big(dimension(SymmetricIrrep(λ)))^2 for λ in P) == N
            # χ^{λ'}(μ) = sgn(μ) χ^λ(μ)
            @test all(AH.χ(AH.conj_partition(λ.parts), μ.parts) ==
                      (-1)^(n - length(μ.parts)) * AH.χ(λ.parts, μ.parts) for λ in P, μ in P)
            # the table returned by character_table agrees
            t = character_table(n)
            @test all(t[(SymmetricIrrep(λ), ConjugacyClass(μ))] == AH.χ(λ.parts, μ.parts) for λ in P, μ in P)
        end
        # mismatched sizes give 0
        @test AH.χ([2, 1], [2, 2]) == 0
    end

    @testset "Border strips: legacy remove_rim_hook == β-number version" begin
        for n in 1:9, λ in all_partitions(n), k in 1:n
            a = sort([(p.parts, s) for (p, s) in Kiwi.remove_rim_hook(λ, k)])
            b = sort(Kiwi._rim_hook_removals(λ.parts, k))
            @test a == b
        end
    end

    @testset "Plethysm: dimensions and characters" begin
        cases = [(SU(2), [1]), (SU(2), [2]), (SU(3), [1, 0]), (SU(3), [1, 1]), (SO(5), [1, 0]),
                 (Sp(4), [1, 0]), (G_series(2), [1, 0]), (SO(8), [0, 0, 0, 1]), (SU(4), [0, 1, 0])]
        for (g, l) in cases, n in 1:4, λ in all_partitions(n)
            V = Irrep(g, l)
            R = plethysm(V, SymmetricIrrep(λ.parts))
            @test AH.rdim(R) == AH.content_dim(dimension(V), λ.parts)
            @test all(>(0), values(R.components))
            if n <= 3 && dimension(V) <= 8
                @test AH.weights_of(R) == AH.schur_weights(AH.weights_of(Rep(V)), λ.parts)
            end
        end
    end

    @testset "Plethysm: identities" begin
        for (g, l) in [(SU(2), [3]), (SU(3), [1, 1]), (SO(5), [0, 1]), (G_series(2), [1, 0]), (SU(4), [0, 1, 0])]
            V = Irrep(g, l)
            @test (symmetric_power(2, V) + antisymmetric_power(2, V)).components == tensor_product(V, V).components
            tot = AH.zero_rep(g)
            for λ in all_partitions(4)
                tot = tot + dimension(SymmetricIrrep(λ)) * plethysm(V, SymmetricIrrep(λ.parts))
            end
            V4 = tensor_product(tensor_product(tensor_product(V, V), Rep(V)), Rep(V))
            @test tot.components == V4.components
        end
        # Λᵏ of the fundamental of SU(N) is the k-th fundamental; Λ^N trivial; Λ^{N+1} = 0
        g = SU(5)
        for k in 1:4
            @test antisymmetric_power(k, Irrep(g, 1, 0, 0, 0)).components ==
                  Dict(Irrep(g, [i == k ? 1 : 0 for i in 1:4]) => 1)
        end
        @test antisymmetric_power(5, Irrep(g, 1, 0, 0, 0)).components == Dict(AH.trivial(g) => 1)
        @test isempty(antisymmetric_power(6, Irrep(g, 1, 0, 0, 0)).components)
        @test isempty(plethysm(Irrep(SU(2), 1), SymmetricIrrep([1, 1, 1])).components)
        # Hermite reciprocity: Sᵏ(Sᵐ C²) ≅ Sᵐ(Sᵏ C²)
        for (k, m) in [(2, 3), (3, 4), (2, 5), (4, 4)]
            @test symmetric_power(k, Irrep(SU(2), m)).components == symmetric_power(m, Irrep(SU(2), k)).components
        end
        # Sᵏ(C²) = [k]
        @test all(symmetric_power(k, Irrep(SU(2), 1)).components == Dict(Irrep(SU(2), k) => 1) for k in 1:6)
    end

    @testset "Plethysm: trivial cases and argument checks" begin
        V = Irrep(SU(3), 1, 0)
        t = Dict(AH.trivial(SU(3)) => 1)
        @test plethysm(V, SymmetricIrrep(Int[])).components == t
        @test symmetric_power(0, V).components == t
        @test antisymmetric_power(0, V).components == t
        @test plethysm(V, SymmetricIrrep([1])).components == Dict(V => 1)
        @test_throws ArgumentError symmetric_power(-1, V)
        @test_throws ArgumentError antisymmetric_power(-1, V)
    end

    @testset "Plethysm of reducible and virtual representations (Littlewood–Richardson)" begin
        for (g, a, b) in [(SU(3), [1, 0], [1, 1]), (G_series(2), [1, 0], [0, 0]), (SO(5), [1, 0], [0, 1])]
            V = Rep(Irrep(g, a)); W = Rep(Irrep(g, b))
            for n in 1:4, λ in all_partitions(n)
                rhs = AH.zero_rep(g); rhs2 = AH.zero_rep(g)
                for m in 0:n, μ in all_partitions(m), ν in all_partitions(n - m)
                    c = AH.lr(λ.parts, μ.parts, ν.parts); c == 0 && continue
                    rhs = rhs + c * AH.tp(AH.pl(V, μ.parts), AH.pl(W, ν.parts))
                    # s_λ[V - W] = Σ c^λ_{μν} s_μ[V] (-1)^{|ν|} s_{ν'}[W]
                    rhs2 = rhs2 + (c * (-1)^(n - m)) * AH.tp(AH.pl(V, μ.parts), AH.pl(W, AH.conj_partition(ν.parts)))
                end
                @test AH.clean(plethysm(V + W, SymmetricIrrep(λ.parts))) == AH.clean(rhs)
                @test AH.clean(plethysm(V + (-1) * W, SymmetricIrrep(λ.parts))) == AH.clean(rhs2)
            end
        end
    end

    @testset "Frobenius–Schur indicator" begin
        # against the trivial content of S²V and Λ²V, for every irrep of small dimension
        for g in [SU(2), SU(3), SU(4), SU(6), SO(7), SO(8), SO(10), SO(12), Sp(4), Sp(6), G_series(2), F_series(4), E_series(6)]
            for V in irreps_up_to_dim(g, 300)
                dimension(V) <= 300 || continue
                fs = AH.fs_brute(V)
                @test frobenius_schur_indicator(V) == fs
                @test is_real(V) == (fs == 1)
            end
        end
        # spinors: SO(8k±1) real, SO(8k±3) pseudo-real, SO(4k+2) complex, SO(8k) real, SO(8k+4) pseudo-real
        expected(N) = isodd(N) ? (mod(N, 8) in (1, 7) ? 1 : -1) : (mod(N, 4) == 2 ? 0 : (mod(N, 8) == 0 ? 1 : -1))
        for N in 5:24
            g = SO(N); r = lie_rank(g)
            for j in (isodd(N) ? [r] : [r - 1, r])
                s = Irrep(g, [i == j ? 1 : 0 for i in 1:r])
                @test dimension(s) == (isodd(N) ? 2^((N - 1) ÷ 2) : 2^(N ÷ 2 - 1))
                @test frobenius_schur_indicator(s) == expected(N)
            end
        end
        for n in 2:7
            @test frobenius_schur_indicator(Irrep(Sp(2n), [1; zeros(Int, n - 1)])) == -1
        end
        e7 = E_series(7); e6 = E_series(6)
        v56 = Irrep(e7, 0, 0, 0, 0, 0, 1, 0)
        @test dimension(v56) == 56 && frobenius_schur_indicator(v56) == -1
        v27 = Irrep(e6, 1, 0, 0, 0, 0, 0)
        @test dimension(v27) == 27 && frobenius_schur_indicator(v27) == 0
        @test frobenius_schur_indicator(Irrep(E_series(8), 1, 0, 0, 0, 0, 0, 0, 0)) == 1
    end

    @testset "cosh_product vs explicit expansion" begin
        irr = [(SU(2), [2]), (SU(2), [6]), (SU(3), [1, 1]), (SU(3), [2, 2]), (SU(4), [0, 1, 0]), (SU(4), [1, 0, 1]),
               (SO(5), [1, 0]), (SO(5), [0, 2]), (Sp(4), [0, 1]), (G_series(2), [1, 0]), (G_series(2), [0, 1]),
               (SO(7), [0, 0, 1]), (SO(8), [1, 0, 0, 0]), (Sp(6), [0, 1, 0]), (SO(9), [1, 0, 0, 0]), (SO(8), [1, 0, 1, 0])]
        reps = [Rep(Irrep(g, l)) for (g, l) in irr]
        append!(reps, [Rep(Irrep(SU(3), 1, 0)) + Rep(Irrep(SU(3), 0, 1)),        # V ⊕ V̄
                       Rep(Irrep(SU(3), 1, 1)) + Rep(Irrep(SU(3), 0, 0)),
                       2 * Rep(Irrep(SU(2), 1)),                                 # pseudo-real ⊕ pseudo-real is real
                       Rep(Irrep(Sp(4), 1, 0)) + Rep(Irrep(Sp(4), 1, 0)),
                       Rep(Irrep(SU(5), 0, 1, 0, 0)) + Rep(Irrep(SU(5), 0, 0, 1, 0)),
                       Rep(Irrep(SO(10), 0, 0, 0, 1, 0)) + Rep(Irrep(SO(10), 0, 0, 0, 0, 1)),
                       Rep(Irrep(SO(7), 0, 0, 1)) + Rep(Irrep(SO(7), 1, 0, 0)) + Rep(Irrep(SO(7), 0, 0, 0))])
        for r in reps
            ref = AH.brute_cosh(r)
            @test AH.kiwi_cosh(r) == ref
            n = lie_rank(r.algebra)
            @test AH.kiwi_cosh(r; levi = :none) == ref
            @test all(AH.kiwi_cosh(r; levi = setdiff(1:n, k)) == ref for k in 1:n)
            @test AH.kiwi_cosh(r; levi = Int[]) == ref
            if AH.rdim(r) <= 16      # the full product is expensive to expand by brute force
                @test AH.kiwi_cosh(r; half = false) == AH.brute_cosh(r; half = false)
            end
        end
    end

    @testset "cosh_product: wide multiplicities (Int128 / multi-modular)" begin
        for N in [8, 64, 120, 250]
            k = Dict(ir.dynkin_labels[1] => big(m) for (ir, m) in cosh_product(Irrep(SU(2), N)).components)
            @test k == AH.brute_cosh_su2(N)
        end
        @test Kiwi._exact_int_type(126 + 2) ∉ (Int, Int128)    # N = 250 really uses the CRT path
    end

    @testset "cosh_product = 2^{m₀} R(λ) with ∏_{w∈λ}(e^{w/2}+e^{-w/2}) = 2^{m₀} χ_R²" begin
        g2 = G_series(2); f4 = F_series(4)
        table = [
            (adjoint_irrep(SU(4)), [(SU(4), [1, 1, 1])]),
            (adjoint_irrep(SO(8)), [(SO(8), [1, 1, 1, 1])]),
            (Irrep(SU(2), 4), [(SU(2), [3])]),
            (Irrep(SU(2), 6), [(SU(2), [0]), (SU(2), [6])]),
            (Irrep(SU(4), 0, 1, 0), [(SU(4), [1, 0, 0]), (SU(4), [0, 0, 1])]),
            (Irrep(SU(4), 0, 2, 0), [(SU(4), [1, 1, 3]), (SU(4), [3, 1, 1])]),
            (Irrep(SO(7), 1, 0, 0), [(SO(7), [0, 0, 1])]),
            (Irrep(SO(9), 1, 0, 0, 0), [(SO(9), [0, 0, 0, 1])]),
            (Irrep(SO(9), 0, 0, 0, 1), [(SO(9), [2, 0, 0, 0]), (SO(9), [0, 0, 1, 0]), (SO(9), [1, 0, 0, 1])]),
            (Irrep(Sp(8), 0, 0, 0, 1), [(Sp(8), [1, 1, 3, 0]), (Sp(8), [3, 1, 1, 1]), (Sp(8), [5, 1, 1, 0])]),
            (Irrep(g2, 1, 0), [(g2, [0, 0]), (g2, [1, 0])]),
            (Irrep(f4, 0, 0, 0, 1), [(f4, [0, 0, 1, 1])]),
            (Irrep(Sp(6), 0, 1, 0), [(Sp(6), [1, 1, 0])]),
            (Irrep(Sp(8), 0, 1, 0, 0), [(Sp(8), [1, 1, 1, 0])]),
            (Irrep(SO(7), 2, 0, 0), [(SO(7), [1, 1, 3])]),
            (Irrep(SO(9), 2, 0, 0, 0), [(SO(9), [1, 1, 1, 3])]),
            (Irrep(SO(8), 2, 0, 0, 0), [(SO(8), [1, 1, 1, 3]), (SO(8), [1, 1, 3, 1])]),
            (Irrep(SO(10), 2, 0, 0, 0, 0), [(SO(10), [1, 1, 1, 1, 3]), (SO(10), [1, 1, 1, 3, 1])]),
        ]
        @test dimension(Irrep(Sp(8), 0, 0, 0, 1)) == 42
        @test dimension(Irrep(f4, 0, 0, 0, 1)) == 26
        for (λ, Rl) in table
            m0 = AH.zero_weight_mult(λ)
            R = Rep(λ.algebra, Dict{Irrep, Int}(Irrep(g, l) => 1 for (g, l) in Rl))
            χ = cosh_product(λ)
            @test χ.components == Dict(k => 2^m0 * v for (k, v) in R.components)
            # full product over all weights (= ch Λ•λ) is 2^{m₀} χ_R ⊗ χ_R
            if dimension(λ) <= 27
                @test cosh_product(λ; half = false).components ==
                      Dict(k => 2^m0 * v for (k, v) in tensor_product(R, R).components)
            end
            @test AH.rdim(χ) == big(2)^((dimension(λ) - m0) ÷ 2 + m0)
        end
    end

    @testset "cosh_product: input checks" begin
        @test_throws ArgumentError cosh_product((-1) * Rep(Irrep(SU(2), 2)))
        @test_throws ArgumentError cosh_product(Rep(Irrep(SU(2), 4)) + (-1) * Rep(Irrep(SU(2), 2)))
        @test_throws ErrorException cosh_product(Irrep(SU(2), 3))      # pseudo-real: virtual character
        @test_throws ErrorException cosh_product(Irrep(Sp(4), 1, 0))   # pseudo-real: half-integral
        @test_throws ErrorException cosh_product(Irrep(SO(10), 0, 0, 0, 1, 0))   # complex
        @test cosh_product(Rep(SU(3), Dict{Irrep, Int}())).components == Dict(AH.trivial(SU(3)) => 1)
        @test cosh_product(Irrep(SU(3), 0, 0)).components == Dict(AH.trivial(SU(3)) => 2)
    end
end
