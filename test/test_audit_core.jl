using Test
using Kiwi
using LinearAlgebra
using Random

# ---------------------------------------------------------------------------
# Independent reference implementation (written from scratch, using only the
# standard orthonormal-basis realisations of the root systems).  Nothing here
# calls into Kiwi, so the checks below compare two independent computations.
# ---------------------------------------------------------------------------
module AuditCoreIndep
using LinearAlgebra
const Q = Rational{Int}

ev(n, i) = (v = zeros(Q, n); v[i] = 1; v)

# Simple roots in an orthonormal basis, in Kiwi's node ordering.
function ortho_simple_roots(s::Symbol, n::Int)
    s == :A && return [ev(n+1, i) - ev(n+1, i+1) for i in 1:n]
    s == :B && return [i < n ? ev(n, i) - ev(n, i+1) : ev(n, n) for i in 1:n]
    s == :C && return [i < n ? ev(n, i) - ev(n, i+1) : 2ev(n, n) for i in 1:n]
    s == :D && return [i < n ? ev(n, i) - ev(n, i+1) : ev(n, n-1) + ev(n, n) for i in 1:n]
    s == :G && return [ev(3, 1) - ev(3, 2), -2ev(3, 1) + ev(3, 2) + ev(3, 3)]   # α₁ short
    if s == :F   # Bourbaki: α₁, α₂ long
        h = Q(1, 2)
        return [ev(4, 2) - ev(4, 3), ev(4, 3) - ev(4, 4), ev(4, 4), h * (ev(4, 1) - ev(4, 2) - ev(4, 3) - ev(4, 4))]
    end
    if s == :E   # Bourbaki E8 roots, relabelled: chain 1-2-...-(n-1), node n attached to node 3
        B = Vector{Vector{Q}}(undef, 8)
        B[1] = Q(1, 2) * Q[1, -1, -1, -1, -1, -1, -1, 1]
        B[2] = ev(8, 1) + ev(8, 2)
        B[3] = -ev(8, 1) + ev(8, 2)
        for k in 4:8
            B[k] = -ev(8, k-2) + ev(8, k-1)
        end
        order = n == 6 ? [1, 3, 4, 5, 6, 2] : n == 7 ? [1, 3, 4, 5, 6, 7, 2] : [1, 3, 4, 5, 6, 7, 8, 2]
        return [B[k] for k in order]
    end
    error("unknown type")
end

struct RootSystem
    n::Int
    α::Vector{Vector{Q}}
    C::Matrix{Int}
    Gi::Matrix{Int}            # den * (ωᵢ, ωⱼ)   (long roots have length² 2)
    den::Int
    pos::Vector{Vector{Int}}   # positive roots in Dynkin labels
    nroots::Int
end

function RootSystem(s::Symbol, n::Int)
    α = ortho_simple_roots(s, n)
    refl(v, a) = v - 2 * dot(v, a) / dot(a, a) * a
    roots = Set{Vector{Q}}(α)
    frontier = collect(α)
    while !isempty(frontier)
        nf = Vector{Vector{Q}}()
        for v in frontier, a in α
            w = refl(v, a)
            w in roots || (push!(roots, w); push!(nf, w))
        end
        frontier = nf
    end
    f = 2 / maximum(dot(r, r) for r in roots)
    C = [Int(2 * dot(α[i], α[j]) / dot(α[j], α[j])) for i in 1:n, j in 1:n]
    Ci = inv(Q.(C))
    ω = [sum(Ci[i, k] * α[k] for k in 1:n) for i in 1:n]
    G = [f * dot(ω[i], ω[j]) for i in 1:n, j in 1:n]
    den = lcm(denominator.(G))
    ρ = sum(ω)
    dl(v) = [Int(2 * dot(v, α[j]) / dot(α[j], α[j])) for j in 1:n]
    pos = [dl(r) for r in roots if dot(r, ρ) > 0]
    RootSystem(n, α, C, Int.(G .* den), den, pos, length(roots))
end

ip(R::RootSystem, x, y) = dot(x, R.Gi * y)          # den * (x, y)

function dominant(R::RootSystem, x::Vector{Int})
    x = copy(x); s = 1
    while (i = findfirst(<(0), x)) !== nothing
        x .-= x[i] .* R.C[i, :]
        s = -s
    end
    return x, s
end

simple_coeffs(R::RootSystem, x) = transpose(Q.(R.C)) \ Q.(x)
in_root_lattice(R::RootSystem, x) = all(isinteger, simple_coeffs(R, x))
below(R::RootSystem, λ, μ) = all(c -> isinteger(c) && c >= 0, simple_coeffs(R, λ .- μ))

function weyl_dim(R::RootSystem, λ)
    num = big(1); den = big(1)
    for a in R.pos
        num *= ip(R, λ .+ 1, a); den *= ip(R, ones(Int, R.n), a)
    end
    @assert rem(num, den) == 0
    return div(num, den)
end

casimir(R::RootSystem, λ) = ip(R, λ, λ .+ 2) // (2 * R.den)

# Full Freudenthal recursion over *all* weights (no Weyl-orbit tricks).
function character(R::RootSystem, λ::Vector{Int})
    n = R.n
    wts = Set{Vector{Int}}([copy(λ)])
    frontier = [copy(λ)]
    while !isempty(frontier)
        nf = Vector{Vector{Int}}()
        for μ in frontier, i in 1:n
            ν = μ .- R.C[i, :]
            ν in wts && continue
            if below(R, λ, dominant(R, ν)[1])
                push!(wts, ν); push!(nf, ν)
            end
        end
        frontier = nf
    end
    L = sort(collect(wts), by = μ -> sum(simple_coeffs(R, λ .- μ)))
    m = Dict{Vector{Int}, Int}(λ => 1)
    nλρ = ip(R, λ .+ 1, λ .+ 1)
    for μ in L[2:end]
        lhs = nλρ - ip(R, μ .+ 1, μ .+ 1)
        rhs = 0
        for a in R.pos
            k = 1
            while haskey(m, μ .+ k .* a)
                ν = μ .+ k .* a
                rhs += 2 * ip(R, ν, a) * m[ν]
                k += 1
            end
        end
        @assert rem(rhs, lhs) == 0
        m[μ] = div(rhs, lhs)
    end
    filter!(p -> p.second != 0, m)
    return m
end

function mulchar(a, b)
    out = Dict{Vector{Int}, Int}()
    for (x, m) in a, (y, k) in b
        z = x .+ y
        out[z] = get(out, z, 0) + m * k
    end
    return out
end

# Decompose a character into irreducibles by repeatedly removing the highest weight.
function decompose(R::RootSystem, ch)
    ch = filter(p -> p.second != 0, copy(ch))
    res = Dict{Vector{Int}, Int}()
    while !isempty(ch)
        μ = argmax(μ -> ip(R, μ, ones(Int, R.n)), collect(keys(ch)))
        @assert all(>=(0), μ)
        c = ch[μ]
        res[μ] = c
        for (ν, k) in character(R, μ)
            ch[ν] = get(ch, ν, 0) - c * k
        end
        filter!(p -> p.second != 0, ch)
    end
    return res
end

tensor(R::RootSystem, λ, μ) = decompose(R, mulchar(character(R, λ), character(R, μ)))

# Dynkin index from the trace form: Σ_μ m(μ)(μ,μ) is proportional to the index;
# normalise with the adjoint (index h∨).
function index_from_weights(R::RootSystem, λ, hv)
    s = sum(m * ip(R, μ, μ) for (μ, m) in character(R, λ))
    sa = 2 * sum(ip(R, a, a) for a in R.pos)
    return hv * s // sa
end

highest_root(R::RootSystem) = argmax(r -> ip(R, r, ones(Int, R.n)), R.pos)
end # module AuditCoreIndep

const AI = AuditCoreIndep

@testset "Audit: core" begin
    rng = MersenneTwister(20261209)
    ALGS = [(:A, 1), (:A, 2), (:A, 3), (:A, 4), (:B, 2), (:B, 3), (:B, 4), (:C, 2), (:C, 3),
            (:C, 4), (:D, 3), (:D, 4), (:D, 5), (:D, 6), (:G, 2), (:F, 4), (:E, 6), (:E, 7), (:E, 8)]
    HV = Dict(:A => n -> n + 1, :B => n -> 2n - 1, :C => n -> n + 1, :D => n -> 2n - 2,
              :E => n -> Dict(6 => 12, 7 => 18, 8 => 30)[n], :F => n -> 9, :G => n -> 4)
    RS = Dict((s, n) => AI.RootSystem(s, n) for (s, n) in ALGS)
    unitv(n, i) = Int.(1:n .== i)

    @testset "Root data vs orthonormal realisation" begin
        for (s, n) in ALGS
            g = LieAlgebra(s, n); R = RS[(s, n)]
            @test cartan_matrix(g) == R.C
            @test Set(Int.(r.coordinates) for r in Kiwi.positive_roots(g)) == Set(R.pos)
            @test all(inner_product(Weight(g, unitv(n, i)), Weight(g, unitv(n, j))) == R.Gi[i, j] // R.den
                      for i in 1:n, j in 1:n)
            @test adjoint_irrep(g).dynkin_labels == AI.highest_root(R)
            @test dimension(g) == R.nroots + n
            @test dual_coxeter_number(g) == HV[s](n)
            @test quadratic_casimir(adjoint_irrep(g)) == HV[s](n)
            @test dynkin_index(adjoint_irrep(g)) == HV[s](n)
            # |W| = n! · ∏ (marks of highest root) · det C
            θ = AI.simple_coeffs(R, AI.highest_root(R))
            @test weyl_group_order(g) == factorial(n) * Int(prod(θ)) * round(Int, det(R.C))
            # longest element: length |Φ⁺| and w₀ρ = -ρ
            w0 = longest_weyl_word(g)
            @test length(w0) == length(R.pos)
            @test weyl_reflection(weyl_vector(g), w0) == -1 * weyl_vector(g)
        end
        # |W| by brute force: the orbit of the (regular) Weyl vector, small ranks
        for (s, n) in [(:A, 3), (:B, 3), (:C, 3), (:D, 4), (:G, 2), (:F, 4)]
            g = LieAlgebra(s, n)
            orb = weyl_orbit(weyl_vector(g); max_size = 10^5)
            @test length(orb[1]) + length(orb[-1]) == weyl_group_order(g)
            @test length(orb[1]) == length(orb[-1])
        end
    end

    @testset "Dimensions and Casimirs vs independent Weyl formula" begin
        for (s, n) in ALGS
            g = LieAlgebra(s, n); R = RS[(s, n)]
            ad = Kiwi.algebra_data(g)
            for _ in 1:25
                λ = rand(rng, 0:(n <= 4 ? 4 : 2), n)
                @test Kiwi._dimension(ad, λ) == AI.weyl_dim(R, λ)
                @test quadratic_casimir(Irrep(g, λ)) == AI.casimir(R, λ)
            end
        end
        # Known tables (Bourbaki fundamental weights, relabelled to Kiwi's node order)
        dims(g) = [Kiwi._dimension(Kiwi.algebra_data(g), unitv(lie_rank(g), i)) for i in 1:lie_rank(g)]
        @test dims(E_series(6)) == [27, 351, 2925, 351, 27, 78]
        @test dims(E_series(7)) == [133, 8645, 365750, 27664, 1539, 56, 912]
        @test dims(E_series(8)) == [3875, 6696000, 6899079264, 146325270, 2450240, 30380, 248, 147250]
        @test dims(F_series(4)) == [52, 1274, 273, 26]
        @test dims(G_series(2)) == [7, 14]
        @test dims(SO(10)) == [10, 45, 120, 16, 16]
        @test dims(Sp(8)) == [8, 27, 48, 42]
        # Dynkin indices (half of Slansky's convention) and Casimirs
        @test dynkin_index(Irrep(E_series(6), 1, 0, 0, 0, 0, 0)) == 3
        @test dynkin_index(Irrep(E_series(7), 0, 0, 0, 0, 0, 1, 0)) == 6
        @test dynkin_index(Irrep(F_series(4), 0, 0, 0, 1)) == 3
        @test dynkin_index(Irrep(G_series(2), 1, 0)) == 1
        @test dynkin_index(Irrep(SO(10), 0, 0, 0, 1, 0)) == 2
        @test dynkin_index(Irrep(SO(10), 1, 0, 0, 0, 0)) == 1
        @test quadratic_casimir(Irrep(E_series(6), 1, 0, 0, 0, 0, 0)) == 26 // 3
        @test quadratic_casimir(Irrep(E_series(7), 0, 0, 0, 0, 0, 1, 0)) == 57 // 4
        for N in 2:6
            f = Irrep(SU(N), unitv(N - 1, 1))
            @test quadratic_casimir(f) == (N^2 - 1) // (2N)
            @test dynkin_index(f) == 1 // 2
        end
        # I(λ) = C₂(λ) dim λ / dim g agrees with the trace-form definition
        for (s, n) in ALGS
            g = LieAlgebra(s, n); R = RS[(s, n)]
            for λ in [unitv(n, 1), unitv(n, n), ones(Int, n) .* (n <= 4)]
                AI.weyl_dim(R, λ) > 3000 && continue
                @test dynkin_index(Irrep(g, λ)) == AI.index_from_weights(R, λ, HV[s](n))
            end
        end
    end

    @testset "Conjugation (-w₀) and congruency classes" begin
        for (s, n) in ALGS
            g = LieAlgebra(s, n); R = RS[(s, n)]
            for _ in 1:20
                λ = rand(rng, 0:3, n)
                c = conjugate(Irrep(g, λ)).dynkin_labels
                @test c == AI.dominant(R, -λ)[1]
                # diagram automorphism table
                expected = if s == :A
                    reverse(λ)
                elseif s == :D && isodd(n)
                    [λ[1:n-2]; λ[n]; λ[n-1]]
                elseif s == :E && n == 6
                    λ[[5, 4, 3, 2, 1, 6]]
                else
                    λ
                end
                @test c == expected
                @test conjugate(conjugate(Irrep(g, λ))) == Irrep(g, λ)
            end
            # same class ⟺ difference lies in the root lattice
            ws = [rand(rng, 0:2, n) for _ in 1:15]
            push!(ws, zeros(Int, n)); append!(ws, [unitv(n, i) for i in 1:n])
            for a in ws, b in ws
                @test (congruency_class(Irrep(g, a)) == congruency_class(Irrep(g, b))) ==
                      AI.in_root_lattice(R, a .- b)
            end
            # number of classes = |P/Q| = det C (every class contains 0 or a fundamental weight)
            fw = [[zeros(Int, n)]; [unitv(n, i) for i in 1:n]]
            @test length(unique(congruency_class(Irrep(g, w)) for w in fw)) == round(Int, det(R.C))
            @test congruency_class(adjoint_irrep(g)) == congruency_class(Irrep(g, zeros(Int, n)))
        end
    end

    @testset "Characters vs brute-force Freudenthal" begin
        cases = [(:A, 1, [5]), (:A, 2, [2, 1]), (:A, 3, [1, 1, 1]), (:A, 4, [1, 0, 1, 0]),
                 (:B, 2, [2, 1]), (:B, 3, [1, 0, 1]), (:B, 4, [0, 1, 0, 1]), (:C, 2, [1, 2]),
                 (:C, 3, [1, 1, 0]), (:C, 4, [0, 0, 1, 1]), (:D, 3, [1, 1, 0]), (:D, 4, [1, 0, 1, 1]),
                 (:D, 5, [0, 0, 1, 1, 0]), (:G, 2, [2, 1]), (:F, 4, [0, 0, 1, 0]), (:F, 4, [1, 0, 0, 1]),
                 (:E, 6, [1, 0, 0, 0, 1, 0]), (:E, 6, [0, 0, 1, 0, 0, 0]), (:E, 7, [0, 0, 0, 0, 1, 0, 0]),
                 (:E, 8, [1, 0, 0, 0, 0, 0, 0, 0])]
        for (s, n, λ) in cases
            g = LieAlgebra(s, n); R = RS[(s, n)]
            ref = AI.character(R, λ)
            kc = character(Irrep(g, λ))
            @test Dict(Int.(w.coordinates) => m for (w, m) in kc.weights) == ref
            @test sum(values(ref)) == dimension(Irrep(g, λ))
            dw = dominant_weights(Irrep(g, λ))
            @test Dict(Int.(w.coordinates) => m for (w, m) in dw) ==
                  filter(p -> all(>=(0), p.first), ref)
            # lazy evaluation, including non-weights and non-integral weights
            lz = character(Irrep(g, λ); lazy = true)
            for _ in 1:30
                μ = rand(rng, -3:3, n)
                @test lz[Weight(g, μ)] == get(ref, μ, 0)
            end
            @test lz[Weight(g, [1 // 2; zeros(Int, n - 1)])] == 0
        end
    end

    @testset "Tensor products vs brute-force character multiplication" begin
        cases = [(:A, 1, [3], [2]), (:A, 2, [2, 1], [1, 1]), (:A, 3, [1, 0, 1], [0, 1, 1]),
                 (:A, 4, [1, 1, 0, 0], [0, 0, 1, 0]), (:B, 2, [1, 1], [0, 2]), (:B, 3, [0, 0, 1], [1, 0, 1]),
                 (:B, 4, [0, 0, 0, 1], [1, 0, 0, 1]), (:C, 2, [1, 1], [2, 0]), (:C, 3, [0, 0, 1], [1, 1, 0]),
                 (:C, 4, [0, 1, 0, 0], [1, 0, 0, 1]), (:D, 3, [0, 1, 1], [1, 1, 0]),
                 (:D, 4, [0, 0, 1, 1], [1, 0, 1, 0]), (:D, 5, [0, 0, 0, 1, 0], [1, 0, 0, 1, 0]),
                 (:D, 6, [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1]), (:G, 2, [2, 0], [1, 1]),
                 (:F, 4, [0, 0, 0, 1], [0, 0, 1, 0]), (:E, 6, [1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1]),
                 (:E, 7, [0, 0, 0, 0, 0, 1, 0], [1, 0, 0, 0, 0, 0, 0])]
        for (s, n, a, b) in cases
            g = LieAlgebra(s, n); R = RS[(s, n)]
            ref = AI.tensor(R, a, b)
            got = Dict(ir.dynkin_labels => m for (ir, m) in tensor_product(Irrep(g, a), Irrep(g, b)).components)
            @test got == ref
        end
        # random small pairs on every algebra
        for (s, n) in ALGS
            g = LieAlgebra(s, n); R = RS[(s, n)]
            pool = unique([rand(rng, 0:2, n) .* (rand(rng, n) .< 0.5) for _ in 1:60])
            filter!(λ -> AI.weyl_dim(R, λ) <= 300, pool)
            for _ in 1:4
                a = rand(rng, pool); b = rand(rng, pool)
                AI.weyl_dim(R, a) * AI.weyl_dim(R, b) > 6000 && continue
                got = Dict(ir.dynkin_labels => m for (ir, m) in tensor_product(Irrep(g, a), Irrep(g, b)).components)
                @test got == AI.tensor(R, a, b)
            end
            for λ in pool[1:min(end, 3)]
                @test Dict(Int.(w.coordinates) => m for (w, m) in character(Irrep(g, λ)).weights) ==
                      AI.character(R, λ)
            end
        end
    end

    @testset "Tensor product identities (larger cases)" begin
        cases = [(SU(3), [3, 1], [2, 2], [1, 1]), (SU(5), [1, 0, 1, 0], [0, 1, 0, 1], [1, 0, 0, 0]),
                 (SO(9), [1, 0, 0, 1], [0, 1, 0, 1], [0, 0, 0, 1]), (Sp(6), [1, 1, 0], [0, 1, 1], [1, 0, 0]),
                 (SO(8), [1, 0, 1, 0], [0, 0, 1, 1], [1, 0, 0, 1]), (SO(10), [0, 0, 0, 1, 1], [0, 0, 0, 2, 0], [1, 0, 0, 0, 0]),
                 (G_series(2), [2, 1], [1, 2], [1, 0]), (F_series(4), [0, 0, 1, 0], [0, 0, 0, 2], [0, 0, 0, 1]),
                 (E_series(6), [1, 0, 0, 0, 1, 0], [0, 1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0])]
        C2(ir) = quadratic_casimir(ir)
        for (g, a, b, c) in cases
            A = Irrep(g, a); B = Irrep(g, b); Cc = Irrep(g, c)
            AB = tensor_product(A, B)
            @test all(m > 0 for m in values(AB.components))
            @test dimension(AB) == dimension(A) * dimension(B)
            @test AB.components == tensor_product(B, A).components
            # Tr of the quadratic Casimir on A ⊗ B (the cross term is traceless)
            @test sum(m * dimension(ir) * C2(ir) for (ir, m) in AB.components) ==
                  dimension(A) * dimension(B) * (C2(A) + C2(B))
            # all components in the same congruency class (the class of a + b)
            @test all(congruency_class(ir) == congruency_class(Irrep(g, a .+ b)) for ir in keys(AB.components))
            # top component a + b with multiplicity 1
            @test AB[Irrep(g, a .+ b)] == 1
            # associativity
            @test tensor_product(AB, Rep(Cc)).components == tensor_product(Rep(A), tensor_product(B, Cc)).components
            # Hom(A, B) is 1-dimensional iff A ≅ B: trivial ⊂ A ⊗ B  ⟺  B = conj(A)
            triv = Irrep(g, zeros(Int, lie_rank(g)))
            @test tensor_product(A, conjugate(A))[triv] == 1
            @test AB[triv] == (B == conjugate(A) ? 1 : 0)
            # multiplicity symmetry N_{AB}^C = N_{A Cbar}^{Bbar}
            for (ir, m) in AB.components
                dimension(ir) > 3000 && continue
                @test tensor_product(A, conjugate(ir))[conjugate(B)] == m
            end
        end
    end

    @testset "Low-rank isomorphisms B₂ ≅ C₂ and D₃ ≅ A₃" begin
        isos = [(B_series(2), C_series(2), λ -> [λ[2], λ[1]]),
                (D_series(3), A_series(3), λ -> [λ[2], λ[1], λ[3]])]
        for (g, h, φ) in isos
            n = lie_rank(g)
            for _ in 1:15
                a = rand(rng, 0:3, n); b = rand(rng, 0:2, n)
                A = Irrep(g, a); B = Irrep(g, b)
                @test dimension(A) == dimension(Irrep(h, φ(a)))
                @test quadratic_casimir(A) == quadratic_casimir(Irrep(h, φ(a)))
                @test dynkin_index(A) == dynkin_index(Irrep(h, φ(a)))
                @test conjugate(Irrep(h, φ(a))) == Irrep(h, φ(conjugate(A).dynkin_labels))
                lhs = Dict(φ(ir.dynkin_labels) => m for (ir, m) in tensor_product(A, B).components)
                rhs = Dict(ir.dynkin_labels => m for (ir, m) in tensor_product(Irrep(h, φ(a)), Irrep(h, φ(b))).components)
                @test lhs == rhs
            end
        end
    end

    @testset "Weyl group kernels" begin
        for (s, n) in ALGS
            g = LieAlgebra(s, n); R = RS[(s, n)]
            ad = Kiwi.algebra_data(g)
            for _ in 1:10
                μ = rand(rng, 0:2, n)
                Kiwi._orbit_size(ad, μ) > 20_000 && (μ[rand(rng, 1:n)] = 0)
                Kiwi._orbit_size(ad, μ) > 20_000 && continue
                orb, par = Kiwi._orbit(ad, μ)
                @test length(orb) == length(unique(orb)) == Kiwi._orbit_size(ad, μ)
                @test all(AI.dominant(R, w)[1] == μ for w in orb)
                @test Kiwi.stabilizer_size(Weight(g, μ)) * length(orb) == weyl_group_order(g)
            end
            # sign of reflect_to_dominant is (-1)^ℓ(w) for regular weights
            for _ in 1:10
                word = rand(rng, 1:n, rand(rng, 0:12))
                x = weyl_reflection(weyl_vector(g), WeylWord(g, word))
                xd, sgn = reflect_to_dominant(x)
                @test xd == weyl_vector(g)
                @test sgn == (-1)^length(word)
                @test sgn == AI.dominant(R, Int.(x.coordinates))[2]
            end
            # general reflection formula agrees with simple reflections
            λ = Weight(g, rand(rng, -2:2, n))
            for i in 1:n
                @test weyl_reflection(λ, Kiwi.simple_roots(g)[i]) == simple_reflection(λ, i)
            end
        end
    end

    @testset "Regression: aliases, Rep edge cases, caches, overflow" begin
        # SO(3) ≅ Sp(2) ≅ SU(2); so(4) is not simple
        @test SO(3) == SU(2)
        @test Sp(2) == SU(2)
        @test dimension(Irrep(SO(3), 2)) == 3
        @test_throws ErrorException SO(4)
        @test SO(6) == D_series(3) && SO(5) == B_series(2)

        g = SU(3); adj = adjoint_irrep(g)
        empty_rep = Rep(g, Dict{Irrep, Int}())
        @test dimension(empty_rep) == 0
        @test Rep(g).components == Dict{Irrep, Int}()
        @test (0 * Rep(adj)).components == Dict{Irrep, Int}()
        @test (Rep(adj) + (-1) * Rep(adj)).components == Dict{Irrep, Int}()
        @test tensor_product(empty_rep, Rep(adj)).components == Dict{Irrep, Int}()

        # Mutating returned arrays must not corrupt the caches
        clear_irreps_cache!()
        v = irreps_up_to_dim(g, 10); n10 = length(v)
        empty!(v)
        @test length(irreps_up_to_dim(g, 10)) == n10
        w = irreps_up_to_dim(g, 6); empty!(w)
        @test length(irreps_up_to_dim(g, 10)) == n10
        doms, mults = dominant_character(g, [1, 1])
        mults[end] = 99; doms[1][1] = 7
        @test dominant_character(g, [1, 1]) == ([[1, 1], [0, 0]], [1, 2])
        @test dimension(character(adj)) == 8

        # Multiplicities that overflow Int64 in Rep ⊗ Rep
        big_rep = Rep(g, Dict{Irrep, Int}(adj => 2^62))
        r = tensor_product(big_rep, Rep(adj))
        @test r[adj] == 2 * big(2)^62
        @test r[Irrep(g, 0, 0)] == big(2)^62
        @test dimension(big_rep) == 8 * big(2)^62
        @test all(v > 0 for v in values(r.components))

        # Concurrent use of the caches
        clear_irreps_cache!()
        tasks = [Threads.@spawn irreps_up_to_dim(LieAlgebra(:A, 1 + (k % 3)), 20 + k) for k in 1:8]
        res = fetch.(tasks)
        @test all(all(dimension(x) <= 20 + k for x in res[k]) for k in 1:8)
        @test length(irreps_up_to_dim(SU(2), 21; use_cache = false)) == 21
    end
end
