# Exact and floating-point evaluation of 9j symbols and diagrams by recoupling, checked
# against contractions of explicit Clebsch–Gordan arrays (no TensorKit).
module DiagramTests

using Test, LinearAlgebra
using LieKiwi
using TensorOperations: @tensor, ncon

const Q = Rational{BigInt}
const P = LieKiwi.Fp{LieKiwi._P61}

r2(j) = Irrep(SU(2), [Int(2j)])
const o = Irrep(SU(3), 1, 1)
const q = Irrep(SU(3), 1, 0)
const qb = Irrep(SU(3), 0, 1)

function ninej_dense(a, b, e, c, d, f, g, h, J)
    t1, t2, t3, t4, t5, t6 = (fusion_tensor(x...) for x in
        ((a, b, e), (c, d, f), (e, f, J), (a, c, g), (b, d, h), (g, h, J)))
    @tensor x[m1, m2, m3, n1, n2, n3] := ((t1[a, b, e, m1] * t3[e, f, J, m3]) * (t4[a, c, g, n1] * t6[g, h, J, n3])) *
                                         (t2[c, d, f, m2] * t5[b, d, h, n2])
    return x ./ dimension(J)
end

# a closed diagram from dense 3j arrays: second ends are multiplied with Z of the first end
function diagram_dense(vertices, irreps)
    seen = Set()
    tensors, inds = Any[], Vector{Int}[]
    for (n, v) in enumerate(vertices)
        second = map(x -> x in seen || (push!(seen, x); false), collect(v))
        rs = [s ? conjugate(irreps[x]) : irreps[x] for (x, s) in zip(v, second)]
        t = threej(rs...)
        for k in 1:3
            second[k] || continue
            t = ncon([t, twoj(irreps[v[k]])], [[i == k ? 1 : -i for i in 1:4], [-k, 1]])
        end
        push!(tensors, t); push!(inds, [v..., -n])
    end
    return ncon(tensors, inds)
end

# residue of a rational modulo 2⁶¹ − 1
residue(x::Rational) = P(x)

const TETRAHEDRON = [(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)]
const PRISM = [(1, 2, 3), (1, 4, 5), (2, 6, 4), (3, 7, 8), (5, 9, 7), (6, 8, 9)]
const K33 = [(1, 2, 3), (4, 5, 6), (7, 8, 9), (1, 4, 7), (2, 5, 8), (3, 6, 9)]

@testset "Diagrams by recoupling" begin
    @testset "9j symbols" begin
        for js in ((q, qb, o, qb, q, o, o, o, o), ntuple(_ -> o, 9), (q, q, qb, o, q, q, q, qb, o),
                   ntuple(i -> Irrep(G_series(2), i in (2, 4) ? [0, 1] : [1, 0]), 9),
                   ntuple(i -> Irrep(Sp(4), i in (1, 2, 4) ? [2, 0] : i in (3, 7) ? [0, 1] : [1, 0]), 9))
            y = ninej_dense(js...)
            x = ninej(js...; T = Q)
            @test eltype(x) == SqrtRational && maximum(abs, y) > 1e-3
            @test Float64.(x) ≈ y
            @test ninej(js...) ≈ y
            # the raw form, over Q and modulo a prime
            raw, mod = ninej(js...; T = Q, normalized = false), ninej(js...; T = P, normalized = false)
            @test sqrt.(Float64.(raw.scale2)) .* Float64.(raw.value) ≈ y
            @test mod.value == residue.(raw.value) && mod.scale2 == residue.(raw.scale2)
        end
        # all of su(2) up to spin 3/2 in a representative slice, with half-integers and signs
        J = 0:(1 // 2):(3 // 2)
        tri(a, b, c) = abs(a - b) <= c <= a + b && isinteger(a + b + c)
        bad = n = 0
        for a in J, b in J, e in J, c in J, d in J, f in J, g in J, h in J, k in J
            tri(a, b, e) && tri(c, d, f) && tri(e, f, k) && tri(a, c, g) && tri(b, d, h) && tri(g, h, k) || continue
            js = r2.((a, b, e, c, d, f, g, h, k))
            n += 1
            bad += !isapprox(Float64(only(ninej(js...; T = Q))), only(ninej_dense(js...)); atol = 1e-12)
        end
        @test n == 1616 && bad == 0
        # exact unitarity over the intermediate irreps, in the raw gauge
        es = LieKiwi._channels(o, o)
        s = zeros(Q, 2, 2)
        for g in es, h in es
            x = ninej(o, o, o, o, o, o, g, h, o; T = Q, normalized = false)
            isempty(x.value) && continue
            for I in CartesianIndices(size(x.value)[4:6])
                s[1, 1] += x.value[1, 1, 1, I]^2 * x.scale2[1, 1, 1, I]
                s[2, 2] += x.value[2, 1, 2, I]^2 * x.scale2[2, 1, 2, I]
                # different rows: up to the common norms, orthogonal
                s[1, 2] += x.value[1, 1, 1, I] * x.value[2, 1, 2, I] * x.scale2[1, 1, 1, I]
            end
        end
        @test s == Matrix{Q}(I, 2, 2)
        @test size(ninej(q, q, o, q, q, o, o, o, o)) == (0, 0, 2, 0, 0, 2)
        @test_throws ArgumentError ninej(o, o, o, o, o, o, o, o, r2(1))
        @test_throws ArgumentError ninej(ntuple(_ -> o, 9)...; T = P)
    end

    @testset "Closed diagrams" begin
        for (name, vs) in (("tetrahedron", TETRAHEDRON), ("prism", PRISM), ("K33", K33))
            irr = Dict(i => o for i in 1:9)
            y = diagram_dense(vs, irr)
            x = contract_diagram(vs, irr; T = Q)
            @test Float64.(x) ≈ y
            @test contract_diagram(vs, irr) ≈ y
            raw = contract_diagram(vs, irr; T = Q, normalized = false)
            mod = contract_diagram(vs, irr; T = P, normalized = false)
            @test mod.value == residue.(raw.value) && mod.scale2 == residue.(raw.scale2)
        end
        # complex and pseudoreal irreps, where the ends of an edge matter
        h = r2(1 // 2)
        for (vs, irr) in (
                (TETRAHEDRON, Dict(1 => o, 2 => o, 3 => o, 4 => q, 5 => qb, 6 => q)),
                (TETRAHEDRON, Dict(1 => r2(1), 2 => h, 3 => h, 4 => r2(1), 5 => h, 6 => h)),
                (TETRAHEDRON, Dict(1 => h, 2 => r2(3 // 2), 3 => r2(1), 4 => h, 5 => r2(3 // 2), 6 => r2(1))),
                (PRISM, Dict(1 => q, 2 => q, 3 => q, 4 => qb, 5 => o, 6 => o, 7 => q, 8 => qb, 9 => qb)),
                (K33, Dict(1 => h, 2 => h, 3 => r2(1), 4 => h, 5 => r2(1), 6 => h, 7 => r2(1), 8 => h, 9 => h)))
            y = diagram_dense(vs, irr)
            x = contract_diagram(vs, irr; T = Q)
            @test size(x) == size(y) && isapprox(Float64.(x), y; atol = 1e-12)
            isempty(y) || @test maximum(abs, y) > 1e-3
        end
        # Θ graphs and tadpoles; loops with both ends on one vertex
        one3 = Irrep(SU(3), 0, 0)
        for vs in ([(1, 1, 2), (3, 3, 2)], [(2, 1, 1), (3, 2, 3)], [(1, 2, 1), (2, 3, 3)])
            irr = Dict(1 => q, 2 => one3, 3 => o)
            @test Float64.(contract_diagram(vs, irr; T = Q)) ≈ diagram_dense(vs, irr)
            @test abs(only(contract_diagram(vs, irr; T = Q)))^2 == SqrtRational(3 * 8)
        end
        # disconnected pieces multiply
        θ = [(1, 2, 3), (1, 2, 3)]
        x = contract_diagram(θ, Dict(i => o for i in 1:3); T = Q)
        two = contract_diagram([θ; [(4, 5, 6), (4, 5, 6)]], merge(Dict(i => o for i in 1:3), Dict(4 => q, 5 => q, 6 => q)); T = Q)
        @test two[:, :, 1, 1] == x .* only(contract_diagram(θ, Dict(i => q for i in 1:3); T = Q))
        # labels, selected channels
        full = contract_diagram(TETRAHEDRON, Dict(i => o for i in 1:6); T = Q)
        part = contract_diagram([(1, 2, 3) => 2, (1, 5, 6), (2, 6, 4) => 1, (3, 4, 5)], Dict(i => o for i in 1:6); T = Q)
        @test part == full[2, :, 1, :]
        @test contract_diagram([(:a, :b, :c) => 1, (:a, :b, :c) => 1], (a = q, b = qb, c = o); T = Q) isa SqrtRational
        @test size(contract_diagram(θ, Dict(1 => q, 2 => q, 3 => o))) == (0, 0)

        @test_throws ArgumentError contract_diagram(θ, Dict(1 => o, 2 => o))
        @test_throws ArgumentError contract_diagram([(1, 1, 1)], Dict(1 => o))
        @test_throws ArgumentError contract_diagram(θ, Dict(1 => o, 2 => o, 3 => r2(1)))
        @test_throws ArgumentError contract_diagram([(1, 2, 3) => 3, (1, 2, 3)], Dict(i => o for i in 1:3))
        @test_throws ArgumentError contract_diagram([(1, 2, 3)], Dict(i => o for i in 1:3); T = Q)
        @test_throws ArgumentError contract_diagram(θ, Dict(i => o for i in 1:3); T = P)
        @test_throws ArgumentError contract_diagram(θ, Dict(i => o for i in 1:3); method = :other)
    end

    @testset "Product algebras" begin
        G = ProductAlgebra(SU(3), SU(2), U1(:Y))
        U, Qd, D = G([1, 0], [0], 2 // 3), G([1, 0], [1], 1 // 6), G([0, 0], [1], 1 // 2)
        yuk = contract_diagram([(:u, :q, :d), (:u, :q, :d)], (u = U, q = conjugate(Qd), d = conjugate(D)); T = Q)
        @test abs(only(yuk)) == 1
        # wrong hypercharge: no invariant
        @test size(contract_diagram([(:u, :q, :d), (:u, :q, :d)], (u = U, q = conjugate(Qd), d = D))) == (0, 0)
        A(l) = G([1, 1], [l], 0)
        x = ninej(Qd, conjugate(Qd), A(2), conjugate(Qd), Qd, A(2), A(0), A(0), A(0); T = Q)
        c = ninej(q, qb, o, qb, q, o, o, o, o; T = Q)
        w = only(ninej(r2.((1 // 2, 1 // 2, 1, 1 // 2, 1 // 2, 1, 0, 0, 0))...; T = Q))
        @test x == c .* w
    end

    @testset "Vertex symmetry" begin
        parts(λ) = λ === nothing ? nothing : λ.parts
        # dense channels, and how they transform under exchanges of the legs
        function channels(a, b, c)
            types, U = symmetric_channels(a, b, c)
            t = threej(a, b, c)
            V = Float64.(U)
            @test V' * V ≈ I
            @test symmetric_channels(a, b, c; T = Float64).U ≈ V
            return parts.(types), [sum(V[μ, i] * t[:, :, :, μ] for μ in axes(V, 1)) for i in axes(V, 2)]
        end
        swap12(t) = permutedims(t, (2, 1, 3))
        swap23(t) = permutedims(t, (1, 3, 2))
        swap13(t) = permutedims(t, (3, 2, 1))

        G = ProductAlgebra(SU(3), SU(2))
        mixed = Irrep(Sp(4), 2, 1)
        for r in (o, q, r2(1), Irrep(SU(3), 2, 2), Irrep(G_series(2), 2, 0), Irrep(Sp(4), 2, 0), Irrep(SU(4), 1, 0, 1), mixed)
            types, ts = channels(r, r, r)
            # as many channels of type λ as singlets in the plethysm s_λ[r]
            for λ in ([3], [2, 1], [1, 1, 1])
                n = get(plethysm(r, SymmetricIrrep(λ)).components, Irrep(r.algebra, zeros(Int, lie_rank(r.algebra))), 0)
                @test count(==(λ), types) == n * (λ == [2, 1] ? 2 : 1)
            end
            i = 1
            while i <= length(ts)
                if types[i] == [2, 1]
                    v, w = ts[i], ts[i + 1]
                    @test swap12(v) ≈ v && swap12(w) ≈ -w
                    @test swap23(v) ≈ -v / 2 + sqrt(3) / 2 * w && swap23(w) ≈ sqrt(3) / 2 * v + w / 2
                    i += 2
                else
                    ε = types[i] == [3] ? 1 : -1
                    @test swap12(ts[i]) ≈ ε * ts[i] && swap23(ts[i]) ≈ ε * ts[i]
                    i += 1
                end
            end
        end
        @test count(==([2, 1]), parts.(symmetric_channels(mixed, mixed, mixed).types)) == 2
        # two equal legs, in any position
        a, r, rb = o, Irrep(SU(3), 2, 1), Irrep(SU(3), 1, 2)
        t8 = Irrep(SU(3), 2, 2)
        for (legs, swap) in (((o, o, t8), swap12), ((t8, o, o), swap23), ((o, t8, o), swap13),
                             ((t8, t8, o), swap12), ((o, t8, t8), swap23), ((t8, o, t8), swap13),
                             ((r2(1 // 2), r2(1), r2(1 // 2)), swap13), ((r2(1 // 2), r2(1 // 2), r2(0)), swap12))
            types, ts = channels(legs...)
            @test all(swap(t) ≈ (λ == [2] ? 1 : -1) * t for (λ, t) in zip(types, ts))
        end
        @test symmetric_channels(a, r, rb).types == fill(nothing, nsymbol(a, r, conjugate(rb)))
        @test symmetric_channels(a, r, rb).U == Matrix(I, 2, 2)
        # products: 8 ⊗ 3 of su(3) × su(2)
        @test parts.(symmetric_channels(ntuple(_ -> G([1, 1], [2]), 3)...).types) == [[3], [1, 1, 1]]

        # four structure constants: 1/(2 dim g) for every algebra; four d's of su(n)
        tetra(g, λ; T = Q, kw...) = contract_diagram([v => λ for v in TETRAHEDRON], Dict(i => adjoint_irrep(g) for i in 1:6); T, kw...)
        for g in (SU(2), SU(3), SU(4), SU(5), SO(7), SO(8), Sp(4), Sp(6), G_series(2), F_series(4))
            @test tetra(g, :antisymmetric) == 1 // (2 * dimension(g))
        end
        for n in 3:5
            @test tetra(SU(n), :symmetric) == (n^2 - 12) // (2 * (n^2 - 4) * (n^2 - 1))
        end
        # the whole array in the adapted basis; the number of f's must be even
        x = contract_diagram(TETRAHEDRON, Dict(i => o for i in 1:6); T = Q, channels = :symmetric)
        @test all(isodd(sum(Tuple(I))) == false || iszero(x[I]) for I in CartesianIndices(x))
        @test x[2, 2, 2, 2] == tetra(SU(3), :antisymmetric) == tetra(SU(3), Partition(1, 1, 1))
        U = Float64.(symmetric_channels(o, o, o).U)
        y = contract_diagram(TETRAHEDRON, Dict(i => o for i in 1:6))
        @test Float64.(x) ≈ [sum(U[J[1], I[1]] * U[J[2], I[2]] * U[J[3], I[3]] * U[J[4], I[4]] * y[J] for J in CartesianIndices(y))
                             for I in CartesianIndices(y)]
        @test contract_diagram(TETRAHEDRON, Dict(i => o for i in 1:6); channels = :symmetric) ≈ Float64.(x)
        # irreps with several channels of one type, and floating-point selection by type
        irr = Dict(1 => t8, 2 => t8, 3 => t8, 4 => o, 5 => o, 6 => o)
        @test contract_diagram(TETRAHEDRON, irr; channels = :symmetric) ≈
              Float64.(contract_diagram(TETRAHEDRON, irr; T = Q, channels = :symmetric))
        @test tetra(SU(3), :symmetric; T = Float64) ≈ -3 / 80
        @test tetra(SU(3), :symmetric; T = BigFloat) ≈ big(-3) / 80 rtol = 1e-60
        fl = contract_diagram(TETRAHEDRON, irr; channels = :symmetric, normalized = false)
        @test sqrt.(fl.scale2) .* fl.value ≈ contract_diagram(TETRAHEDRON, irr; channels = :symmetric)
        raw = contract_diagram(TETRAHEDRON, Dict(i => o for i in 1:6); T = Q, channels = :symmetric, normalized = false)
        mod = contract_diagram(TETRAHEDRON, Dict(i => o for i in 1:6); T = P, channels = :symmetric, normalized = false)
        @test mod.value == residue.(raw.value) && mod.scale2 == residue.(raw.scale2)

        θ = [(1, 2, 3), (1, 2, 3)]
        d8, d27 = Dict(i => o for i in 1:3), Dict(i => t8 for i in 1:3)
        @test contract_diagram([(1, 2, 3) => 2, (1, 2, 3)], d8; T = Q, channels = :symmetric)[1] == 0
        @test_throws ArgumentError contract_diagram([v => :symmetric for v in θ], d27; T = Q)          # two channels
        @test_throws ArgumentError contract_diagram([v => :antisymmetric for v in θ], Dict(i => q for i in 1:3) |> d -> merge(d, Dict(3 => o)); T = Q)
        @test_throws ArgumentError contract_diagram([v => :other for v in θ], d8; T = Q)
        @test_throws ArgumentError contract_diagram([v => :symmetric for v in θ], Dict(1 => q, 2 => qb, 3 => o); T = Q)
        @test_throws ArgumentError contract_diagram(θ, d8; channels = :other)
    end

    @testset "SqrtRational arithmetic" begin
        x, y = SqrtRational(-1, 1 // 2), SqrtRational(1, 9 // 4)
        @test x * x == SqrtRational(1 // 2) && x * y == SqrtRational(-1, 9 // 8) && x / x == SqrtRational(1)
        @test x^2 == SqrtRational(1 // 2) && x^3 == x * x * x && x^-1 == inv(x) && SqrtRational(0)^0 == one(SqrtRational)
        @test 2 * x == SqrtRational(-1, 2 // 1) && y / 3 == SqrtRational(1 // 2) && abs(x) == -x
        @test string(y) == "3/2" && string(x) == "-√(1/2)" && string(SqrtRational(-2)) == "-2"
        @test x * x == 1 // 2 && hash(x * x) == hash(1 // 2) && x != 1
        @test_throws DivideError inv(SqrtRational(0))
    end
end

end # module
