# Invariant tensors and their contraction through TensorKit, checked against contractions of
# explicit Clebsch–Gordan arrays.
module InvariantTensorTests

using Test, LinearAlgebra
import LieKiwi
using LieKiwi: Irrep, SU, Sp, G_series, U1, ProductAlgebra, adjoint_irrep, conjugate,
            dimension, quadratic_casimir, dynkin_index, dual_coxeter_number, nsymbol, onej, twoj,
            threej, generators, fusion_tensor, tensorkit_space, tensorkit_sector,
            fusion_vertex, invariant_vertex, cup_tensor, generator_tensor, f_tensor, d_tensor,
            ninej, contract_diagram
using TensorKit

arr(t) = convert(Array, t)
r2(j) = Irrep(SU(2), [Int(2j)])

const o = Irrep(SU(3), 1, 1)
const q = Irrep(SU(3), 1, 0)
const qb = Irrep(SU(3), 0, 1)

@testset "Invariant tensors (TensorKit)" begin
    @testset "Vertices and cups" begin
        for (a, b, c) in ((o, o, o), (q, qb, o), (q, q, qb), (r2(1 // 2), r2(1), r2(1 // 2)), (r2(3 // 2), r2(1 // 2), r2(1)))
            C = fusion_tensor(a, b, c)
            Θ = threej(a, b, conjugate(c))
            for μ in 1:nsymbol(a, b, c)
                @test arr(fusion_vertex(a, b, c, μ)) ≈ C[:, :, :, μ]
                @test arr(invariant_vertex(a, b, conjugate(c), μ)) ≈ Θ[:, :, :, μ]
            end
            @test arr(fusion_vertex(a, b, c, :)) ≈ C
            @test arr(invariant_vertex(a, b, conjugate(c), :)) ≈ Θ
        end
        @test arr(fusion_vertex(o, o, o, [0.6, 0.8])) ≈ 0.6 * fusion_tensor(o, o, o)[:, :, :, 1] + 0.8 * fusion_tensor(o, o, o)[:, :, :, 2]
        for a in (q, o, r2(1 // 2), r2(1), Irrep(Sp(4), 1, 0))
            @test arr(cup_tensor(a)) ≈ twoj(a)
            @test arr(cup_tensor(conjugate(a))) ≈ onej(a) * transpose(arr(cup_tensor(a)))
        end
        @test_throws ArgumentError fusion_vertex(o, o, o)        # needs a label
        @test_throws ArgumentError fusion_vertex(o, o, o, 3)
        @test_throws ArgumentError fusion_vertex(q, q, q)        # not in the product
        @test_throws ArgumentError fusion_vertex(q, r2(1), q)
        @test dim(tensorkit_space(LieKiwi.tensor_product(o, o))) == 64
        @test space(cup_tensor(q)) == (tensorkit_space(q) ⊗ tensorkit_space(qb) ← one(tensorkit_space(q)))
    end

    @testset "Generators, f and d" begin
        for r in (q, qb, o, Irrep(SU(3), 2, 1), r2(1 // 2), Irrep(Sp(4), 1, 0), Irrep(Sp(4), 0, 1),
                  Irrep(G_series(2), 1, 0), Irrep(LieKiwi.SO(7), 0, 0, 1))
            g = r.algebra
            t = generator_tensor(r)
            f = f_tensor(g)
            V, A = tensorkit_space(r), tensorkit_space(adjoint_irrep(g))
            @test t * t' ≈ Float64(quadratic_casimir(r)) * id(V)
            @tensor I2[a; b] := conj(t[x; a y]) * t[x; b y]
            @test I2 ≈ Float64(dynkin_index(r)) * id(A)
            @test f * f' ≈ dual_coxeter_number(g) * id(A)
            # representation property: [x, y]·v = x·(y·v) − y·(x·v)
            @tensor lhs[w; x y v] := f[z; x y] * t[w; z v]
            @tensor rhs[w; x y v] := t[w; x u] * t[u; y v] - t[w; y u] * t[u; x v]
            @test lhs ≈ rhs
            # the simple root vectors act as multiples of the Eᵢ
            idx, s = LieKiwi._simple_root_vectors(g, Float64)
            E = generators(r)[1]
            @test s[1] > 0
            @test all(i -> arr(t)[:, idx[i], :] ≈ s[i] * E[i], eachindex(idx))
        end
        @test iszero(norm(generator_tensor(Irrep(SU(3), 0, 0))))
        for n in (3, 4)
            d, f = d_tensor(SU(n)), f_tensor(SU(n))
            A = tensorkit_space(adjoint_irrep(SU(n)))
            @test d * d' ≈ (n^2 - 4) / n * id(A)
            @test d ≈ permute(d, ((1,), (3, 2)))
            @test f ≈ -permute(f, ((1,), (3, 2)))
            @test norm(d * f') < 1e-10
        end
        # {x, y} v = (trace part) + d(x, y)·v
        t, d = generator_tensor(q), d_tensor(SU(3))
        @tensor anti[w; x y v] := t[w; x u] * t[u; y v] + t[w; y u] * t[u; x v]
        @tensor tr[x y] := anti[v; x y v]
        @tensor rhs[w; x y v] := d[z; x y] * t[w; z v] + tr[x y] * id(tensorkit_space(q))[w; v] / 3
        @test anti ≈ rhs
        @test_throws ArgumentError d_tensor(SU(2))
        @test_throws ArgumentError d_tensor(G_series(2))
    end

    @testset "TensorKit against recoupling" begin
        # the two methods of contract_diagram share no code beyond the symbols
        h = r2(1 // 2)
        G = ProductAlgebra(SU(2), U1(:Y))
        K33 = [(1, 2, 3), (4, 5, 6), (7, 8, 9), (1, 4, 7), (2, 5, 8), (3, 6, 9)]
        tet = [(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)]
        for (vs, irr) in (
                (K33, Dict(1 => q, 2 => qb, 3 => o, 4 => qb, 5 => q, 6 => o, 7 => o, 8 => o, 9 => o)),
                (tet, Dict(1 => o, 2 => o, 3 => o, 4 => q, 5 => qb, 6 => q)),
                (tet, Dict(1 => r2(1), 2 => h, 3 => h, 4 => r2(1), 5 => h, 6 => h)),
                (tet, Dict(1 => G([2], 0), 2 => G([1], 1 // 6), 3 => G([1], -1 // 6),
                           4 => G([2], 0), 5 => G([1], -1 // 6), 6 => G([1], 1 // 6))))
            x = contract_diagram(vs, irr; method = :tensorkit)
            y = contract_diagram(vs, irr; method = :recoupling)
            @test size(x) == size(y) && isapprox(x, y; atol = 1e-12)
        end
        @test_throws ArgumentError contract_diagram(tet, Dict(i => o for i in 1:6); method = :tensorkit, T = Rational{BigInt})
        # channels adapted to permutations: free, by number and by type
        x, y = (contract_diagram([tet[1] => :antisymmetric, tet[2], tet[3] => 2, tet[4]], Dict(i => o for i in 1:6);
                                 channels = :symmetric, method) for method in (:tensorkit, :recoupling))
        @test x ≈ y && maximum(abs, y) > 1e-3
        # open legs: self-energies with f or d at either end are diagonal, 1/8 of the loop
        loop = contract_diagram([(:x, :a, :b), (:y, :a, :b)], (x = o, y = o, a = o, b = o); channels = :symmetric)
        @test size(loop) == (2, 2) && norm(loop[1, 2]) < 1e-12 && norm(loop[2, 1]) < 1e-12
        ff = contract_diagram([(:x, :a, :b) => :antisymmetric, (:y, :a, :b) => :antisymmetric], (x = o, y = o, a = o, b = o))
        @test loop[2, 2] ≈ ff && norm(ff) ≈ norm(loop[1, 1]) ≈ 1 / sqrt(8)
        # f and d are the antisymmetric and symmetric channels of three adjoints
        Z = cup_tensor(o)
        for (t, λ) in ((f_tensor(SU(3)), :antisymmetric), (d_tensor(SU(3)), :symmetric))
            v = invariant_vertex(o, o, o, λ)
            @tensor w[a b; c] := v[a b k] * conj(Z[c k])          # v with its last leg turned
            @test abs(dot(w, t')) ≈ norm(w) * norm(t)
        end
    end

    @testset "Diagrams" begin
        # Θ graph: the invariants are orthonormal, up to the phase of the conjugate vertex
        θ = contract_diagram([(1, 2, 3), (1, 2, 3)], Dict(i => o for i in 1:3); method = :tensorkit)
        @test θ * θ' ≈ I
        # every joining is Z_a: tetrahedron of octets against dense arrays
        Θ, Z = threej(o, o, o), twoj(o)
        @tensor Θ1[a, b, c, m] := Θ[i, b, c, m] * Z[a, i]
        @tensor Θ2[a, b, c, m] := Θ1[a, i, c, m] * Z[b, i]
        @tensor Θ3[a, b, c, m] := Θ2[a, b, i, m] * Z[c, i]
        @tensor tet[k, l, m, n] := (Θ[a, b, c, k] * Θ1[a, e, f, l]) * (Θ2[b, f, d, m]) * Θ3[c, d, e, n]
        x = contract_diagram([(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)], Dict(i => o for i in 1:6); method = :tensorkit)
        @test size(x) == (2, 2, 2, 2) && isapprox(x, tet; atol = 1e-12)
        # 3's and 3̄'s, and pseudoreal irreps, where the ends of an edge matter
        for (a, b, c) in ((q, qb, o), (r2(1 // 2), r2(1 // 2), r2(1)), (r2(1 // 2), r2(1), r2(3 // 2)))
            T1, T2 = threej(a, b, c), threej(conjugate(a), conjugate(b), conjugate(c))
            Za, Zb, Zc = twoj(a), twoj(b), twoj(c)
            @tensor v[m, n] := T1[i, j, k, m] * Za[i, x] * Zb[j, y] * Zc[k, z] * T2[x, y, z, n]
            @test contract_diagram([(:a, :b, :c), (:a, :b, :c)], (; a, b, c); method = :tensorkit) ≈ v
        end
        # open legs: the self energy is proportional to the cup
        se = contract_diagram([(:x, :a, :b) => 1, (:y, :a, :b) => 1], (x = o, y = o, a = q, b = qb); open = [:y, :x])
        @test se isa AbstractTensorMap
        c = cup_tensor(o)
        @test se ≈ (dot(c, se) / dot(c, c)) * c
        @test norm(se) ≈ 1 / sqrt(8)
        # tensors as vertices, with any number of legs; tadpoles
        cap4 = permute(cup_tensor(q) ⊗ cup_tensor(q), ((1, 3, 2, 4), ()))
        @test contract_diagram([(:a, :b, :c, :d) => cap4, (:c, :d, :a, :b) => cap4],
                               (a = q, b = q, c = qb, d = qb)) ≈ 9
        @test abs(contract_diagram([(:a, :a) => cup_tensor(q)], (a = q,))) ≈ 3
        @test_throws ArgumentError contract_diagram([(:a, :b, :c)], (a = q, b = q))
        @test_throws ArgumentError contract_diagram([(:a, :a, :a)], (a = q,))
        @test_throws ArgumentError contract_diagram([(:a, :b) => 1], (a = q, b = qb))
        @test_throws Exception contract_diagram([(:a, :b) => cup_tensor(q)], (a = q, b = q))
    end

    @testset "BigFloat" begin
        j = r2.((1, 1, 2, 1, 1, 2, 2, 2, 2))
        x = only(ninej(j...; T = BigFloat))
        # 9j recoupling coefficients are square roots of rationals: (5/6)²/25
        @test abs(x^2 - big(1) / 36) < 1e-65
        @test Float64(x) ≈ only(ninej(j...))
        t = generator_tensor(o; T = BigFloat)
        @test norm(t * t' - 3 * id(BigFloat, tensorkit_space(o; T = BigFloat))) < 1e-60
        y = contract_diagram([(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)], Dict(i => o for i in 1:6); T = BigFloat, method = :tensorkit)
        z = contract_diagram([(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)], Dict(i => o for i in 1:6); T = Rational{BigInt})
        @test y isa Array{BigFloat, 4} && maximum(abs, y - BigFloat.(z)) < 1e-60
    end
end

end # module
