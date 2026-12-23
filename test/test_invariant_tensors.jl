# Invariant tensors and their contraction through TensorKit, checked against contractions of
# explicit Clebsch–Gordan arrays.
module InvariantTensorTests

using Test, LinearAlgebra
import Kiwi
using Kiwi: Irrep, SU, Sp, G_series, U1, ProductAlgebra, ProductIrrep, adjoint_irrep, conjugate,
            dimension, quadratic_casimir, dynkin_index, dual_coxeter_number, nsymbol, onej, twoj,
            threej, fsymbol, generators, fusion_tensor, tensorkit_space, tensorkit_sector,
            fusion_vertex, invariant_vertex, cup_tensor, generator_tensor, f_tensor, d_tensor,
            ninej, contract_diagram
using TensorKit

arr(t) = convert(Array, t)
r2(j) = Irrep(SU(2), [Int(2j)])

function ninej_dense(a, b, e, c, d, f, g, h, J)
    t1, t2, t3, t4, t5, t6 = (fusion_tensor(x...) for x in
        ((a, b, e), (c, d, f), (e, f, J), (a, c, g), (b, d, h), (g, h, J)))
    @tensor x[m1 m2 m3 n1 n2 n3] := ((t1[a b e m1] * t3[e f J m3]) * (t4[a c g n1] * t6[g h J n3])) *
                                    (t2[c d f m2] * t5[b d h n2])
    return x ./ dimension(J)
end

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
        @test dim(tensorkit_space(Kiwi.tensor_product(o, o))) == 64
        @test space(cup_tensor(q)) == (tensorkit_space(q) ⊗ tensorkit_space(qb) ← one(tensorkit_space(q)))
    end

    @testset "Generators, f and d" begin
        for r in (q, qb, o, Irrep(SU(3), 2, 1), r2(1 // 2), Irrep(Sp(4), 1, 0), Irrep(Sp(4), 0, 1),
                  Irrep(G_series(2), 1, 0), Irrep(Kiwi.SO(7), 0, 0, 1))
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
            idx, s = Kiwi._simple_root_vectors(g, Float64)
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

    @testset "9j symbols" begin
        # su(2) against dense contraction; {1 1 1; 1 1 1; 1 1 0} is ±{6j}/3 with |6j| = 1/6
        J = 0:(1 // 2):1
        tri(a, b, c) = abs(a - b) <= c <= a + b && isinteger(a + b + c)
        for a in J, b in J, e in J, c in J, d in J, f in J, g in J, h in J, k in J
            tri(a, b, e) && tri(c, d, f) && tri(e, f, k) && tri(a, c, g) && tri(b, d, h) && tri(g, h, k) || continue
            js = r2.((a, b, e, c, d, f, g, h, k))
            isapprox(ninej(js...), ninej_dense(js...); atol = 1e-12) || @test js === nothing
        end
        @test abs(only(ninej(r2.((1, 1, 1, 1, 1, 1, 1, 1, 0))...))) ≈ 9 / 18
        for js in (ntuple(_ -> o, 9), (q, qb, o, qb, q, o, o, o, o), (q, q, qb, o, qb, qb, q, o, o))
            x = ninej(js...)
            y = ninej_dense(js...)
            @test size(x) == size(y) && isapprox(x, y; atol = 1e-12)
        end
        # unitarity over all intermediate irreps
        es = [Irrep(SU(3), l) for l in keys(Kiwi._fusion_rules(o, o))]
        s = zeros(2, 2)
        for g in es, h in es
            x = ninej(o, o, o, o, o, o, g, h, o)
            isempty(x) || (X = reshape(x[1, 1, :, :, :, :], 2, :); s += X * X')
        end
        @test s ≈ I
        @test size(ninej(q, q, o, q, q, o, o, o, o)) == (0, 0, 2, 0, 0, 2)
        # j₄ = 0 reduces to an F-symbol up to phases
        z = r2(0)
        x = ninej(r2(1), r2(1), r2(1), r2(1), z, r2(1), r2(1), r2(1), r2(1))
        @test abs(only(x)) ≈ abs(only(fsymbol(r2(1), r2(1), r2(1), r2(1), r2(1), r2(1))))
    end

    @testset "Product algebras" begin
        G = ProductAlgebra(SU(3), SU(2), U1(:Y))
        Q, D = G([1, 0], [1], 1 // 6), G([0, 0], [1], 1 // 2)
        U = G([1, 0], [0], 2 // 3)
        x = only(ninej(Q, conjugate(Q), G([1, 1], [2], 0), conjugate(Q), Q, G([1, 1], [2], 0),
                       G([1, 1], [0], 0), G([1, 1], [0], 0), G([1, 1], [0], 0))[1, 1, 1, 1, 1, 1])
        y = ninej(q, qb, o, qb, q, o, o, o, o)[1] * ninej(r2.((1 // 2, 1 // 2, 1, 1 // 2, 1 // 2, 1, 0, 0, 0))...)[1]
        @test x ≈ y
        # the Yukawa invariant is normalized
        yuk = contract_diagram([(:u, :q, :d), (:u, :q, :d)], (u = U, q = conjugate(Q), d = conjugate(D)))
        @test abs(only(yuk)) ≈ 1
    end

    @testset "Diagrams" begin
        # Θ graph: the invariants are orthonormal, up to the phase of the conjugate vertex
        θ = contract_diagram([(1, 2, 3), (1, 2, 3)], Dict(i => o for i in 1:3))
        @test θ * θ' ≈ I
        # every joining is Z_a: tetrahedron of octets against dense arrays
        Θ, Z = threej(o, o, o), twoj(o)
        @tensor Θ1[a, b, c, m] := Θ[i, b, c, m] * Z[a, i]
        @tensor Θ2[a, b, c, m] := Θ1[a, i, c, m] * Z[b, i]
        @tensor Θ3[a, b, c, m] := Θ2[a, b, i, m] * Z[c, i]
        @tensor tet[k, l, m, n] := (Θ[a, b, c, k] * Θ1[a, e, f, l]) * (Θ2[b, f, d, m]) * Θ3[c, d, e, n]
        x = contract_diagram([(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)], Dict(i => o for i in 1:6))
        @test size(x) == (2, 2, 2, 2) && isapprox(x, tet; atol = 1e-12)
        # 3's and 3̄'s, and pseudoreal irreps, where the ends of an edge matter
        for (a, b, c) in ((q, qb, o), (r2(1 // 2), r2(1 // 2), r2(1)), (r2(1 // 2), r2(1), r2(3 // 2)))
            T1, T2 = threej(a, b, c), threej(conjugate(a), conjugate(b), conjugate(c))
            Za, Zb, Zc = twoj(a), twoj(b), twoj(c)
            @tensor v[m, n] := T1[i, j, k, m] * Za[i, x] * Zb[j, y] * Zc[k, z] * T2[x, y, z, n]
            @test contract_diagram([(:a, :b, :c), (:a, :b, :c)], (; a, b, c)) ≈ v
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
        y = contract_diagram([(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)], Dict(i => o for i in 1:6); T = BigFloat)
        @test y isa Array{BigFloat, 4}
    end
end

end # module
