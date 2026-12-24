# Real forms: classification, K-branching, the Cartan involution, conjugation and conjugate edges.
module RealFormTests

using Test, LinearAlgebra
using LieKiwi

const Q = Rational{BigInt}
const A1A1 = SU(2) × SU(2)
near0(x) = eltype(x) <: Union{Float64, ComplexF64} ? norm(x) < 1e-9 : all(iszero, x)
# dimension labels with multiplicities
labels(X) = sort([(dimension_label(R), Int(m)) for (R, m) in X.components])
dim(X) = isempty(X.components) ? 0 : dimension(X)
basis_irrep(g, i) = Irrep(g, [Int(i == j) for j in 1:lie_rank(g)])

@testset "Real forms" begin
    simple = [[A_series(n) for n in 1:7]; [B_series(n) for n in 2:6]; [C_series(n) for n in 2:6];
              [D_series(n) for n in 3:7]; G_series(2); F_series(4); [E_series(n) for n in 6:8]]

    @testset "classification" begin
        count_forms(g) = (n = g.rank; Dict(:A => n == 1 ? 2 : div(n + 1, 2) + 2 + isodd(n), :B => n + 1,
                                            :C => div(n, 2) + 2, :D => n == 4 ? 5 : n + 2, :G => 2, :F => 3,
                                            :E => get(Dict(6 => 5, 7 => 4, 8 => 3), n, 0))[g.series])
        for g in simple
            forms = real_forms(g)
            @test length(forms) == length(unique(forms)) == count_forms(g)
            @test count(is_compact, forms) == 1 && is_compact(forms[1])
            @test count(is_split, forms) == 1
            for rf in forms
                @test RealForm(g, rf.name) == RealForm(g, string(rf)) == rf
                @test complexification(rf) == g
                m = match(r"^s[uop]\((\d+),(\d+)\)$", string(rf))
                m === nothing || @test real_rank(rf) == parse(Int, m[2])          # su(p,q), so(p,q), sp(p,q)
            end
        end
        ranks(g) = [real_rank(rf) for rf in real_forms(g)[2:end]]
        @test ranks.([G_series(2), F_series(4), E_series(6), E_series(7), E_series(8)]) ==
              [[2], [4, 1], [6, 4, 2, 2], [7, 4, 3], [8, 4]]
        @test real_rank(RealForm(SU(8), "su*(8)")) == 3
        @test real_rank.([RealForm(SO(10), :sostar10), RealForm(SO(12), :sostar12)]) == [2, 3]

        # character dim p − dim k = (dim g_ℂ) − 2 dim k
        δ(rf) = (c = cartan_decomposition(rf); dim(c.p) - dim(c.k))
        for g in simple, rf in real_forms(g)
            lie_rank(g) <= 5 || g.series in (:E, :F) || continue
            c = cartan_decomposition(rf)
            @test dim(c.k) + dim(c.p) == dimension(g) && dim(c.k) == dimension(maximal_compact(rf))
            m = match(r"^[EFG]\d\((-?\d+)\)$", string(rf))
            m === nothing || @test δ(rf) == parse(Int, m[1])         # E7(7), E7(-5), …
            is_split(rf) && @test δ(rf) == lie_rank(g)
        end
        @test δ(RealForm(SU(5), "su(3,2)")) == 2 * 3 * 2 - 12
        @test δ(RealForm(SU(6), "su*(6)")) == -7
        @test δ(RealForm(SO(10), "so*(10)")) == -5
        @test δ(RealForm(SO(11), "so(7,4)")) == 28 - 27
        @test δ(RealForm(Sp(8), "sp(3,1)")) == 12 - 24
        @test δ(RealForm(SO(10), "so(7,3)")) == 21 - 24

        @test RealForm(SO(12), :so10_2) == RealForm(SO(12), "so(2,10)") == RealForm(SO(12), :so2_10)
        @test RealForm(SO(12), :so10_2).name == :so10_2 && RealForm(Sp(10), "sp(10,R)").name == :sp10R
        @test RealForm(SU(2), :su11) == RealForm(SU(2), :sl2R)
        @test RealForm(E_series(7), "E7(-5)") == RealForm(E_series(7), :E7_m5)
        @test RealForm(SU(3), :compact) == real_forms(SU(3))[1]
        @test RealForm(SO(8), :sostar8) != RealForm(SO(8), :so62)      # isomorphic by triality
        @test_throws ArgumentError RealForm(SU(4), :su33)
        @test_throws ArgumentError real_forms(SU(2) × U1())
    end

    @testset "products and complex algebras" begin
        @test length(real_forms(A1A1)) == 4                            # as for so(4)
        so31 = RealForm(A1A1, :so31)
        @test so31 == RealForm(A1A1, "sl(2,C)") && real_rank(so31) == 1 && !is_split(so31)
        @test maximal_compact(so31) == SU(2)
        @test labels(cartan_decomposition(so31).p) == [("3", 1)]
        @test satake_diagram(so31) == (painted = Int[], arrows = [(1, 2)])
        @test RealForm(A1A1, :so22) == RealForm(SU(2), :sl2R) × RealForm(SU(2), :sl2R)
        @test RealForm(A1A1, :so4) == RealForm(A1A1, :compact)
        # the exchanged factors need not be neighbours
        G = SU(3) × SU(2) × SU(3)
        rf = only(filter(r -> string(r) == "sl(3,C) × sl(2,R)", real_forms(G)))
        @test dimension(maximal_compact(rf)) == 9
        @test labels(decompose(G([1, 0], [1], [1, 0]), k_embedding(rf))) ==
              labels(decompose(G([1, 0], [1], [0, 0]), k_embedding(rf)) ⊗
                     decompose(G([1, 0], [0], [0, 0]), k_embedding(rf)))
    end

    @testset "K-types" begin
        e = k_embedding(RealForm(E_series(7), :E7_7))
        @test LieKiwi.target(e) == SU(8)
        @test decompose(basis_irrep(E_series(7), 6), e) ==
              Rep(SU(8), basis_irrep(SU(8), 2) => 1, basis_irrep(SU(8), 6) => 1)
        @test decompose(adjoint_irrep(E_series(7)), e) ==
              Rep(SU(8), adjoint_irrep(SU(8)) => 1, basis_irrep(SU(8), 4) => 1)
        c = cartan_decomposition(RealForm(E_series(8), :E8_8))
        @test maximal_compact(RealForm(E_series(8), :E8_8)) == SO(16)
        @test c.k == Rep(adjoint_irrep(SO(16))) && dimension(only(keys(c.p.components))) == 128
        c = cartan_decomposition(RealForm(SO(6), :so42))
        K = maximal_compact(RealForm(SO(6), :so42))
        @test c.k == K([2], [0], 0) + K([0], [2], 0) + ProductRep(K([0], [0], 0))
        @test c.p == K([1], [1], 2) + K([1], [1], -2)                  # charge normalized to 2
    end

    # The K-embedding and the Satake diagram are tabulated independently of the Vogan diagram, which
    # determines θ.
    @testset "consistency of the tables" begin
        for g in simple, rf in real_forms(g)
            C = cartan_matrix(g)
            n = lie_rank(g)
            black, arrows = satake_diagram(rf)
            ω = [basis_irrep(g, i) for i in 1:n]
            # Conjugation permutes the fundamental weights: white nodes along the arrows, black
            # nodes by the duality of the compact algebra they form.
            π = collect(1:n)
            for (i, j) in arrows
                π[i], π[j] = j, i
            end
            left = copy(black)
            while !isempty(left)
                comp = [popfirst!(left)]
                for i in comp, j in copy(left)
                    C[i, j] != 0 && (push!(comp, j); filter!(!=(j), left))
                end
                h, perm = LieKiwi._identify_cartan(C[comp, comp])
                for i in 1:lie_rank(h)
                    j = findfirst(==(1), conjugate(basis_irrep(h, i)).dynkin_labels)
                    π[comp[perm[i]]] = comp[perm[j]]
                end
            end
            @test [conjugate(rf, r) for r in ω] == ω[π]
            # An irrep with V̄ ≅ V has the type of the irrep of the compact algebra of black nodes with the
            # same highest weight.
            c = C[black, black] \ ones(length(black))                       # ρ^∨ of the black nodes
            for i in 1:n
                λ = π[i] == i ? ω[i] : Irrep(g, ω[i].dynkin_labels + ω[π[i]].dynkin_labels)
                @test reality_type(rf, λ) == (-1)^round(Int, 2 * dot(c, λ.dynkin_labels[black]))
                π[i] == i || @test reality_type(rf, ω[i]) == 0
            end
        end
        for g in (SU(2), SU(4), SU(5), SO(5), SO(7), SO(8), SO(10), Sp(6), G_series(2), F_series(4)), rf in real_forms(g)
            adj = adjoint_irrep(g)
            c = cartan_decomposition(rf)
            # Θ fixes the highest root vector, so it is −θ if that is in p
            @test abs(tr(cartan_involution(rf, adj))) ≈ abs(dim(c.k) - dim(c.p)) atol = 1e-9
            is_compact(rf) && continue
            # the centralizer in p of a generic element of p has the dimension of the real rank
            p = generators(rf, basis_irrep(g, g.series == :F ? 4 : 1)).p
            X = sum(sqrt(j) * sin(3j) * Matrix(Y) for (j, Y) in enumerate(p))
            @test length(p) - rank(reduce(hcat, [vec(X * Y - Y * X) for Y in p]); rtol = 1e-9) == real_rank(rf)
        end
        # K-types against the commutant of the explicit matrices of K
        for (g, name, l) in ((SU(3), :sl3R, [1, 1]), (SU(4), :sl4R, [0, 1, 0]), (SU(4), :sustar4, [0, 1, 0]),
                             (SO(8), :so53, [1, 0, 0, 0]), (SU(4), :su22, [0, 1, 0]), (G_series(2), :G2_2, [1, 0]))
            rf = RealForm(g, name)
            k = Matrix.(generators(rf, Irrep(g, l)).k)
            d = size(k[1], 1)
            comm = reduce(vcat, [kron(I(d), X) - kron(transpose(X), I(d)) for X in k])
            @test d^2 - rank(comm; rtol = 1e-9) == sum(m^2 for m in values(decompose(Irrep(g, l), k_embedding(rf)).components))
        end
    end

    @testset "generators, conjugation and forms" begin
        function check(rf, R, T)
            k, p = generators(rf, R; T)
            gram = LieKiwi._gram(R, T)
            @test length(k) == dimension(maximal_compact(rf))
            @test length(k) + length(p) == dimension(complexification(rf))
            @test all(X -> near0(gram * X + X' * gram), k) && all(X -> near0(gram * X - X' * gram), p)
            Θ = cartan_involution(rf, R; T)
            twisted = LieKiwi._twist(rf, R)
            kt, pt = generators(rf, twisted; T)
            @test all(near0(Θ * X - Y * Θ) for (X, Y) in zip(k, kt))
            @test all(near0(Θ * X + Y * Θ) for (X, Y) in zip(p, pt))
            @test near0(cartan_involution(rf, twisted; T) * Θ - I)

            R̄ = conjugate(rf, R)
            M = conjugation_map(rf, R; T)
            kc, pc = generators(rf, R̄; T)
            @test all(near0(M * conj(X) - Y * M) for (X, Y) in zip([k; p], [kc; pc]))
            @test near0(M' * LieKiwi._gram(R̄, T) * M - gram)                                    # unitary
            if R̄ == conjugate(R)
                H, (a, b) = hermitian_form(rf, R; T)
                @test all(X -> near0(X' * H + H * X), [k; p]) && near0(H - H') && a + b == dimension(R)
            else
                @test_throws ArgumentError hermitian_form(rf, R; T)
            end
            t = reality_type(rf, R)
            if t == 0
                @test_throws ArgumentError real_structure(rf, R; T)
            else
                J = real_structure(rf, R; T)
                @test near0(J * conj(J) - t * I)
            end
        end
        for (g, ls) in ((SU(2), ([1], [2])), (SU(3), ([1, 0], [2, 1])), (SU(4), ([1, 0, 0], [1, 1, 0])),
                        (SO(7), ([0, 0, 1],)), (Sp(4), ([1, 0], [1, 1])), (SO(10), ([0, 0, 0, 0, 1],)),
                        (G_series(2), ([1, 0],)), (F_series(4), ([0, 0, 0, 1],)), (E_series(6), ([1, 0, 0, 0, 0, 0],))),
            rf in real_forms(g), l in ls
            check(rf, Irrep(g, l), Float64)
            lie_rank(g) <= 3 && check(rf, Irrep(g, l), Q)
        end
        G = SU(3) × SU(2) × SU(3)
        for rf in real_forms(G)[[1, 5, end - 1, end]], T in (Float64, Q)
            check(rf, G([1, 0], [1], [0, 0]), T)
            check(rf, G([1, 0], [0], [0, 1]), T)
        end
        @test hermitian_form(RealForm(SU(5), :su32), basis_irrep(SU(5), 1)).signature == (3, 2)
        @test sort(collect(hermitian_form(RealForm(SO(7), :so52), basis_irrep(SO(7), 1)).signature)) == [2, 5]
    end

    @testset "structure constants" begin
        for (rf, R, S) in ((RealForm(SU(3), :sl3R), Irrep(SU(3), 1, 0), Irrep(SU(3), 2, 1)),
                           (RealForm(SU(4), :su22), basis_irrep(SU(4), 1), basis_irrep(SU(4), 2)),
                           (RealForm(SU(4), :sustar4), basis_irrep(SU(4), 1), adjoint_irrep(SU(4))),
                           (RealForm(G_series(2), :G2_2), Irrep(G_series(2), 1, 0), Irrep(G_series(2), 0, 1)),
                           (RealForm(A1A1, :so31), A1A1([1], [1]), A1A1([1], [2])))
            (k, p), (k2, p2) = generators(rf, R), generators(rf, S)
            X, Y = [k; p], [k2; p2]
            nk, n = length(k), length(X)
            B = reduce(hcat, [vec(Matrix(x)) for x in X])
            inv_ = pinv([real(B); imag(B)])
            ok = true
            for a in 1:n, b in 1:(a - 1)
                c = Matrix(X[a] * X[b] - X[b] * X[a])
                f = inv_ * [vec(real(c)); vec(imag(c))]                      # real structure constants
                ok &= near0(B * f - vec(c)) && near0(Y[a] * Y[b] - Y[b] * Y[a] - sum(f .* Y))
                ok &= near0((a <= nk) == (b <= nk) ? f[(nk + 1):end] : f[1:nk])   # θ-grading
            end
            @test ok
        end
    end

    @testset "spinors of so(p,q)" begin
        for N in 5:12, q in 0:div(N, 2)
            g, p = SO(N), N - q
            rf = q == 0 ? RealForm(g, :compact) : RealForm(g, "so($p,$q)")
            m = mod(p - q, 8)
            type = m in (0, 1, 7) ? 1 : m in (3, 4, 5) ? -1 : 0
            for i in (iseven(N) ? (lie_rank(g) - 1, lie_rank(g)) : (lie_rank(g),))
                @test reality_type(rf, basis_irrep(g, i)) == type
            end
            @test reality_type(rf, basis_irrep(g, 1)) == 1
        end
        so31, so22 = RealForm(A1A1, :so31), RealForm(A1A1, :so22)
        @test reality_type(so31, A1A1([1], [0])) == 0 && reality_type(so31, A1A1([1], [1])) == 1
        @test reality_type(so22, A1A1([1], [0])) == 1
        @test reality_type(RealForm(A1A1, :so4), A1A1([1], [0])) == -1
    end

    @testset "compact form" begin
        for (g, l) in ((SU(2), [1]), (SU(3), [2, 1]), (SO(7), [0, 0, 1]), (Sp(6), [1, 0, 0]), (SO(10), [0, 0, 0, 1, 0]))
            rf, R = RealForm(g, :compact), Irrep(g, l)
            @test conjugate(rf, R) == conjugate(R)
            @test conjugation_map(rf, R) ≈ transpose(twoj(R))
            @test reality_type(rf, R) == frobenius_schur_indicator(R)
            @test cartan_involution(rf, R) == I
            @test hermitian_form(rf, R).signature == (dimension(R), 0)
        end
    end
end

@testset "Diagrams with conjugate edges" begin
    so31 = RealForm(A1A1, :so31)
    s, d, V = A1A1([1], [0]), A1A1([0], [1]), A1A1([1], [1])

    @testset "Weyl spinors of so(3,1)" begin
        @test conjugate(so31, s) == d && conjugate(s) == s
        M = conjugation_map(so31, s)
        σ = LieKiwi._raw_threej(s, d, V, Float64)[1][:, :, :, 1]     # threej up to a factor
        σ ./= norm(σ)
        # the pairing ψ ψ̄ → V, as Hermitian matrices up to a change of basis of V
        N = [sum(σ[α, i, μ] * M[i, β] for i in 1:2) for α in 1:2, β in 1:2, μ in 1:4]
        pauli = [[1 0; 0 1], [0 1; 1 0], [0 -im; im 0], [1 0; 0 -1]]
        U = [tr(N[:, :, μ] * pauli[a]) / 2 for μ in 1:4, a in 1:4]
        @test abs(det(U)) > 1e-3
        Z = Matrix(first(LieKiwi._raw_twoj(V, Float64)))
        η = transpose(U) * Z * U                                         # the invariant of V ⊗ V
        @test η ≈ η[1, 1] * Diagonal([1, -1, -1, -1]) && abs(η[1, 1]) > 1e-3
        # one conjugate edge: tr σ^μ
        x = contract_diagram([(:s, :s, :V) => 1], (s = s, V = V); real_form = so31, conjugate_edges = [:s])
        @test x ≈ [tr(N[:, :, μ]) for μ in 1:4]
        @test x ≈ 2 * U[:, 1] && norm(x) > 0.1                          # tr(1) = 2, tr(σⁱ) = 0
        # an open diagram: (Z M σ), covariant under so(3,1) with θX on the second group
        r = contract_diagram([(:q, :z, :s) => 1, (:s, :d, :V) => 1], (q = s, z = A1A1([0], [0]), s = s, d = s, V = V);
                             real_form = so31, conjugate_edges = [:s], open = [:q, :d, :V, :z])
        @test size(r) == (2, 2, 4, 1)
        v = vec(r)
        gens(R) = generators(so31, R)
        action(a, b, c) = kron(c, I(2), I(2)) + kron(I(4), b, I(2)) + kron(I(4), I(2), a)
        @test norm(v) ≈ 1 / sqrt(2)
        @test all(near0(action(a, b, c) * v) for (a, b, c) in zip(gens(s).k, gens(s).k, gens(V).k))
        @test all(near0(action(a, -b, -c) * v) for (a, b, c) in zip(gens(s).p, gens(s).p, gens(V).p))
        # closed, exactly
        two = [(:s, :s, :V) => 1, (:V, :t, :t) => 1]
        y = contract_diagram(two, (s = s, V = V, t = s); T = Q, real_form = so31, conjugate_edges = [:s, :t])
        @test y isa SqrtRational && float(y)^2 ≈ norm(x)^4
        @test contract_diagram(two, (s = s, V = V, t = s); real_form = so31, conjugate_edges = [:s, :t]) ≈ float(y)
    end

    o, q = Irrep(SU(3), 1, 1), Irrep(SU(3), 1, 0)
    tetrahedron = [(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)]
    octets = Dict(i => o for i in 1:6)

    @testset "compact form" begin
        su3 = RealForm(SU(3), :su3)
        kw = (real_form = su3, conjugate_edges = [1, 4])
        @test contract_diagram(tetrahedron, octets; kw...) ≈ contract_diagram(tetrahedron, octets)
        @test contract_diagram(tetrahedron, octets; T = Q, kw...) == contract_diagram(tetrahedron, octets; T = Q)
        f = [v => :antisymmetric for v in tetrahedron]
        @test contract_diagram(f, octets; T = Q, kw...) == contract_diagram(f, octets; T = Q)
        @test contract_diagram(tetrahedron, octets; channels = :symmetric, kw...) ≈
              contract_diagram(tetrahedron, octets; channels = :symmetric)
        P = LieKiwi.Fp{LieKiwi._P61}
        a = contract_diagram(tetrahedron, octets; T = P, normalized = false, kw...)
        b = contract_diagram(tetrahedron, octets; T = P, normalized = false)
        @test a.value .^ 2 .* a.scale2 == b.value .^ 2 .* b.scale2
        # pseudoreal, where the order of the ends matters
        G = SU(2) × SU(3)
        u, w = G([1], [1, 0]), G([2], [0, 1])
        theta, rs = [(:a, :b, :c), (:b, :a, :c)], (a = u, b = u, c = w)
        @test contract_diagram(theta, rs; T = Q, real_form = RealForm(G, :compact), conjugate_edges = [:a, :b]) ==
              contract_diagram(theta, rs; T = Q)
        # coefficient vectors
        @test contract_diagram([(1, 2, 3) => [0.6, 0.8], (1, 2, 3) => 2], octets; kw..., conjugate_edges = [1]) ≈
              0.6 * contract_diagram([(1, 2, 3) => 1, (1, 2, 3) => 2], octets) +
              0.8 * contract_diagram([(1, 2, 3) => 2, (1, 2, 3) => 2], octets)
    end

    @testset "non-compact forms" begin
        # All edges between two vertices conjugated: the second vertex is the conjugate of the first, so
        # the Hermitian pairing of normalized invariants gives ±1.
        for name in (:su21, :sl3R, :su3)
            rf = RealForm(SU(3), name)
            x = contract_diagram([(1, 2, 3), (1, 2, 3)], Dict(i => q for i in 1:3); T = Q, real_form = rf,
                                 conjugate_edges = 1:3)
            @test abs.(Float64.(x)) ≈ [1;;]
            y = contract_diagram([(1, 2, 3), (1, 2, 3)], octets; real_form = rf, conjugate_edges = 1:3)
            @test y * y' ≈ I
        end
        # θ on the three legs of a vertex cancels, up to the normalization: Θ = −θ on the octet of su(2,1)
        su21 = RealForm(SU(3), :su21)
        @test contract_diagram(tetrahedron, octets; real_form = su21, conjugate_edges = [1, 2, 3]) ≈
              -contract_diagram(tetrahedron, octets)
        # a loop through one conjugate edge is Tr of θ: V_a ⊗ V_a* → 1 has trace (dim k − dim p)/dim
        z = Irrep(SU(3), 0, 0)
        for name in (:su21, :sl3R)
            rf = RealForm(SU(3), name)
            x = contract_diagram([(1, 2, 3), (1, 2, 3)], Dict(1 => o, 2 => o, 3 => z); T = Q, real_form = rf,
                                 conjugate_edges = [1])
            c = cartan_decomposition(rf)
            @test abs(float(only(x))) ≈ abs(dimension(c.k) - dimension(c.p)) / 8
        end
    end

    @testset "arguments" begin
        su21 = RealForm(SU(3), :su21)
        θ = [(1, 2, 3), (1, 2, 3)]
        bad(vertices; kw...) = @test_throws ArgumentError contract_diagram(vertices, octets; kw...)
        bad(θ; conjugate_edges = [1])                                                # no real form
        bad(θ; real_form = su21, conjugate_edges = [7])                              # no such edge
        bad([(1, 2, 3)]; real_form = su21, conjugate_edges = [1])                    # an open leg
        bad(θ; real_form = su21, conjugate_edges = [1], method = :tensorkit)
        bad(θ; real_form = so31, conjugate_edges = [1])                              # of another algebra
        bad([(1, 2, 2)]; T = Q, real_form = su21, conjugate_edges = [2])             # open legs are not exact
        bad([(1, 2, 2)]; real_form = su21, conjugate_edges = [2], open = [2])
        bad([(1, 2, 3) => 5, (1, 2, 3)]; real_form = su21, conjugate_edges = [1])    # no such channel
        @test contract_diagram(θ, octets; real_form = su21) == contract_diagram(θ, octets)
    end
end

end # module
