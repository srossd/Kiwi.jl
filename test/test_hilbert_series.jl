using Test
using LieKiwi

# expansion of ∏ 1/(1 - t^d) up to t^N
function geometric(ds, N)
    c = zeros(Int, N + 1)
    c[1] = 1
    for d in ds, n in d:N
        c[n + 1] += c[n - d + 1]
    end
    return GradedSeries(c)
end

@testset "Graded and Hilbert series" begin
    METHODS = (:ring, :pieces, :torus)
    adj3 = adjoint_irrep(SU(3))
    doublet = Irrep(SU(2), [1])

    @testset "GradedSeries" begin
        s = GradedSeries([1, 0, 2, -1])
        @test s isa GradedSeries{1, Int}
        @test (s[0], s[1], s[2], s[(3,)]) == (1, 0, 2, -1)
        @test degree_bound(s) == 3 && gradings(s) == (:t,)
        @test coefficients(s) == Dict(0 => 1, 2 => 2, 3 => -1)
        @test_throws ErrorException s[4]
        @test string(s) == "1 + 2 t^2 - t^3 + O(t^4)"
        @test s * s == GradedSeries([1, 0, 4, -2])
        @test s + 2 * s == 3 * s == s * 3
        @test s - s == GradedSeries([0, 0, 0, 0])
        @test truncate(s, 1) == GradedSeries([1, 0])
        @test degree_bound(truncate(s, 2) * s) == 2
        @test_throws ErrorException truncate(s, 5)
        @test hash(s) == hash(GradedSeries([1, 0, 2, -1]))

        # coefficients widen instead of overflowing
        x = GradedSeries([typemax(Int), 1])
        @test x * x isa GradedSeries{1, BigInt}
        @test (x * x)[0] == big(typemax(Int))^2
        @test x - x isa GradedSeries{1, Int}
        r = GradedSeries(Dict(0 => typemax(Int) * Rep(doublet)); up_to = 1)
        @test (r + r)[0][doublet] == 2 * big(typemax(Int))
        @test (r * r)[0][Irrep(SU(2), [2])] == big(typemax(Int))^2

        # representations, and integers as multiples of the trivial one
        v = GradedSeries(Dict(1 => Rep(doublet)); up_to = 3)
        @test (v * v)[2] == doublet ⊗ doublet
        @test dimension(v[2]) == 0
        @test (s * v)[3] == 2 * Rep(doublet)
        @test (s + v)[0] == Rep(Irrep(SU(2), [0]))

        # several variables; total degree with weights
        m = GradedSeries(Dict((0, 0) => 1, (1, -1) => 2); up_to = 2, grading = (:a, :b), degree_weights = (1, 0))
        @test m[1, -1] == m[(1, -1)] == 2 && m[2, 5] == 0
        @test string(m) == "1 + 2 a b^(-1) + O(total degree 3)"
        @test_throws ErrorException m[3, -3]
        @test_throws ErrorException m[1]
        @test_throws ErrorException m * GradedSeries(Dict((0, 0) => 1); up_to = 2)
        @test_throws ErrorException GradedSeries(Dict((1, -2) => 1); up_to = 2)
    end

    @testset "Plethystic exponential" begin
        for V in (adj3, Irrep(SO(5), [0, 1]), Irrep(G_series(2), [1, 0]))
            s = plethystic_exp([V => 1]; up_to = 5)
            @test s[0] == Rep(Irrep(V.algebra, zeros(Int, lie_rank(V.algebra))))
            @test all(n -> s[n] == symmetric_power(n, V), 1:5)
            f = plethystic_exp([(V => 1, :fermion)]; up_to = 5)
            @test all(n -> f[n] == antisymmetric_power(n, V), 1:5)
        end
        @test plethystic_exp([adj3 => 1]; up_to = 0)[0] == Rep(Irrep(SU(3), [0, 0]))

        # reducible generators, multiplicities, mixed degrees and statistics
        gens = [(2 * Rep(doublet) + Rep(Irrep(SU(2), [2])) => 1, :boson), (doublet => 2, :fermion), doublet => 3]
        s = plethystic_exp(gens; up_to = 6)
        @test s == plethystic_exp(gens; up_to = 6, method = :pieces)
        @test truncate(s, 4) == plethystic_exp(gens; up_to = 4)
        # dimensions: (1 + t²)² / ((1 - t)⁷ (1 - t³)²)
        dims = geometric(vcat(fill(1, 7), 3, 3), 6) * GradedSeries([1, 0, 2, 0, 1, 0, 0])
        @test all(n -> dimension(s[n]) == dims[n], 0:6)

        # products, with symbolic and fractional charges
        q = AffineCharge(:q)
        G = SU(2) × U1(:Q; charge_type = AffineCharge)
        gens = [G([1], q) => 1, (G([0], 1//2 - q) => 1, :fermion)]
        s = plethystic_exp(gens; up_to = 4)
        @test s == plethystic_exp(gens; up_to = 4, method = :pieces)
        @test s[2] == ProductRep(G([2], 2q)) + G([1], 1//2)
        for over in (:all, 1, 2)
            @test hilbert_series(gens; up_to = 4, over, method = :torus) == invariants(s; over)
        end
        G2 = SU(2) × U1(:Q)
        @test substitute(s, :q => 1//3; charge_type = Rational{Int}) ==
              plethystic_exp([G2([1], 1//3) => 1, (G2([0], 1//6) => 1, :fermion)]; up_to = 4)

        # u(1) alone
        u = U1(:Q)
        @test hilbert_series([U1Irrep(u, 1) => 1, U1Irrep(u, -1) => 1]; up_to = 6) == geometric([2], 6)

        @test_throws ErrorException plethystic_exp([adj3 => 0]; up_to = 2)
        @test_throws ErrorException plethystic_exp([adj3 => 1]; up_to = 2, method = :torus)
        @test_throws ErrorException plethystic_exp([(adj3 => 1, :anyon)]; up_to = 2)
        @test_throws ErrorException plethystic_exp([adj3 => 1, doublet => 1]; up_to = 2)
        @test_throws ErrorException plethystic_exp([adj3 => 1, adj3 => (1, 1)]; up_to = 2)
        @test_throws ErrorException plethystic_exp([-1 * Rep(adj3) => 1]; up_to = 2)
    end

    @testset "Known rings of invariants" begin
        cases = [([adjoint_irrep(SU(2)) => 1], [2]),
                 ([adjoint_irrep(SU(3)) => 1], [2, 3]),
                 ([adjoint_irrep(SU(4)) => 1], [2, 3, 4]),
                 ([Irrep(SU(2), [3]) => 1], [4]),                      # binary cubic
                 ([Irrep(SU(2), [4]) => 1], [2, 3]),                   # binary quartic
                 ([doublet => 1, doublet => 1], [2]),
                 ([2 * Rep(Irrep(SO(5), [1, 0])) => 1], fill(2, 3)),   # vectors of so(N)
                 ([3 * Rep(Irrep(SO(5), [1, 0])) => 1], fill(2, 6)),
                 ([2 * Rep(Irrep(SO(7), [1, 0, 0])) => 1], fill(2, 3)),
                 ([adjoint_irrep(G_series(2)) => 1], [2, 6])]
        for (gens, ds) in cases
            N = 8
            for method in METHODS
                @test hilbert_series(gens; up_to = N, method) == geometric(ds, N)
            end
            s = hilbert_series(gens; up_to = N)
            @test plethystic_log(s) == GradedSeries([count(==(n), ds) for n in 0:N])
            h = rational_hilbert_series(s)
            @test (numerator(h), denominator(h), verified_to(h)) == ([1], ds, N)
            @test is_palindromic(numerator(h))
        end
    end

    @testset "Covariants" begin
        # Kostant: covariants of type V are a free module over the invariants, with one
        # generator per zero weight of V, in the degrees of the generalized exponents
        for method in METHODS
            s = hilbert_series([adj3 => 1]; up_to = 7, covariant = adj3, method)
            @test s == geometric([2, 3], 7) * GradedSeries([0, 1, 1, 0, 0, 0, 0, 0])
        end
        s = hilbert_series([adj3 => 1]; up_to = 7, covariant = adj3)
        h = rational_hilbert_series(s; denominator = [2, 3])
        @test numerator(h) == [0, 1, 1] && is_palindromic(numerator(h))
        @test_throws ErrorException rational_hilbert_series(s)

        # a complex representation, to tell a covariant from its conjugate
        fund = Irrep(SU(3), [1, 0])
        for method in METHODS, V in (fund, conjugate(fund), Irrep(SU(3), [2, 1]))
            s = hilbert_series([2 * Rep(fund) => 1]; up_to = 6, covariant = V, method)
            e = plethystic_exp([2 * Rep(fund) => 1]; up_to = 6)
            @test all(n -> s[n] == e[n][V], 0:6)
        end
        @test_throws ErrorException hilbert_series([adj3 => 1]; up_to = 2, covariant = doublet)
        # the Weyl group of e8 is too large for the torus method
        e8 = adjoint_irrep(E_series(8))
        @test hilbert_series([e8 => 1]; up_to = 3) == GradedSeries([1, 0, 1, 0])
        @test_throws ErrorException hilbert_series([e8 => 1]; up_to = 3, method = :torus)
    end

    @testset "Spectator factors" begin
        # su(3) with 2 fundamentals and 2 antifundamentals: free on the mesons
        F = SU(2)
        G = SU(3) × F × F
        Q, Qt = G([1, 0], [1], [0]), G([0, 1], [0], [1])
        gens = [(Q => (1, 1), :boson), (Qt => (1, -1), :boson)]
        meson = (F × F)([1], [1])
        series = [hilbert_series(gens; up_to = 6, over = SU(3), method) for method in METHODS]
        @test allequal(series)
        s = series[1]
        @test gradings(s) == (:t, :y)
        @test s[0, 0] == ProductRep((F × F)([0], [0]))
        @test s[4, 0] == symmetric_power(2, meson)
        @test s[4, 2] == ProductRep(F × F)
        @test plethystic_log(s) == GradedSeries(Dict((2, 0) => ProductRep(meson)); up_to = 6, grading = (:t, :y),
                                                degree_weights = (1, 0))
        @test s == invariants(plethystic_exp(gens; up_to = 6); over = 1)
        # projecting in two steps, and different ways to name the factors
        @test invariants(s) == hilbert_series(gens; up_to = 6) == hilbert_series(gens; up_to = 6, method = :torus)
        @test_throws ErrorException invariants(s; over = F)              # ambiguous
        @test invariants(s; over = 2).algebra == F                       # a single simple factor is unwrapped
        @test_throws ErrorException invariants(invariants(s))

        # covariants of the gauge factor
        V = Irrep(SU(3), [1, 1])
        @test allequal([hilbert_series(gens; up_to = 4, over = 1, covariant = V, method) for method in METHODS])

        # u(1) factors among the invariants and among the spectators
        H = SU(2) × U1(:a) × U1(:b)
        gens = [H([1], 1//2, 1) => 1, H([1], -1//2, 1//3) => 1, (H([0], 1, -1) => 1, :fermion)]
        for over in (:all, 1, (1, :a), :b, (2, 3), [SU(2), U1(:b)])
            @test allequal([hilbert_series(gens; up_to = 5, over, method) for method in METHODS])
        end
        H1 = SU(2) × U1(:a)
        @test allequal([hilbert_series(gens; up_to = 5, over = (1, 2), covariant = H1([1], -1//2), method)
                        for method in METHODS])
    end

    @testset "Fermions" begin
        for method in METHODS
            @test hilbert_series([(doublet => 1, :fermion)]; up_to = 5, method) == GradedSeries([1, 0, 1, 0, 0, 0])
            # Λ(su(3)): Poincaré polynomial (1 + t³)(1 + t⁵) of the group
            @test hilbert_series([(adj3 => 1, :fermion)]; up_to = 9, method) ==
                  GradedSeries([1, 0, 0, 1, 0, 1, 0, 0, 1, 0])
            # fermions with multiplicity, and mixed statistics
            @test hilbert_series([(4 * Rep(doublet) => 1, :fermion), adjoint_irrep(SU(2)) => 1]; up_to = 6, method) ==
                  invariants(plethystic_exp([(4 * Rep(doublet) => 1, :fermion), adjoint_irrep(SU(2)) => 1]; up_to = 6))
        end
        # a fermion is V t - ψ²(V) t² in the plethystic logarithm
        p = plethystic_log(plethystic_exp([(doublet => 1, :fermion)]; up_to = 3))
        @test p[1] == Rep(doublet)
        @test p[2] == -1 * Rep(Irrep(SU(2), [2])) + Rep(Irrep(SU(2), [0]))
        @test iszero(dimension(p[3]))
    end

    @testset "Grading by u(1) factors" begin
        G = SU(3) × U1(:t) × U1(:y)
        X = ProductRep(G([1, 0], 1, 1)) + G([0, 1], 1, -1) + G([1, 1], 2, 0)
        gens = [Irrep(SU(3), [1, 0]) => (1, 1), Irrep(SU(3), [0, 1]) => (1, -1), adj3 => (2, 0)]
        @test plethystic_exp(X; grading = (:t, :y), up_to = 5) == plethystic_exp(gens; up_to = 5)
        for method in METHODS
            @test hilbert_series(X; grading = (:t, :y), up_to = 5, method) == hilbert_series(gens; up_to = 5)
        end
        # one factor as grading, the other one as a label
        s = plethystic_exp(X; grading = :t, up_to = 3)
        @test s.algebra == SU(3) × U1(:y)
        g = graded_generators(G([1, 0], 1, 1); grading = :t, statistic = :fermion)
        @test g == [(ProductRep((SU(3) × U1(:y))([1, 0], 1)) => (1,), :fermion)]
        @test_throws ErrorException graded_generators(X; grading = :z)
        @test_throws ErrorException graded_generators(G([1, 0], 1//2, 0); grading = :t)

        # total degree
        @test plethystic_exp([doublet => (1, 1), doublet => (2, -1)]; up_to = 2).degree_weights == (1, 1)
        @test_throws ErrorException plethystic_exp([doublet => (1, -1), doublet => (-1, 1)]; up_to = 2)
        s = hilbert_series([doublet => (1, 0), doublet => (0, 1)]; up_to = 6, degree_weights = (1, 2))
        @test s == hilbert_series([doublet => (1, 0), doublet => (0, 1)]; up_to = 6, degree_weights = (1, 2), method = :torus)
        @test coefficients(s) == Dict((0, 0) => 1, (1, 1) => 1, (2, 2) => 1)
    end

    @testset "Plethystic logarithm" begin
        G = SU(2) × U1(:Q)
        for gens in ([adj3 => 1], [doublet => 1, Irrep(SU(2), [2]) => 1, doublet => 3],
                     [doublet => (1, 0), Irrep(SU(2), [3]) => (1, 2)], [G([1], 1//2) => 1, G([0], -1) => 2])
            s = plethystic_exp(gens; up_to = 5)
            expected = Dict{Any, Any}()
            for (V, d) in gens
                R = V isa Irrep ? Rep(V) : ProductRep(V)
                expected[d] = haskey(expected, d) ? expected[d] + R : R
            end
            @test plethystic_log(s) == GradedSeries(expected; up_to = 5)
        end
        # 1 + t: PL = t - t²
        @test plethystic_log(GradedSeries([1, 1, 0, 0, 0])) == GradedSeries([0, 1, -1, 0, 0])
        # products become sums
        a, b = GradedSeries([1, 3, -2, 5, 7, 1]), GradedSeries([1, 0, 4, 4, -9, 2])
        @test plethystic_log(a * b) == plethystic_log(a) + plethystic_log(b)
        @test_throws ErrorException plethystic_log(GradedSeries([2, 1]))
        @test_throws ErrorException plethystic_log(GradedSeries([0, 1]))
    end

    @testset "Rational reconstruction" begin
        # three vectors of so(3): the determinant squares to a polynomial in the scalar products
        s = hilbert_series([3 * Rep(Irrep(SU(2), [2])) => 1]; up_to = 12)
        p = plethystic_log(s)
        @test (p[2], p[3], p[6]) == (6, 1, -1)
        h = rational_hilbert_series(s)
        @test (numerator(h), denominator(h), verified_to(h)) == ([1, 0, 0, 1], fill(2, 6), 12)
        @test is_palindromic(numerator(h))
        @test string(h) == "(1 + t^3) / (1 - t^2)^6"
        # without cancellation the numerator is 1 - t⁶, palindromic up to a sign
        h = rational_hilbert_series(s; denominator = vcat(fill(2, 6), 3))
        @test numerator(h) == [1, 0, 0, 0, 0, 0, -1] && is_palindromic(numerator(h))

        # binary sextic: generators 2, 4, 6, 10, 15 and a relation at 30
        s = hilbert_series([Irrep(SU(2), [6]) => 1]; up_to = 40, method = :torus)
        h = rational_hilbert_series(s)
        @test denominator(h) == [2, 4, 6, 10]
        @test numerator(h) == vcat(1, zeros(Int, 14), 1)

        # several variables: k doublets of su(2) by flavour, with the Plücker relation for k = 4
        V = [doublet => ntuple(j -> Int(i == j), 4) for i in 1:4]
        h = rational_hilbert_series(hilbert_series(V; up_to = 8))
        @test numerator(h) == Dict((0, 0, 0, 0) => 1, (1, 1, 1, 1) => -1)
        @test length(denominator(h)) == 6 && all(d -> sum(d) == 2, denominator(h))
        @test is_palindromic(numerator(h))

        # an exterior algebra has a polynomial series, found as (1 - t⁶)(1 - t¹⁰) / ((1 - t³)(1 - t⁵)),
        # which takes 16 degrees
        s = hilbert_series([(adj3 => 1, :fermion)]; up_to = 16)
        @test_throws ErrorException rational_hilbert_series(truncate(s, 12))
        h = rational_hilbert_series(s)
        @test isempty(denominator(h)) && numerator(h) == [1, 0, 0, 1, 0, 1, 0, 0, 1]

        # not (recognizably) of the given form
        s = hilbert_series([adj3 => 1]; up_to = 10)
        @test_throws ErrorException rational_hilbert_series(s; denominator = [2])
        @test_throws ErrorException rational_hilbert_series(truncate(s, 5); denominator = [2])
        @test_throws ErrorException rational_hilbert_series(plethystic_exp([adj3 => 1]; up_to = 3))
        @test !is_palindromic([1, 2, 3])
        @test is_palindromic([0, 1, 3, 1, 0])
    end
end
