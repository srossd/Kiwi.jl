using Test
using LieKiwi

# dimension labels with multiplicities, as a sorted list (convention-light comparisons)
_labels(X) = sort([(dimension_label(R), Int(m)) for (R, m) in X.components])

@testset "Abstract types" begin
    @test LieAlgebra <: AbstractLieAlgebra
    @test Irrep <: AbstractIrrep
    @test U1{Rational{Int}} <: AbstractLieAlgebra
    @test U1Irrep{Rational{Int}} <: AbstractIrrep
    @test ProductAlgebra <: AbstractLieAlgebra
    @test ProductIrrep <: AbstractIrrep
    @test SU(3) isa AbstractLieAlgebra
    @test Irrep(SU(3), [1, 0]) isa AbstractIrrep
end

@testset "Rep equality" begin
    a, b = Irrep(SU(3), [1, 0]), Irrep(SU(3), [0, 1])
    X = tensor_product(a, b)
    @test X == Rep(SU(3), Irrep(SU(3), [0, 0]) => 1, Irrep(SU(3), [1, 1]) => 1)
    @test X == tensor_product(b, a)
    @test X != Rep(Irrep(SU(3), [1, 1]))
    @test X != 2 * X
    @test Rep(SU(3), Dict{Irrep, BigInt}(a => big(2))) == Rep(SU(3), Dict{Irrep, Int}(a => 2))
    @test Rep(SU(3), Dict{Irrep, Int}(a => 1, b => 0)) == Rep(a)        # zero entries are ignored
    @test hash(Rep(SU(3), Dict{Irrep, BigInt}(a => big(2)))) == hash(Rep(SU(3), Dict{Irrep, Int}(a => 2)))
    @test hash(Rep(SU(3), Dict{Irrep, Int}(a => 1, b => 0))) == hash(Rep(a))
    @test Rep(Irrep(SU(2), [1])) != Rep(Irrep(SU(3), [1, 0]))
    @test length(Set([X, tensor_product(b, a)])) == 1
end

@testset "u(1) factors" begin
    Y = U1(:Y; normalization = 3//5)
    @test lie_rank(Y) == 1
    @test dimension(Y) == 1
    @test normalization(Y) == 3//5
    @test Y == U1(:Y; normalization = 3//5)
    @test Y != U1(:Y)
    @test Y != U1(:Y; normalization = 3//5, charge_type = Rational{BigInt})

    q = U1Irrep(Y, -1//2)
    @test charge(q) == -1//2
    @test dimension(q) == 1
    @test conjugate(q) == U1Irrep(Y, 1//2)
    @test !is_self_conjugate(q)
    @test frobenius_schur_indicator(q) == 0
    @test frobenius_schur_indicator(U1Irrep(Y, 0)) == 1
    @test congruency_class(q) == -1//2
    @test quadratic_casimir(q) == 3//5 * 1//4
    @test dynkin_index(q) == 3//20
    @test tensor_product(q, U1Irrep(Y, 1//3)) == U1Irrep(Y, -1//6)
    @test U1Irrep(Y, 2) == U1Irrep(Y, 2//1)
    @test_throws ErrorException U1(:bad; normalization = 0)

    # overflow-checked charges, with a clear error when they do not fit
    @test_throws OverflowError charge(U1Irrep(Y, typemax(Int)//1)) + 1//1
    Ybig = U1(:Y; charge_type = Rational{BigInt})
    @test charge(U1Irrep(Ybig, big(2)^70 // 3)) == big(2)^70 // 3

    # generic dilatation Δ₀ + k/2
    Δ₀ = AffineCharge(:Δ₀)
    D = U1(:D; charge_type = AffineCharge)
    ψ = U1Irrep(D, Δ₀ + 1//2)
    @test string(charge(ψ)) == "Δ₀ + 1/2"
    @test charge(tensor_product(ψ, ψ)) == 2Δ₀ + 1
    @test string(2Δ₀ - 3//2) == "2Δ₀ - 3/2"
    @test AffineCharge(1//2) == 1//2
    @test hash(AffineCharge(1//2)) == hash(1//2)
    @test charge(conjugate(ψ)) == -Δ₀ - 1//2
    @test_throws ErrorException Δ₀ * Δ₀
    @test_throws ErrorException quadratic_casimir(ψ)
    @test Δ₀ + AffineCharge(:Δ₁) == AffineCharge(0, :Δ₀ => 1, :Δ₁ => 1)   # several symbols combine
end

@testset "Product algebras and irreps" begin
    Y = U1(:Y)
    G = SU(3) × SU(2) × Y
    @test G == ProductAlgebra(SU(3), SU(2), Y)
    @test G == ProductAlgebra(SU(3) × SU(2), Y)          # flattening
    @test factors(G) == (SU(3), SU(2), Y)
    @test lie_rank(G) == 4
    @test dimension(G) == 12
    @test weyl_group_order(G) == 12
    @test dual_coxeter_number(G) == (3, 2, 0)

    Q = G([1, 0], [1], 1//6)
    @test Q == ProductIrrep(Irrep(SU(3), [1, 0]), Irrep(SU(2), [1]), U1Irrep(Y, 1//6))
    @test Q == Irrep(SU(3), [1, 0]) ⊠ Irrep(SU(2), [1]) ⊠ U1Irrep(Y, 1//6)
    @test factors(Q)[2] == Irrep(SU(2), [1])
    @test dimension(Q) == 6
    @test dimension_label(Q) == "(3, 2)_1/6"
    @test conjugate(Q) == G([0, 1], [1], -1//6)
    @test !is_self_conjugate(Q)
    @test congruency_class(Q) == (congruency_class(Irrep(SU(3), [1, 0])), congruency_class(Irrep(SU(2), [1])), 1//6)
    @test frobenius_schur_indicator(Q) == 0
    @test quadratic_casimir(Q) == (4//3, 3//4, 1//36)
    @test dynkin_index(Q) == (1, 3//2, 1//6)        # index(R_a) × dim of the other factors
    @test flat_highest_weight(Q) == [1, 0, 1, 1//6]
    @test_throws ErrorException G([1, 0], [1])

    # Frobenius–Schur indicators multiply
    H = SU(2) × SU(2)
    @test frobenius_schur_indicator(H([1], [1])) == 1
    @test frobenius_schur_indicator(H([1], [2])) == -1
    @test frobenius_schur_indicator((SU(3) × SU(2))([1, 1], [1])) == -1
    @test frobenius_schur_indicator((SU(3) × SU(2))([1, 0], [1])) == 0
    @test is_real(H([2], [2]))

    # dimensions beyond Int
    big_irrep = Irrep(SO(16), [0, 0, 0, 0, 0, 2, 4, 8])
    P = ProductIrrep(big_irrep, Irrep(SU(2), [2]))
    @test dimension(P) == big(dimension(big_irrep)) * 3
end

@testset "Product tensor products" begin
    G = SU(3) × SU(2) × U1(:Y)
    Q = G([1, 0], [1], 1//6)
    X = Q ⊗ conjugate(Q)
    @test dimension(X) == 36
    @test X[G([1, 1], [2], 0)] == 1
    @test X == tensor_product(Q, conjugate(Q); method = :character)
    L = G([0, 0], [1], -1//2)
    @test tensor_product(Q, L) == tensor_product(Q, L; method = :character)
    Z = (Q ⊕ L) ⊗ (Q ⊕ L)
    @test dimension(Z) == 64

    # products of two simple factors with multiplicities
    H = SU(3) × G_series(2)
    A = H([1, 1], [1, 0]); B = H([2, 0], [0, 1])
    @test tensor_product(A, B) == tensor_product(A, B; method = :character)
end

@testset "Lazy product characters" begin
    G = SU(3) × SU(2) × U1(:Y)
    Q = G([1, 1], [2], 1//3)
    χ = character(Q)
    χl = character(Q; lazy = true)
    @test length(χ) == 7 * 3
    @test sum(values(χ.weights)) == dimension(Q)
    for (w, m) in χ.weights
        @test χl[w] == m
    end
    @test χl[[0, 0, 0, 1//3]] == 2
    @test χl[[0, 0, 0, 0]] == 0                  # wrong charge
    @test χl[[3, 0, 0, 1//3]] == 0
    @test χl[(Weight(SU(3), [0, 0]), [2], 1//3)] == 2
    @test dimension(χl) == 24
end

@testset "Flattened weights and the product Weyl group" begin
    G = SU(3) × SU(2) × U1(:Y)
    Q = G([1, 0], [1], 1//6)
    W, M = flat_character(Q)
    @test length(W) == 6 && all(==(1), M)
    @test Set(W) == Set(weyl_orbit(G, flat_highest_weight(Q)))
    y, s = reflect_to_dominant(G, [0, -1, -1, 1//6])
    @test y == [1, 0, 1, 1//6] && s == -1     # two reflections in su(3), one in su(2)
    @test is_dominant(G, y)
    @test !is_dominant(G, [0, -1, 1, 1//6])
    @test weyl_group_order(G) == 12
    @test inner_product(G, [1, 0, 1, 1], [1, 0, 1, 1]) == 2//3 + 1//2 + 2

    # decompose_character agrees with the fast paths
    r = Irrep(SU(3), [1, 1]); s = Irrep(SU(3), [2, 0])
    Wr, Mr = flat_character(Rep(r) ⊗ Rep(s))
    @test decompose_character(SU(3), Wr, Mr) == tensor_product(r, s)
    X = Q ⊗ Q
    @test decompose_character(G, flat_character(X)...) == X
end

@testset "Kronecker and Littlewood–Richardson coefficients" begin
    @test kronecker_coefficient([2, 1], [2, 1], [3]) == 1
    @test kronecker_coefficient([2, 1], [2, 1], [2, 1]) == 1
    @test kronecker_coefficient([2, 1], [2, 1], [1, 1, 1]) == 1
    @test kronecker_coefficient([3, 1], [3, 1], [2, 2]) == 1
    @test kronecker_coefficient([3], [2, 1], [3]) == 0
    @test littlewood_richardson_coefficient([3, 2, 1], [2, 1], [2, 1]) == 2
    @test littlewood_richardson_coefficient([2, 1], [1], [1, 1]) == 1
    @test littlewood_richardson_coefficient([2, 1], [1], [2]) == 1
    @test littlewood_richardson_coefficient([3], [1, 1], [1]) == 0
    @test littlewood_richardson_coefficient([2], Int[], [2]) == 1
    # LR tableaux agree with the symmetric-group characters:
    # c^λ_{μν} = (1/m!n!) Σ_{α ⊢ m, β ⊢ n} |C_α||C_β| χ^μ(α) χ^ν(β) χ^λ(α ∪ β)
    function lr_by_characters(λ, μ, ν)
        m, n = sum(μ; init = 0), sum(ν; init = 0)
        t = big(0)
        for α in all_partitions(m), β in all_partitions(n)
            ρ = sort(vcat(α.parts, β.parts), rev = true)
            t += LieKiwi._class_size(α.parts) * LieKiwi._class_size(β.parts) *
                 LieKiwi._mn(μ, α.parts, 1) * LieKiwi._mn(ν, β.parts, 1) * LieKiwi._mn(λ, ρ, 1)
        end
        return div(t, factorial(big(m)) * factorial(big(n)))
    end
    for λ in all_partitions(6), k in 1:5, μ in all_partitions(k), ν in all_partitions(6 - k)
        @test littlewood_richardson_coefficient(λ.parts, μ.parts, ν.parts) ==
              lr_by_characters(λ.parts, μ.parts, ν.parts)
    end
    # Σ_ν g(λ, μ, ν) dim ν = dim λ dim μ
    for λ in all_partitions(4), μ in all_partitions(4)
        @test sum(kronecker_coefficient(λ, μ, ν) * dimension(SymmetricIrrep(ν)) for ν in all_partitions(4)) ==
              dimension(SymmetricIrrep(λ)) * dimension(SymmetricIrrep(μ))
    end
end

@testset "Plethysms on products" begin
    H = SU(2) × SU(3) × U1(:Y)
    R = H([1], [1, 0], 1//3)
    for ρ in ([2], [1, 1], [3], [2, 1], [1, 1, 1])
        P = plethysm(R, SymmetricIrrep(ρ))
        @test P == plethysm(R, SymmetricIrrep(ρ); method = :character)
        @test dimension(P) == dimension(plethysm(Irrep(SU(6), [1, 0, 0, 0, 0]), SymmetricIrrep(ρ)))
        @test all(S -> charge(factors(S)[3]) == sum(ρ) * 1//3, keys(P.components))
    end
    # S²(2, 3) = (3, 6) ⊕ (1, 3̄)
    H2 = SU(2) × SU(3)
    @test symmetric_power(2, H2([1], [1, 0])) == H2([2], [2, 0]) + H2([0], [0, 1])
    @test antisymmetric_power(2, H2([1], [1, 0])) == H2([2], [0, 1]) + H2([0], [2, 0])

    # three simple factors (iterated Kronecker coefficients)
    K = SU(2) × SU(2) × SU(2)
    T = K([1], [1], [1])
    for ρ in ([2], [1, 1], [2, 1])
        @test plethysm(T, SymmetricIrrep(ρ)) == plethysm(T, SymmetricIrrep(ρ); method = :character)
    end

    # reducible representations (Littlewood–Richardson)
    G = SU(3) × SU(2) × U1(:Y)
    V = G([1, 0], [1], 1//6) + G([0, 0], [1], -1//2) + G([0, 0], [1], -1//2)
    for ρ in ([2], [1, 1], [2, 1])
        @test plethysm(V, SymmetricIrrep(ρ)) == plethysm(V, SymmetricIrrep(ρ); method = :character)
    end
    @test dimension(antisymmetric_power(3, V)) == binomial(10, 3)

    # pure u(1): only one-row partitions survive
    U = ProductAlgebra(U1(:q))
    @test plethysm(U(1//2), SymmetricIrrep([3])) == ProductRep(U(3//2))
    @test dimension(plethysm(U(1//2), SymmetricIrrep([2, 1]))) == 0
end

@testset "Anomaly coefficients" begin
    # one Standard Model generation (left-handed Weyl fermions)
    G = SU(3) × SU(2) × U1(:Y)
    gen = G([1, 0], [1], 1//6) + G([0, 1], [0], -2//3) + G([0, 1], [0], 1//3) +
          G([0, 0], [1], -1//2) + G([0, 0], [0], 1)
    @test anomaly_coefficient(gen, 3, 3, 3) == 0
    @test anomaly_coefficient(gen, 3) == 0
    @test anomaly_coefficient(gen, 3, 1, 1) == 0
    @test anomaly_coefficient(gen, 2, 3, 2) == 0
    # without the lepton doublet the SU(2)²U(1) anomaly is 3 · (1/2) · (1/6)
    @test anomaly_coefficient(G([1, 0], [1], 1//6), 3, 2, 2) == 1//4
    Gn = SU(3) × SU(2) × U1(:Y; normalization = 9//4)
    @test anomaly_coefficient(Gn([0, 0], [0], 1), 3) == 1
    @test anomaly_coefficient(Gn([0, 0], [0], 1), 3; normalized = true) == 3//2
    # non-abelian SU(3)³ anomaly: Q contributes 2, ū and d̄ contribute -1 each
    @test anomaly_coefficient(gen, 1, 1, 1) == 0
    @test anomaly_coefficient(G([1, 0], [1], 1//6), 1, 1, 1) == 2
    @test anomaly_coefficient(G([1, 0], [1], 1//6), 1, 1, 1; normalized = true) == 2
    # a simple factor appearing once gives tr T = 0
    @test anomaly_coefficient(G([1, 0], [1], 1//6), 1, 1, 2) == 0
    @test anomaly_coefficient(G([1, 0], [1], 1//6), 1, 2, 3) == 0
    @test anomaly_coefficient(G([1, 0], [1], 1//6), 3, 3, 1) == 0
    @test anomaly_coefficient(G([1, 0], [1], 1//6), 1) == 0
    @test anomaly_coefficient(G([1, 0], [1], 1//6), 2, 2, 2) == 0     # su(2) has no d-symbol
    @test_throws ErrorException anomaly_coefficient(gen, 1, 1)
    @test_throws ErrorException anomaly_coefficient(gen, 1, 1, 4)
    # SU(5) GUT: 5̄ ⊕ 10 is anomaly free, and so is its branching to the SM
    @test anomaly_coefficient(Rep(Irrep(SU(5), [0, 0, 0, 1])) + Rep(Irrep(SU(5), [0, 1, 0, 0]))) == 0
    @test anomaly_coefficient(ProductRep((SU(5) × SU(3))([0, 1, 0, 0], [1, 0])), 1, 1, 1) == 3
end

@testset "Cubic anomaly coefficients of simple irreps" begin
    for N in 3:7
        g = SU(N)
        e(i) = (v = zeros(Int, N - 1); v[i] = 1; v)
        @test anomaly_coefficient(Irrep(g, e(1))) == 1
        @test anomaly_coefficient(Irrep(g, e(N - 1))) == -1
        @test anomaly_coefficient(Irrep(g, 2 .* e(1))) == N + 4             # Sym²
        @test anomaly_coefficient(Irrep(g, e(2))) == N - 4                  # Λ²
        @test anomaly_coefficient(adjoint_irrep(g)) == 0
    end
    # Λ³ of su(N): (N-3)(N-6)/2;  Sym³: (N+3)(N+6)/2
    @test anomaly_coefficient(Irrep(SU(8), [0, 0, 1, 0, 0, 0, 0])) == 5
    @test anomaly_coefficient(Irrep(SU(4), [3, 0, 0])) == 35
    # brute force: A(R) Σ_□ f(μ)³ = Σ_R m_μ f(μ)³ for a linear functional f
    cubic(r, c) = (ws = LieKiwi._full_character(r.algebra, r.dynkin_labels);
                   sum(big(m) * big(sum(c .* w))^3 for (w, m) in zip(ws...)))
    for (g, c) in ((SU(3), [1, 3]), (SU(4), [1, 3, 7]), (SU(5), [1, 2, 5, 11]))
        fund = Irrep(g, [1; zeros(Int, g.rank - 1)])
        for a in Iterators.product(fill(0:2, g.rank)...)
            r = Irrep(g, collect(a))
            dimension(r) <= 2000 || continue
            @test anomaly_coefficient(r) * cubic(fund, c) == cubic(r, c)
        end
    end
    for r in [Irrep(SU(3), [2, 1]), Irrep(SU(4), [1, 1, 0])]
        @test anomaly_coefficient(conjugate(r)) == -anomaly_coefficient(r)
    end
    # so(6) ≅ su(4): D₃ nodes (1, 2, 3) ↔ A₃ nodes (2, 1, 3)
    D3 = SO(6)
    @test anomaly_coefficient(Irrep(D3, [0, 1, 0])) == 1
    @test anomaly_coefficient(Irrep(D3, [0, 0, 1])) == -1
    @test anomaly_coefficient(Irrep(D3, [1, 0, 0])) == 0
    @test anomaly_coefficient(Irrep(D3, [0, 2, 0])) == 8
    # no cubic invariant
    @test anomaly_coefficient(Irrep(SU(2), [3])) == 0
    @test anomaly_coefficient(Irrep(SO(10), [0, 0, 0, 0, 1])) == 0
    @test anomaly_coefficient(Irrep(E_series(6), [1, 0, 0, 0, 0, 0])) == 0
    @test anomaly_coefficient(Irrep(Sp(6), [1, 0, 0])) == 0
end

@testset "Branching: su(5) → su(3) × su(2) × u(1)_Y" begin
    e = levi_embedding(SU(5), [3])
    @test e.target == SU(3) × SU(2) × U1(:u1; normalization = 1//60)
    @test projection_matrix(e) == [1 0 0 0; 0 1 0 0; 0 0 0 1; 2 4 6 3]
    eY = change_u1_basis(e, fill(-1//6, 1, 1); names = [:Y])
    H = eY.target
    @test factors(H)[3] == U1(:Y; normalization = 3//5)       # GUT normalization emerges

    five_bar = decompose(Irrep(SU(5), [0, 0, 0, 1]), eY)
    @test five_bar == H([0, 1], [0], 1//3) + H([0, 0], [1], -1//2)
    @test _labels(five_bar) == [("(1, 2)_-1/2", 1), ("(3b, 1)_1/3", 1)]
    ten = decompose(Irrep(SU(5), [0, 1, 0, 0]), eY)
    @test ten == H([1, 0], [1], 1//6) + H([0, 1], [0], -2//3) + H([0, 0], [0], 1)
    # the adjoint contains the Standard Model gauge bosons and the X, Y bosons
    adj = decompose(Irrep(SU(5), [1, 0, 0, 1]), eY)
    @test adj == H([1, 1], [0], 0) + H([0, 0], [2], 0) + H([0, 0], [0], 0) +
                 H([1, 0], [1], -5//6) + H([0, 1], [1], 5//6)
    # GUT normalization: the three indices of a full 5̄ ⊕ 10 agree
    @test dynkin_index(ProductIrrep(H([0, 0], [1], -1//2)))[2] ==
          1//2
    tot = five_bar + ten
    idx = [sum(dynkin_index(R)[a] * m for (R, m) in tot.components) for a in 1:3]
    @test idx[1] == idx[2] == idx[3] == 2
    # the representation-level branching agrees with summing irreps
    @test decompose(Rep(Irrep(SU(5), [0, 0, 0, 1])) + Rep(Irrep(SU(5), [0, 1, 0, 0])), eY) == tot
end

@testset "Branching: regular subalgebras" begin
    E6 = E_series(6)
    e = regular_embedding(E6, [3])                 # Borel–de Siebenthal su(3)³
    @test e.target == SU(3) × SU(3) × SU(3)
    @test _labels(decompose(Irrep(E6, [1, 0, 0, 0, 0, 0]), e)) == [("(1, 3, 3)", 1), ("(3, 1, 3b)", 1), ("(3b, 3b, 1)", 1)]
    @test dimension(decompose(adjoint_irrep(E6), e)) == 78

    e = levi_embedding(SO(10), [5])                 # so(10) ⊃ su(5) × u(1)
    @test _labels(decompose(Irrep(SO(10), [0, 0, 0, 0, 1]), e)) == [("(1)_5", 1), ("(10b)_1", 1), ("(5)_-3", 1)]
    @test _labels(decompose(Irrep(SO(10), [1, 0, 0, 0, 0]), e)) == [("(5)_2", 1), ("(5b)_-2", 1)]

    e = levi_embedding(E6, [1])                     # e6 ⊃ so(10) × u(1)
    @test _labels(decompose(Irrep(E6, [1, 0, 0, 0, 0, 0]), e)) == [("(1)_4", 1), ("(10)_-2", 1), ("(16b)_1", 1)]

    e = regular_embedding(E_series(8), [7])         # e8 ⊃ e7 × su(2)
    @test Set(factors(e.target)) == Set([SU(2), E_series(7)])
    @test _labels(decompose(adjoint_irrep(E_series(8)), e)) == [("(1, 3)", 1), ("(133, 1)", 1), ("(56, 2)", 1)]
    e = regular_embedding(E_series(8), [1])         # e8 ⊃ so(16)
    @test e.target == SO(16)
    @test sort([dimension(R) for R in keys(decompose(adjoint_irrep(E_series(8)), e).components)]) == [120, 128]
    e = regular_embedding(E_series(8), [2])         # e8 ⊃ su(2) × su(8)
    @test Set(factors(e.target)) == Set([SU(2), SU(8)])
    @test dimension(decompose(adjoint_irrep(E_series(8)), e)) == 248

    e = regular_embedding(F_series(4), [4])         # f4 ⊃ so(9)
    @test e.target == B_series(4)
    @test _labels(decompose(Irrep(F_series(4), [0, 0, 0, 1]), e)) == [("1", 1), ("16", 1), ("9", 1)]

    # several u(1)s: su(4) ⊃ u(1)² × su(2) with mutually orthogonal generators
    e = levi_embedding(SU(4), [1, 3])
    @test count(f -> f isa U1, factors(e.target)) == 2
    @test dimension(decompose(Irrep(SU(4), [0, 1, 0]), e)) == 6
end

@testset "Branching: special subalgebras" begin
    E6, E7, E8, F4, G2 = E_series(6), E_series(7), E_series(8), F_series(4), G_series(2)
    @test _labels(decompose(Irrep(E6, [1, 0, 0, 0, 0, 0]), special_embedding(E6, F4))) == [("1", 1), ("26", 1)]
    @test _labels(decompose(Irrep(E6, [1, 0, 0, 0, 0, 0]), special_embedding(E6, C_series(4)))) == [("27", 1)]
    @test _labels(decompose(Irrep(E6, [1, 0, 0, 0, 0, 0]), special_embedding(E6, SU(3) × G2))) == [("(3, 7)", 1), ("(6, 1)", 1)]
    @test _labels(decompose(Irrep(E7, [0, 0, 0, 0, 0, 1, 0]), special_embedding(E7, F4 × SU(2)))) == [("(1, 4)", 1), ("(26, 2)", 1)]
    @test _labels(decompose(Irrep(E7, [0, 0, 0, 0, 0, 1, 0]), special_embedding(E7, G2 × C_series(3)))) == [("(1, 14′)", 1), ("(7, 6)", 1)]
    @test _labels(decompose(Irrep(E7, [0, 0, 0, 0, 0, 1, 0]), special_embedding(E7, SU(2); index = 1))) == [("10", 1), ("18", 1), ("28", 1)]
    @test _labels(decompose(adjoint_irrep(E8), special_embedding(E8, G2 × F4))) == [("(1, 52)", 1), ("(14, 1)", 1), ("(7, 26)", 1)]
    @test _labels(decompose(adjoint_irrep(E8), special_embedding(E8, C_series(2)))) == [("10", 1), ("154", 1), ("84", 1)]
    @test _labels(decompose(Irrep(F4, [0, 0, 0, 1]), special_embedding(F4, SU(2) × G2))) == [("(3, 7)", 1), ("(5, 1)", 1)]
    for g in (E6, E7, E8, F4, G2), (h, k) in special_subalgebras(g), i in 1:k
        @test special_embedding(g, h; index = i) isa Embedding      # every table entry validates
    end
    @test_throws ErrorException special_embedding(E6, SU(4))

    # principal su(2): exponents, and agreement with the tables
    @test projection_matrix(principal_embedding(G2)) == projection_matrix(special_embedding(G2, SU(2)))
    @test projection_matrix(principal_embedding(F4)) == projection_matrix(special_embedding(F4, SU(2)))
    @test projection_matrix(principal_embedding(E7)) == projection_matrix(special_embedding(E7, SU(2); index = 1))
    @test _labels(decompose(adjoint_irrep(SU(4)), principal_embedding(SU(4)))) == [("3", 1), ("5", 1), ("7", 1)]

    # classical special subalgebras from representations
    e = embedding_from_rep(Irrep(G2, [1, 0]))
    @test e.source == SO(7)
    @test _labels(decompose(Irrep(SO(7), [0, 0, 1]), e)) == [("1", 1), ("7", 1)]
    @test _labels(decompose(Irrep(SO(7), [0, 1, 0]), e)) == [("14", 1), ("7", 1)]
    e = embedding_from_rep((SU(2) × SU(3))([1], [1, 0]))
    @test e.source == SU(6)
    @test _labels(decompose(Irrep(SU(6), [0, 1, 0, 0, 0]), e)) == [("(1, 6b)", 1), ("(3, 3b)", 1)]
    e = embedding_from_rep(Rep(Irrep(G2, [1, 0])) + Rep(Irrep(G2, [0, 0])))
    @test e.source == SO(8)
    for r in ([1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1])
        @test _labels(decompose(Irrep(SO(8), r), e)) == [("1", 1), ("7", 1)]   # triality
    end
    e = embedding_from_rep(Irrep(SU(2), [3]))       # sp(4) ⊃ su(2), 4 → 4
    @test e.source == Sp(4)
    @test _labels(decompose(Irrep(Sp(4), [0, 1]), e)) == [("5", 1)]
    e = embedding_from_rep((SU(2) × SU(2))([2], [2]))    # so(9) ⊃ so(3) × so(3)
    @test e.source == SO(9)
    @test dimension(decompose(Irrep(SO(9), [0, 0, 0, 1]), e)) == 16
end

@testset "Branching: diagonal, products, compositions" begin
    e = diagonal_embedding(SU(2) × SU(2))
    @test e.target == SU(2)
    @test _labels(decompose((SU(2) × SU(2))([1], [1]), e)) == [("1", 1), ("3", 1)]
    @test _labels(decompose((SU(2) × SU(2))([1], [2]), e)) == [("2", 1), ("4", 1)]

    # diagonal su(3) inside su(3) × su(3) × su(2), keeping the su(2)
    G = SU(3) × SU(3) × SU(2)
    e = diagonal_embedding(G, [1, 2])
    @test e.target == SU(3) × SU(2)
    @test decompose(G([1, 0], [0, 1], [1]), e) == (SU(3) × SU(2))([1, 1], [1]) + (SU(3) × SU(2))([0, 0], [1])

    # u(1) charges add on the diagonal
    U = U1(:a) × U1(:a) × SU(2)
    e = diagonal_embedding(U, [1, 2])
    @test decompose(U(1//2, 1//3, [1]), e) == ProductRep((U1(:a) × SU(2))(5//6, [1]))

    # composition: so(10) ⊃ su(5) × u(1)_X ⊃ su(3) × su(2) × u(1) × u(1)_X
    e1 = levi_embedding(SO(10), [5]; u1_names = [:X])
    e2 = product_embedding(levi_embedding(SU(5), [3]), identity_embedding(U1(:X; normalization = 1//40)))
    e = e2 ∘ e1
    @test e.target == SU(3) × SU(2) × U1(:u1; normalization = 1//60) × U1(:X; normalization = 1//40)
    sixteen = Irrep(SO(10), [0, 0, 0, 0, 1])
    two_step = ProductRep(e.target)
    for (R, m) in decompose(sixteen, e1).components
        two_step = two_step + m * decompose(R, e2)
    end
    @test decompose(sixteen, e) == two_step
    @test dimension(decompose(sixteen, e)) == 16
    # compare with the direct Levi subalgebra of so(10) (two deleted nodes)
    direct = levi_embedding(SO(10), [3, 5])
    @test length(decompose(sixteen, direct).components) == length(decompose(sixteen, e).components) == 6

    # basis changes that mix u(1)s must keep the invariant form diagonal
    G2u = SU(2) × U1(:a) × U1(:b)
    @test_throws ErrorException change_u1_basis(G2u, [1 1; 0 1])
    G2r = change_u1_basis(G2u, [1 1; 1 -1]; names = [:p, :m])
    @test factors(G2r)[2] == U1(:p; normalization = 1//2)
    @test charge.(factors(change_u1_basis(G2u([1], 1, 2), [1 1; 1 -1]))[2:3]) == (3, -1)

    # invalid projection matrices are rejected
    @test_throws ErrorException Embedding(SU(2), SU(3), reshape([1, 0], 2, 1))
    @test_throws ErrorException Embedding(SU(3), SU(2), [1 2 3])
end

@testset "Branching: projection overflow" begin
    # a u(1) row with large entries: Rational{Int} overflows, the BigInt fallback is exact
    big_row = fill(typemax(Int) ÷ 2, 1, 2)
    e = Embedding(SU(3), U1(:q; charge_type = Rational{BigInt}), big_row; validate = false)
    p = project(e, [2, 2])
    @test p == [big(typemax(Int) ÷ 2) * 4]
    # ... but a charge type too narrow for the result is reported
    e2 = Embedding(SU(3), U1(:q), big_row; validate = false)
    @test_throws ErrorException project(e2, [2, 2])
    # simple rows use checked integer arithmetic
    e3 = Embedding(SU(3), SU(2), [typemax(Int) 1]; validate = false)
    @test_throws OverflowError project(e3, [2, 0])
end

@testset "cosh_product agrees with branching the so(N) spinor" begin
    # For a real r of dimension N, cosh_product(r) = 2^⌈m₀/2⌉ · (Dirac spinor of so(N))|_g
    for r in (Irrep(G_series(2), [1, 0]), Irrep(SU(3), [1, 1]), Irrep(G_series(2), [0, 1]),
              Irrep(SO(9), [1, 0, 0, 0]), Irrep(SU(2), [6]), Irrep(F_series(4), [0, 0, 0, 1]))
        e = embedding_from_rep(r; kind = :SO)
        G = e.source
        n = lie_rank(G)
        spinor = G.series == :B ? Rep(Irrep(G, [zeros(Int, n - 1); 1])) :
                 Rep(Irrep(G, [zeros(Int, n - 1); 1])) + Rep(Irrep(G, [zeros(Int, n - 2); 1; 0]))
        W, M = flat_character(r)
        m0 = sum((m for (w, m) in zip(W, M) if all(iszero, w)); init = 0)
        @test cosh_product(r) == 2^cld(m0, 2) * decompose(spinor, e)
    end
end

@testset "Branching with symbolic charges" begin
    Δ₀ = AffineCharge(:Δ₀)
    D = U1(:D; charge_type = AffineCharge)
    G = SU(2) × D
    R = G([1], Δ₀ + 1//2)
    @test dimension(plethysm(R, SymmetricIrrep([2]))) == 3
    @test only(keys(plethysm(R, SymmetricIrrep([2])).components)) == G([2], 2Δ₀ + 1)
    @test plethysm(R, SymmetricIrrep([1, 1])) == ProductRep(G([0], 2Δ₀ + 1))
    @test R ⊗ conjugate(R) == G([0], 0) + G([2], 0)
    e = product_embedding(principal_embedding(SU(2)), identity_embedding(D))
    @test decompose(R, e) == ProductRep((SU(2) × D)([1], Δ₀ + 1//2))
end

@testset "Symbolic charges in several symbols" begin
    x, y, z = AffineCharge(:x), AffineCharge(:y), AffineCharge(:z)
    # arithmetic, canonical form, equality and hashing
    @test string(2x - y + 1//3) == "2x - y + 1/3"
    @test string(y - x) == "-x + y"
    @test string((x - 3y) // 2) == "(1/2)x - (3/2)y"
    @test x + y == y + x && hash(x + y) == hash(y + x)
    @test (x - y) + y == x && hash((x - y) + y) == hash(x)
    @test (x + y + 1//2) - (y + x) == 1//2                  # symbols cancel to a constant
    @test hash((x + y + 1//2) - (y + x)) == hash(1//2)
    @test iszero(x - y - (x - y)) && isinteger(x + 2 - x)
    @test 3 * (x - 2y + z) - 3x == -6y + 3z
    @test AffineCharge(1//2, :x => 2, :y => 0, :z => -1) == 2x - z + 1//2
    @test AffineCharge(0, :x => 1, :x => -1) == 0
    @test LieKiwi.coefficients(2x - z) == Dict(:x => 2, :z => -1)
    @test LieKiwi.symbols(2x - z + 7) == [:x, :z]
    @test (2x) / AffineCharge(2) == x
    @test_throws ErrorException x * y
    @test_throws ErrorException x / y
    @test length(Set([x - y, -(y - x), x + 0 - y])) == 1

    # substitute
    @test substitute(2x - y + 1, :x => 1//2) == 2 - y
    @test substitute(2x - y + 1, :x => 1//2, :y => 3) == -1
    @test substitute(2x - y + 1, :x => y + 1//2) == y + 2
    @test substitute(x, :w => 5) == x
    @test substitute(1//3, :x => 1) == 1//3

    # mixing two symbolic u(1)s: a basis change and a projection
    A = U1(:A; charge_type = AffineCharge)
    B = U1(:B; charge_type = AffineCharge)
    G = A × B
    # [1 -1; 0 1] would make the u(1) metric non-diagonal; [1 -1; 1 1] is orthogonal
    @test_throws ErrorException change_u1_basis(identity_embedding(G), [1 -1; 0 1])
    e = change_u1_basis(identity_embedding(G), [1 -1; 1 1])
    @test e.target == U1(:A; normalization = 1//2, charge_type = AffineCharge) ×
                      U1(:B; normalization = 1//2, charge_type = AffineCharge)
    @test decompose(G(x, y), e) == ProductRep(e.target(x - y, x + y))
    @test change_u1_basis(G(x, y), [1 -1; 1 1]) == e.target(x - y, x + y)
    C = U1(:C; charge_type = AffineCharge)
    e2 = Embedding(G, C, [1 -1])
    @test only(keys(decompose(G(x, y), e2).components)) == ProductIrrep(ProductAlgebra(C), (U1Irrep(C, x - y),))
    @test decompose(G(x, x + 1), e2) == ProductRep(ProductIrrep(ProductAlgebra(C), (U1Irrep(C, -1),)))
    # charges that coincide after projection are collected together
    X = decompose(ProductRep(G(x, y)) + ProductRep(G(x + 1, y + 1)), e2)
    @test only(values(X.components)) == 2

    # evaluating a generic result agrees with computing with numbers from the start
    Q = U1(:q; charge_type = AffineCharge)
    Hs = SU(3) × SU(2) × Q
    Hn = SU(3) × SU(2) × U1(:q)
    R = Hs([1, 0], [1], x) + Hs([0, 1], [0], 2y)
    vals = (:x => 1//6, :y => -1//3)
    @test substitute(R, vals...; charge_type = Rational{Int}) == Hn([1, 0], [1], 1//6) + Hn([0, 1], [0], -2//3)
    for ρ in ([2], [1, 1], [2, 1])
        @test substitute(plethysm(R, SymmetricIrrep(ρ)), vals...; charge_type = Rational{Int}) ==
              plethysm(Hn([1, 0], [1], 1//6) + Hn([0, 1], [0], -2//3), SymmetricIrrep(ρ))
    end
    @test substitute(tensor_product(R, R), vals...; charge_type = Rational{Int}) ==
          tensor_product(Hn([1, 0], [1], 1//6) + Hn([0, 1], [0], -2//3), Hn([1, 0], [1], 1//6) + Hn([0, 1], [0], -2//3))
    # through a branching with u(1) mixing
    eS = product_embedding(identity_embedding(SU(3) × SU(2)), identity_embedding(Q))
    @test substitute(decompose(R, eS), vals...; charge_type = Rational{Int}) ==
          Hn([1, 0], [1], 1//6) + Hn([0, 1], [0], -2//3)
    # partial substitution keeps the other symbol; symbols left over cannot become numbers
    @test substitute(R, :x => 0) == Hs([1, 0], [1], 0) + Hs([0, 1], [0], 2y)
    @test_throws ErrorException substitute(R, :x => 0; charge_type = Rational{Int})
end
