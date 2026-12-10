using Test
using Kiwi

# Reference data: arXiv:2601.16262, Tables 3 and 9 and Appendix E.

# label a vacuum by (dims of odd-link irreps, dims of even-link irreps), each sorted
_vlabel(v) = (sort([prod(dimension.(x)) for x in v.odd]), sort([prod(dimension.(x)) for x in v.even]))
_vlabel_multi(v) = (sort([dimension.(x) for x in v.odd]), sort([dimension.(x) for x in v.even]))

@testset "Lattice decay rule" begin

    @testset "On-site representation R(λ) (Table 9)" begin
        # (algebra, λ, n0, R as Dynkin labels)
        cases = [
            (SU(2), [4], 1, [[3]]),
            (SU(2), [6], 1, [[0], [6]]),
            (SU(4), [0, 1, 0], 0, [[1, 0, 0], [0, 0, 1]]),
            (SU(4), [0, 2, 0], 2, [[1, 1, 3], [3, 1, 1]]),
            (SU(4), [1, 0, 1], 3, [[1, 1, 1]]),
            (B_series(3), [1, 0, 0], 1, [[0, 0, 1]]),
            (B_series(3), [2, 0, 0], 3, [[1, 1, 3]]),
            (B_series(4), [0, 0, 0, 1], 0, [[2, 0, 0, 0], [0, 0, 1, 0], [1, 0, 0, 1]]),
            (D_series(4), [1, 0, 0, 0], 0, [[0, 0, 0, 1], [0, 0, 1, 0]]),
            (D_series(5), [2, 0, 0, 0, 0], 4, [[1, 1, 1, 1, 3], [1, 1, 1, 3, 1]]),
            (C_series(3), [0, 1, 0], 2, [[1, 1, 0]]),
            (C_series(4), [0, 0, 0, 1], 2, [[1, 1, 3, 0], [3, 1, 1, 1], [5, 1, 1, 0]]),
            (G_series(2), [1, 0], 1, [[0, 0], [1, 0]]),
            (G_series(2), [0, 1], 2, [[1, 1]]),
            (F_series(4), [0, 0, 0, 1], 2, [[0, 0, 1, 1]]),
        ]
        for (g, l, n0, Rl) in cases
            λ = Irrep(g, l)
            m, R = lattice_site_rep(λ)
            @test m == n0
            @test Set(r.dynkin_labels for r in keys(R.components)) == Set(Rl)
            @test all(==(1), values(R.components))
            # 2^{dim λ} = 2^{n0} (dim R)^2
            @test big(2)^dimension(λ) == big(2)^n0 * dimension(R)^2
        end
        # adjoint: R = [1,…,1] for every algebra
        for g in (SU(3), SU(5), B_series(3), C_series(3), D_series(4), G_series(2))
            n0, R = lattice_site_rep(adjoint_irrep(g))
            @test n0 == lie_rank(g)
            @test collect(keys(R.components)) == [Irrep(g, ones(Int, lie_rank(g)))]
        end
        # the SU(8) 70: R(70) has dimension 2^35 and lies in a single Casimir level
        n0, R = lattice_site_rep(Irrep(SU(8), [0, 0, 0, 1, 0, 0, 0]))
        @test n0 == 0
        @test dimension(R) == big(2)^35
        @test length(unique(quadratic_casimir.(keys(R.components)))) == 1
        # errors: complex and pseudo-real representations
        @test_throws ArgumentError lattice_site_rep(Irrep(SU(3), [1, 0]))
        @test_throws ArgumentError lattice_site_rep(Irrep(SU(2), [1]))
        @test_throws ArgumentError lattice_site_rep(Irrep(C_series(2), [1, 0]))
    end

    @testset "Product groups: R(λ) (Table 2)" begin
        g = SU(2)
        n0, R = lattice_site_rep([Irrep(g, [2]), Irrep(g, [2])])
        @test n0 == 1
        @test Set(dimension.(first(p)) for p in R) == Set([[2, 4], [4, 2]])
        n0, R = lattice_site_rep([Irrep(g, [1]), Irrep(g, [3])])
        @test n0 == 0
        @test Set(dimension.(first(p)) for p in R) == Set([[2, 4], [3, 1], [1, 5]])
        # agreement with the simple-algebra code path for a single factor
        n0a, Ra = lattice_site_rep([Irrep(SU(3), [1, 1])])
        n0b, Rb = lattice_site_rep(Irrep(SU(3), [1, 1]))
        @test n0a == n0b
        @test Set(first(p)[1] for p in Ra) == Set(keys(Rb.components))
        # (2,2) of su(2)⊕su(2) is the vector of so(4): real (two pseudo-real factors)
        n0, R = lattice_site_rep([Irrep(g, [1]), Irrep(g, [1])])
        @test n0 == 0
        @test Set(dimension.(first(p)) for p in R) == Set([[2, 1], [1, 2]])
        @test_throws ArgumentError lattice_site_rep([Irrep(g, [1]), Irrep(g, [2])])
    end

    @testset "SU(2) + 5 (Table 3)" begin
        _, R = lattice_site_rep(Irrep(SU(2), [4]))
        V = lattice_decay_vacua(R)
        @test length(V) == 4
        @test Set(_vlabel.(V)) == Set([([1], [4]), ([4], [1]), ([3], [2]), ([2], [3])])
        # flux tube sector p = congruency class of the odd-link irrep
        sec = Dict(_vlabel(v) => v.congruency[1][1].value for v in V)
        @test sec[([1], [4])] == 0 && sec[([3], [2])] == 0
        @test sec[([4], [1])] == 1 && sec[([2], [3])] == 1
        # energies: {3,2} lies below {1,4} by 1/4 (in units of g²)… C₁+C₂ = 11/4 vs 15/4
        E = Dict(_vlabel(v) => sum(v.casimirs) for v in V)
        @test E[([1], [4])] - E[([3], [2])] == 1
        # stable under raising the cutoff
        @test length(lattice_decay_vacua(R; casimir_cutoff = 40)) == 4
    end

    @testset "SU(4) + 15 (Table 3)" begin
        _, R = lattice_site_rep(adjoint_irrep(SU(4)))
        V = lattice_decay_vacua(R)
        @test length(V) == 8
        lab = Dict((v.odd[1][1].dynkin_labels, v.even[1][1].dynkin_labels) => v.congruency[1][1].value
                   for v in V)
        @test all(length(v.states) == 1 for v in V)
        expected = Dict(([0, 0, 0], [1, 1, 1]) => 0, ([1, 0, 1], [0, 1, 0]) => 0,
                        ([1, 1, 1], [0, 0, 0]) => 2, ([0, 1, 0], [1, 0, 1]) => 2,
                        ([1, 1, 0], [1, 0, 0]) => 3, ([0, 0, 1], [0, 1, 1]) => 3,
                        ([0, 1, 1], [0, 0, 1]) => 1, ([1, 0, 0], [1, 1, 0]) => 1)
        # (The paper's Table 3 puts {20̄,4} and {4̄,20} in its p = 1 sector; here p is the
        # N-ality of the odd-link irrep, and Kiwi's [1,1,0], [0,0,1] have N-ality 3.
        # The pairing of vacua into sectors is the same.)
        @test lab == expected
        @test length(lattice_decay_vacua(R; casimir_cutoff = 30)) == 8
    end

    @testset "SU(2)×SU(2) + (3,3) (Table 3)" begin
        g = SU(2)
        _, R = lattice_site_rep([Irrep(g, [2]), Irrep(g, [2])])
        V = lattice_decay_vacua(R)
        @test length(V) == 8
        got = Dict(_vlabel_multi(v) => Tuple(c.value for c in v.congruency[1]) for v in V)
        expected = Dict(
            ([[1, 1]], [[2, 4], [4, 2]]) => (0, 0), ([[1, 3], [3, 1]], [[2, 2]]) => (0, 0),
            ([[1, 2]], [[2, 3]]) => (0, 1), ([[3, 2]], [[2, 1]]) => (0, 1),
            ([[2, 1]], [[3, 2]]) => (1, 0), ([[2, 3]], [[1, 2]]) => (1, 0),
            ([[2, 4], [4, 2]], [[1, 1]]) => (1, 1), ([[2, 2]], [[1, 3], [3, 1]]) => (1, 1))
        @test got == expected
        @test length(lattice_decay_vacua(R; casimir_cutoff = 20)) == 8
    end

    @testset "SU(2)×SU(2) + (2,4) (Table 3)" begin
        g = SU(2)
        _, R = lattice_site_rep([Irrep(g, [1]), Irrep(g, [3])])
        V = lattice_decay_vacua(R)
        @test length(V) == 6
        got = Set(_vlabel_multi.(V))
        expected = Set([
            ([[1, 1]], [[3, 1]]), ([[3, 1]], [[1, 1]]), ([[2, 2]], [[2, 2]]),
            ([[1, 2]], [[2, 3], [3, 2]]), ([[2, 3], [3, 2]], [[1, 2]]), ([[2, 1]], [[2, 1]])])
        @test got == expected
        # the unbroken one-form symmetry is the diagonal Z₂: p = (N-ality₁ + N-ality₂) mod 2
        p(v) = sum(c.value for c in v.congruency[1]) % 2
        @test count(v -> p(v) == 0, V) == 3
        @test count(v -> p(v) == 1, V) == 3
        @test length(lattice_decay_vacua(R; casimir_cutoff = 20)) == 6
    end

    @testset "Appendix E: G₂, Spin(9), F₄" begin
        _, R = lattice_site_rep(adjoint_irrep(G_series(2)))
        V = lattice_decay_vacua(R)
        @test Set(_vlabel.(V)) == Set([([1], [64]), ([7], [14]), ([14], [7]), ([64], [1])])

        _, R = lattice_site_rep(Irrep(B_series(4), [0, 0, 0, 1]))
        V = lattice_decay_vacua(R)
        @test Set(_vlabel.(V)) == Set([([1], [44, 84, 128]), ([44, 84, 128], [1]), ([9], [9])])

        _, R = lattice_site_rep(Irrep(F_series(4), [0, 0, 0, 1]))
        V = lattice_decay_vacua(R)
        @test Set(_vlabel.(V)) == Set([([1], [4096]), ([26], [273]), ([273], [26]), ([4096], [1])])
    end

    @testset "Adjoint QCD₂: 2^rank vacua with labels in {0,1}" begin
        for g in (SU(3), SU(5), B_series(3), C_series(3), G_series(2))
            _, R = lattice_site_rep(adjoint_irrep(g))
            V = lattice_decay_vacua(R)
            @test length(V) == 2^lie_rank(g)
            for v in V
                @test length(v.states) == 1
                a = v.odd[1][1].dynkin_labels; b = v.even[1][1].dynkin_labels
                @test all(x -> x in (0, 1), a) && all(x -> x in (0, 1), b)
            end
            # every odd-link label in {0,1}^rank occurs exactly once
            @test Set(v.odd[1][1].dynkin_labels for v in V) ==
                  Set(collect(t) for t in Iterators.product(fill(0:1, lie_rank(g))...))
        end
    end

    @testset "USp(8) + 42 (Appendix E.8)" begin
        _, R = lattice_site_rep(Irrep(C_series(4), [0, 0, 0, 1]))
        V = lattice_decay_vacua(R)
        @test length(V) == 24
        trivial = [([1], [180224, 344064, 524288]), ([27], [21021, 42042, 63063]),
                   ([315], [4290, 10010, 14300]), ([4096], [330, 825, 1155]),
                   ([36], [36864]), ([594], [3696])]
        nontrivial = [([8], [85800]), ([48], [47040]), ([120], [13728]), ([160], [9360]),
                      ([792], [4752]), ([1232], [1728])]
        mirror((a, b)) = (b, a)
        expected = Set(vcat(trivial, mirror.(trivial), nontrivial, mirror.(nontrivial)))
        @test Set(_vlabel.(V)) == expected
        # 12 vacua in each flux tube sector (congruency class of the odd-link irrep)
        @test count(v -> v.congruency[1][1].value == 0, V) == 12
        @test count(v -> v.congruency[1][1].value == 1, V) == 12
        # the cutoff bounds the smaller-side Casimir: 10 is too small, 20 suffices
        @test length(lattice_decay_vacua(R; casimir_cutoff = 10)) == 18
        @test length(lattice_decay_vacua(R; casimir_cutoff = 20)) == 24
    end

    @testset "Decay-rule invariants" begin
        # On every example: each vacuum is a local minimum, members of a class have
        # equal Casimirs, r₂ ⊂ r₁ ⊗ R, and the list is closed under {r₁,r₂} ↔ {r₂,r₁}.
        for (g, l) in ((SU(2), [4]), (SU(4), [1, 0, 1]), (B_series(4), [0, 0, 0, 1]))
            _, R = lattice_site_rep(Irrep(g, l))
            V = lattice_decay_vacua(R)
            labels = Set(_vlabel.(V))
            @test all(((a, b),) -> (b, a) in labels, labels)
            for v in V, (r1, r2) in v.states
                T = tensor_product(r1[1], R)
                @test haskey(T.components, r2[1])
                @test quadratic_casimir(r2[1]) == minimum(quadratic_casimir.(keys(T.components)))
                @test (quadratic_casimir(r1[1]), quadratic_casimir(r2[1])) == v.casimirs
            end
        end
        # R must be self-conjugate
        @test_throws ArgumentError lattice_decay_vacua(Rep(Irrep(SU(3), [1, 0])))
    end
    @testset "Coset branching SO(dim λ)₁/G_k (Appendix E)" begin
        # vacuum counts of the IR TQFT agree with the decay rule on every simple example
        for (g, l, n) in ((SU(2), [4], 4), (SU(4), [1, 0, 1], 8), (G_series(2), [0, 1], 4),
                          (B_series(4), [0, 0, 0, 1], 3), (F_series(4), [0, 0, 0, 1], 4),
                          (C_series(4), [0, 0, 0, 1], 24), (SU(3), [1, 1], 4), (SU(2), [2], 2))
            λ = Irrep(g, l)
            @test coset_vacuum_count(λ) == n
            _, R = lattice_site_rep(λ)
            @test length(lattice_decay_vacua(R; casimir_cutoff = 25)) == n
        end
        # explicit branchings, Appendix E.1 and E.4: χ₁ + χ_v = Σ q^{h_μ} χ_μ
        b, k = coset_branching(Irrep(SU(2), [4]))
        @test k == 10
        @test b == Dict([0] => [(0, 1)], [4] => [(1, 1)], [6] => [(2, 1)], [10] => [(5, 1)])
        b, _ = coset_branching(adjoint_irrep(SU(4)))
        @test Set(keys(b)) == Set([[0, 0, 0], [1, 0, 1], [2, 1, 0], [0, 1, 2], [1, 2, 1],
                                   [0, 0, 4], [4, 0, 0], [0, 4, 0]])
        # USp(8)_7: the 24 weights listed in Appendix E.8
        b, _ = coset_branching(Irrep(C_series(4), [0, 0, 0, 1]))
        @test Set(keys(b)) == Set([[0,0,0,0], [0,0,2,0], [0,3,0,1], [1,0,3,0], [1,4,1,0],
            [2,2,0,2], [0,2,2,1], [1,4,1,1], [3,0,1,3], [0,3,0,3], [2,0,0,5], [0,0,0,7],
            [0,0,0,1], [0,1,2,0], [0,5,0,0], [1,2,1,1], [0,0,4,0], [2,4,0,1], [4,0,0,3],
            [0,4,2,0], [1,2,1,2], [0,5,0,2], [2,1,0,4], [0,0,0,6]])
        # a gapless coset (c_IR = 7/10 for SU(2) + 7) is detected
        @test_throws ErrorException coset_vacuum_count(Irrep(SU(2), [6]))
    end
    @testset "Decay rule = coset count on further gapped theories" begin
        # c_IR = 0 for all of these (symmetric-space embeddings G ⊂ SO(dim λ))
        for (g, l) in ((SU(3), [1, 1]), (B_series(2), [2, 0]), (SU(4), [0, 2, 0]),
                       (B_series(3), [2, 0, 0]), (D_series(4), [2, 0, 0, 0]),
                       (C_series(3), [0, 1, 0]), (C_series(4), [0, 1, 0, 0]),
                       (B_series(4), [2, 0, 0, 0]))
            λ = Irrep(g, l)
            I = dynkin_index(λ)
            @test dimension(λ) // 2 == I * dimension(g) // (I + dual_coxeter_number(g))
            _, R = lattice_site_rep(λ)
            @test length(lattice_decay_vacua(R)) == coset_vacuum_count(λ)
        end
    end

    # SU(8) + 70 (E₇/SU(8)): the coset SO(70)₁/SU(8)₁₀ has 144 vacua (36 per Z₄ flux
    # sector), but the decay rule finds only 116 (24, 34, 24, 34): a counterexample to the
    # conjecture.  These runs take several minutes, so they are opt-in.
    if get(ENV, "KIWI_SLOW_TESTS", "false") == "true"
        @testset "SU(8) + 70 (slow)" begin
            λ = Irrep(SU(8), [0, 0, 0, 1, 0, 0, 0])
            b, k = coset_branching(λ)
            @test k == 10
            @test length(b) == 144 && all(t -> t == [(t[1][1], 1)], values(b))
            nal(x) = sum(i * x[i] for i in eachindex(x))
            # J²-orbits (Z₄ ⊂ Z₈ simple currents) all have length 4: 36 vacua per sector
            J(μ) = [k - sum(μ); μ[1:end-1]]
            @test all(μ -> J(J(μ)) in keys(b) && J(J(μ)) != μ, keys(b))
            _, R = lattice_site_rep(λ)
            V = lattice_decay_vacua(R; casimir_cutoff = 40)
            @test length(V) == 116
            @test [count(v -> mod(nal(v.odd[1][1].dynkin_labels), 4) == p, V) for p in 0:3] == [24, 34, 24, 34]
        end
    end
end
