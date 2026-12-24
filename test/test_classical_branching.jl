using Test
using LieKiwi

# Every irrep of `g` with Dynkin labels ≤ maxlab and dimension ≤ maxdim
function _small_irreps(g, maxdim; maxlab = 2)
    out = Irrep[]
    for a in Iterators.product(fill(0:maxlab, g.rank)...)
        r = Irrep(g, collect(a))
        dimension(r) <= maxdim && push!(out, r)
    end
    return out
end

_agree(e, r) = decompose(r, e; method = :plethysm) == decompose(r, e; method = :projection)
_all_agree(e; maxdim = 400, maxlab = 2) = all(r -> _agree(e, r), _small_irreps(e.source, maxdim; maxlab = maxlab))

@testset "Plethysm branching: identity embeddings" begin
    # restricting through the identity must give back the irrep: checks the
    # universal characters, spinor formulas and the so(2n) chirality split
    for g in [SU(2), SU(3), SU(4), SO(5), SO(7), Sp(4), Sp(6), SO(6), SO(8), SO(10)]
        e = identity_embedding(g)
        for r in _small_irreps(g, 1000)
            @test decompose(r, e; method = :plethysm) == Rep(r)
        end
    end
end

@testset "Plethysm branching: regular and Levi subalgebras" begin
    for g in [SU(3), SU(4), SO(7), Sp(6), SO(8), SO(10)]
        for k in 0:g.rank
            k == 0 && g.series === :A && continue
            @test _all_agree(regular_embedding(g, [k]); maxdim = 300)
        end
        @test _all_agree(levi_embedding(g, [1, g.rank]); maxdim = 200)
        @test _all_agree(principal_embedding(g); maxdim = 300)
    end
end

@testset "Plethysm branching: special subalgebras" begin
    G2, F4 = LieAlgebra(:G, 2), LieAlgebra(:F, 4)
    for (R, kinds) in [(Irrep(G2, [1, 0]), (:auto, :SU)),           # so(7), su(7) ⊃ G2
                       (Irrep(SU(3), [1, 1]), (:auto,)),             # so(8) ⊃ su(3)
                       (Irrep(SU(3), [2, 0]), (:auto,)),             # su(6) ⊃ su(3)
                       (Irrep(SU(2), [3]), (:auto, :SU)),            # sp(4), su(4) ⊃ su(2)
                       (Irrep(SU(2), [4]), (:auto,)),                # so(5) ⊃ su(2)
                       (Irrep(Sp(4), [0, 1]), (:auto,)),             # so(5) ≅ sp(4)
                       (Irrep(SU(4), [0, 1, 0]), (:auto,)),          # so(6) ≅ su(4)
                       (Irrep(SO(7), [0, 0, 1]), (:auto,)),          # so(8) ⊃ so(7) (triality)
                       (Irrep(SO(8), [0, 0, 0, 1]), (:auto,)),       # so(8) outer automorphism
                       (ProductIrrep(SU(2) × SU(3), [1], [1, 0]), (:auto,)),   # su(6) ⊃ su(2) × su(3)
                       (ProductIrrep(SU(2) × SU(2), [2], [2]), (:auto,)),      # so(9) ⊃ so(3) × so(3)
                       (ProductIrrep(Sp(4) × SU(2), [1, 0], [1]), (:auto,)),   # so(8) ⊃ sp(4) × sp(2)
                       (ProductIrrep(SU(2) × SU(2), [1], [2]), (:auto,)),      # sp(6) ⊃ sp(2) × so(3)
                       (ProductRep(ProductIrrep(SU(2) × U1(:q), [1], 1//2)) +   # u(1) in the target
                        ProductRep(ProductIrrep(SU(2) × U1(:q), [0], -1)) +
                        ProductRep(ProductIrrep(SU(2) × U1(:q), [0], 0)), (:auto,))]
        for kind in kinds
            e = embedding_from_rep(R; kind = kind)
            @test _all_agree(e; maxdim = 400)
        end
    end
    # so(26) ⊃ F4 (the 26 of F4): spinors and chiral irreps of a rank-13 algebra
    e = embedding_from_rep(Irrep(F4, [0, 0, 0, 1]))
    for a in ([zeros(Int, 12); 1], [zeros(Int, 11); 1; 0], [1; zeros(Int, 11); 1])
        @test _agree(e, Irrep(SO(26), a))
    end
    # su(27) ⊃ E6 on Λ³
    E6 = LieAlgebra(:E, 6)
    e = embedding_from_rep(Irrep(E6, [1, 0, 0, 0, 0, 0]))
    @test _agree(e, Irrep(SU(27), [0, 0, 1, zeros(Int, 23)...]))
end

@testset "Plethysm branching: method selection" begin
    e = embedding_from_rep(Irrep(LieAlgebra(:F, 4), [0, 0, 0, 1]))
    R = Irrep(SO(26), [zeros(Int, 11); 1; 1])               # dimension 9 657 700
    X = decompose(R, e)                                      # :auto takes the plethysm route
    @test dimension(X) == dimension(R)
    @test decompose(Rep(R), e; method = :plethysm) == X
    E8 = LieAlgebra(:E, 8)
    @test_throws ErrorException decompose(adjoint_irrep(E8), regular_embedding(E8, [1]); method = :plethysm)
    @test_throws ErrorException decompose(Irrep(SU(3), [1, 0]), identity_embedding(SU(3)); method = :foo)
end

@testset "Weyl group orders of large classical algebras" begin
    @test weyl_group_order(SU(21)) == factorial(big(21))
    @test weyl_group_order(SO(40)) == big(2)^19 * factorial(big(20))
    @test weyl_group_order(SU(5)) isa Int
end
