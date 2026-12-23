# Kiwi irreps as TensorKitSectors sectors, checked with TensorKitSectors' own test suite
# (pentagon, hexagon, triangle, unitarity, fusion tensors vs F/A/B/R/Frobenius–Schur data).
using Test
using Kiwi
import TensorKitSectors
using TensorKitSectors: Fsymbol, Nsymbol, dual, unit

include(joinpath(dirname(dirname(pathof(TensorKitSectors))), "test", "testsuite.jl"))

@testset "TensorKitSectors extension" begin
    I = tensorkit_sector(Kiwi.SU(3))
    s = tensorkit_sector(Irrep(Kiwi.SU(3), 1, 1))
    @test s isa I
    @test Irrep(s) == Irrep(Kiwi.SU(3), 1, 1)
    @test Nsymbol(s, s, s) == 2
    @test Fsymbol(s, s, s, s, s, s) ≈ fsymbol(Irrep(s), Irrep(s), Irrep(s), Irrep(s), Irrep(s), Irrep(s))
    @test dual(tensorkit_sector(Irrep(Kiwi.SU(3), 1, 0))) == tensorkit_sector(Irrep(Kiwi.SU(3), 0, 1))
    for g in (Kiwi.SU(3), Kiwi.Sp(4), Kiwi.G_series(2))
        SectorTestSuite.test_sector(tensorkit_sector(g))
    end

    # u(1) with arbitrary rational charges
    U = tensorkit_sector(Kiwi.U1())
    vals = collect(Iterators.take(values(U), 200))
    @test allunique(vals) && issorted(vals)
    @test all(i -> TensorKitSectors.findindex(values(U), vals[i]) == i, eachindex(vals))
    @test tensorkit_sector(Kiwi.U1Irrep(Kiwi.U1(:Y), 1 // 6)) in vals
    x = AffineCharge(:x)
    @test_throws ArgumentError tensorkit_sector(Kiwi.U1Irrep(Kiwi.U1(:Y; charge_type = AffineCharge), x))
    SectorTestSuite.test_sector(U)

    # product algebras
    G = Kiwi.ProductAlgebra(Kiwi.SU(3), Kiwi.SU(2), Kiwi.U1(:Y))
    Q = Kiwi.ProductIrrep(G, [1, 0], [1], 1 // 6)
    @test tensorkit_sector(Q) isa tensorkit_sector(G)
    @test TensorKitSectors.dim(tensorkit_sector(Q)) == 6
    SectorTestSuite.test_sector(tensorkit_sector(Kiwi.ProductAlgebra(Kiwi.SU(2), Kiwi.U1(:Y))))

    # other scalar types
    B = tensorkit_sector(Kiwi.SU(3); T = BigFloat)
    b = tensorkit_sector(Irrep(Kiwi.SU(3), 1, 1); T = BigFloat)
    @test b isa B && TensorKitSectors.sectorscalartype(B) == BigFloat
    @test Fsymbol(b, b, b, b, b, b) isa Array{BigFloat, 4}
    @test TensorKitSectors.sqrtdim(b)^2 ≈ big(8) rtol = 1e-70
    @test eval(Meta.parse(repr(b))) == b && eval(Meta.parse(repr(B))) == B
    @test_throws ArgumentError tensorkit_sector(Kiwi.SU(3); T = Rational{BigInt})

    # Kiwi's operators under TensorKit's names
    q = Irrep(Kiwi.SU(3), 1, 0)
    @test TensorKitSectors.:⊗(q, q) == Kiwi.:⊗(q, q)
    @test TensorKitSectors.:⊠(q, q) == Kiwi.:⊠(q, q)
end
