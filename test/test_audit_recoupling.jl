# Audit tests for the recoupling layer (src/recoupling): exact identities in the
# rational gauge, gauge-invariant data checked against independent formulas, outer
# multiplicities beyond su(3) (sp(4), G₂), and the safety of the memoisation caches.
using Test
using Kiwi
using LinearAlgebra
using SparseArrays

# TensorKitSectors is a test-only dependency; its checks below run when it is available
const _AUDIT_HAS_TKS = Base.find_package("TensorKitSectors") !== nothing
_AUDIT_HAS_TKS && @eval import TensorKitSectors

module _AuditRecoupling
using Kiwi, LinearAlgebra, SparseArrays
const RK = Kiwi
const Q = Rational{BigInt}
const FP = RK.Fp{RK._P61}

fus(a, b) = [Irrep(a.algebra, l) for l in keys(RK._fusion_rules(a, b))]
unit(g) = RK._unit(g)

# All Chevalley–Serre relations (both Serre relations, [H, F]) and the contravariance
# of the Shapovalov form, G Eᵢ = Fᵢᵀ G, checked exactly; weights against basis_weights.
function exact_relations(rep; T = Q)
    E, F, H = generators(rep; T)
    C = cartan_matrix(rep.algebra)
    n = length(E)
    ok = true
    for i in 1:n, j in 1:n
        ok &= iszero(E[i] * F[j] - F[j] * E[i] - (i == j ? H[i] : 0 * H[i]))
        ok &= iszero(H[i] * E[j] - E[j] * H[i] - C[j, i] * E[j])
        ok &= iszero(H[i] * F[j] - F[j] * H[i] + C[j, i] * F[j])
        if i != j
            Z, W = E[j], F[j]
            for _ in 1:(1 - C[j, i])
                Z = E[i] * Z - Z * E[i]
                W = F[i] * W - W * F[i]
            end
            ok &= iszero(Z) && iszero(W)
        end
    end
    G = RK._full_gram(irrep_module(rep; T))
    for i in 1:n
        ok &= G * Matrix(E[i]) == transpose(Matrix(F[i])) * G
    end
    bw = basis_weights(rep)
    ok &= length(bw) == dimension(rep)
    ok &= all(H[i][k, k] == bw[k][i] for i in 1:n, k in eachindex(bw))
    return ok
end

# Exact intertwining Δ(X) C = C X for X = Eᵢ, Fᵢ and exact orthogonality
# C_μᵀ (G_b ⊗ G_a) C_ν = δ_μν n_μ G_c of the raw Clebsch–Gordan tensor.
function exact_intertwiner_ok(a, b, c)
    ft = fusion_tensor(a, b, c; T = Q, normalized = false)
    Ea, Fa, _ = generators(a; T = Q); Eb, Fb, _ = generators(b; T = Q); Ec, Fc, _ = generators(c; T = Q)
    da, db, dc = dimension(a), dimension(b), dimension(c)
    N = size(ft.C, 4)
    ok = N == nsymbol(a, b, c) == length(ft.norms2)
    Ia, Ib = sparse(Q(1) * I, da, da), sparse(Q(1) * I, db, db)
    Ms = [reshape(ft.C[:, :, :, μ], da * db, dc) for μ in 1:N]
    for M in Ms, i in eachindex(Ea)
        ok &= iszero((kron(Ib, Ea[i]) + kron(Eb[i], Ia)) * M - M * Ec[i])
        ok &= iszero((kron(Ib, Fa[i]) + kron(Fb[i], Ia)) * M - M * Fc[i])
    end
    Gab = kron(ft.gram_b, ft.gram_a)
    for μ in 1:N, ν in 1:N
        ok &= transpose(Ms[μ]) * Gab * Ms[ν] == (μ == ν ? ft.norms2[μ] * ft.gram_c : zero(ft.gram_c))
    end
    return ok, N
end

# F- and R-moves in the (non-unitary) rational gauge, where the vertices are the raw
# intertwiners X_μ.  Expanding in the target vertices divides by their norms², so
#   F'[μ,ν,κ,λ] = F_raw[μ,ν,κ,λ] / (nᵇᶜ_f[κ] nᵃᶠ_d[λ]),   R'[μ,ν] = R_raw[μ,ν] / nᵇᵃ_c[ν].
# A vertex rescaling is a gauge transformation, so F' and R' satisfy the pentagon and
# hexagon equations exactly, in any field.
function Fg(a, b, c, d, e, f, T)
    r = fsymbol(a, b, c, d, e, f; T, normalized = false)
    nC, nD = r.norms[3], r.norms[4]
    return [r.F[μ, ν, κ, λ] / (nC[κ] * nD[λ]) for μ in axes(r.F, 1), ν in axes(r.F, 2),
            κ in axes(r.F, 3), λ in axes(r.F, 4)]
end
minv(R::AbstractMatrix{T}) where {T} = RK._solve(R, Matrix{T}(I, size(R, 1), size(R, 1)))   # exact inverse
function Rg(a, b, c, T)
    r = rsymbol(a, b, c; T, normalized = false)
    return [r.R[μ, ν] / r.norms[2][ν] for μ in axes(r.R, 1), ν in axes(r.R, 2)]
end

# pentagon in TensorKit's index conventions (cf. TensorKitSectors.pentagon_equation)
function exact_pentagon(a, b, c, d, T)
    ok = true; count = 0
    for f in fus(a, b), h in fus(c, d), g in fus(f, c), i in fus(b, h)
        for e in intersect(fus(g, d), fus(a, i))
            F1 = Fg(f, c, d, e, g, h, T); F2 = Fg(a, b, h, e, f, i, T)
            sz = (size(F1, 1), size(F1, 2), size(F1, 3), size(F2, 1), size(F2, 3), size(F2, 4))
            p1 = zeros(T, sz); p2 = zeros(T, sz)
            for idx in CartesianIndices(p1)
                λ, μ, ν, κ, ρ, σ = Tuple(idx)
                for τ in axes(F1, 4)
                    p1[idx] += F1[λ, μ, ν, τ] * F2[κ, τ, ρ, σ]
                end
            end
            for j in fus(b, c)
                G1 = Fg(a, b, c, g, f, j, T); G2 = Fg(a, j, d, e, g, i, T); G3 = Fg(b, c, d, i, j, h, T)
                any(isempty, (G1, G2, G3)) && continue
                for idx in CartesianIndices(p2)
                    λ, μ, ν, κ, ρ, σ = Tuple(idx)
                    for α in axes(G1, 3), β in axes(G1, 4), τ in axes(G2, 3)
                        p2[idx] += G1[κ, λ, α, β] * G2[β, μ, τ, σ] * G3[α, τ, ν, ρ]
                    end
                end
            end
            ok &= p1 == p2
            count += 1
        end
    end
    return ok, count
end

# both hexagons (cf. TensorKitSectors.hexagon_equation); for a symmetric braiding the
# second one uses the inverse braiding R⁻¹ (= the transpose in a unitary gauge)
function exact_hexagon(a, b, c, T)
    ok = true; count = 0
    for e in fus(c, a), f in fus(c, b), d in intersect(fus(e, b), fus(a, f))
        F = Fg(a, c, b, d, e, f, T)
        for (Rx, Ry, Rz) in ((Rg(c, a, e, T), Rg(c, b, f, T), g -> Rg(c, g, d, T)),
                             (minv(Rg(a, c, e, T)), minv(Rg(b, c, f, T)), g -> minv(Rg(g, c, d, T))))
            sz = (size(Rx, 1), size(F, 2), size(Ry, 2), size(F, 4))
            lhs = zeros(T, sz); rhs = zeros(T, sz)
            for idx in CartesianIndices(lhs)
                α, β, μ, ν = Tuple(idx)
                for λ in axes(F, 1), γ in axes(F, 3)
                    lhs[idx] += Rx[α, λ] * F[λ, β, γ, ν] * Ry[γ, μ]
                end
            end
            for g in fus(a, b)
                G1 = Fg(c, a, b, d, e, g, T); G2 = Fg(a, b, c, d, g, f, T)
                (isempty(G1) || isempty(G2)) && continue
                R = Rz(g)
                for idx in CartesianIndices(rhs)
                    α, β, μ, ν = Tuple(idx)
                    for δ in axes(G1, 3), σ in axes(G1, 4), ψ in axes(G2, 2)
                        rhs[idx] += G1[α, β, δ, σ] * R[σ, ψ] * G2[δ, ψ, μ, ν]
                    end
                end
            end
            ok &= lhs == rhs
            count += 1
        end
    end
    return ok, count
end

# Σ_c tr(R^{aa}_c) · mult_c(μ) = #{weights w of a with 2w = μ}: the weight-refined trace
# of the swap on V_a ⊗ V_a (tr of P∘(x⊗x) is χ_a(x²)), independent of any gauge.
function swap_trace_error(a)
    lhs = Dict{Vector{Int}, Float64}()
    for c in fus(a, a)
        t = tr(rsymbol(a, a, c))
        for w in basis_weights(c)
            lhs[w] = get(lhs, w, 0.0) + t
        end
    end
    rhs = Dict{Vector{Int}, Float64}()
    for w in basis_weights(a)
        rhs[2 .* w] = get(rhs, 2 .* w, 0.0) + 1
    end
    return maximum(abs(get(lhs, k, 0.0) - get(rhs, k, 0.0)) for k in union(keys(lhs), keys(rhs)))
end

# unitary F-move for fixed (a, b, c, d), all multiplicities
function F_unitarity_error(a, b, c)
    err = 0.0
    for d in unique(reduce(vcat, [fus(e, c) for e in fus(a, b)]))
        es = [e for e in fus(a, b) if nsymbol(e, c, d) > 0]
        fs = [f for f in fus(b, c) if nsymbol(a, f, d) > 0]
        blocks = [reshape(fsymbol(a, b, c, d, e, f), nsymbol(a, b, e) * nsymbol(e, c, d),
                          nsymbol(b, c, f) * nsymbol(a, f, d)) for e in es, f in fs]
        F = reduce(vcat, [reduce(hcat, blocks[i, :]) for i in axes(blocks, 1)])
        err = max(err, norm(F' * F - I, Inf), norm(F * F' - I, Inf))
    end
    return err
end

# F-symbol from the full Clebsch–Gordan tensors (TensorKit's definition), using the
# lowest basis vector of d instead of the highest-weight one
function F_from_tensors(a, b, c, d, e, f; T = Float64)
    A = fusion_tensor(a, b, e; T); B = fusion_tensor(e, c, d; T); C = fusion_tensor(b, c, f; T); D = fusion_tensor(a, f, d; T)
    k = dimension(d)
    G = zeros(T, size(A, 4), size(B, 4), size(C, 4), size(D, 4))
    for μ in axes(G, 1), ν in axes(G, 2), κ in axes(G, 3), λ in axes(G, 4)
        AB = reshape(reshape(A[:, :, :, μ], :, size(A, 3)) * B[:, :, k, ν], size(A, 1), size(A, 2), size(B, 2))
        CD = reshape(reshape(C[:, :, :, κ], :, size(C, 3)) * transpose(D[:, :, k, λ]), size(C, 1), size(C, 2), size(D, 1))
        G[μ, ν, κ, λ] = dot(AB, permutedims(CD, (3, 1, 2)))
    end
    return G
end

end # module _AuditRecoupling

@testset "Audit: recoupling" begin
    AR = _AuditRecoupling
    RK = Kiwi
    Q = AR.Q
    FP = AR.FP
    su3 = (Irrep(SU(3), 1, 0), Irrep(SU(3), 0, 1), Irrep(SU(3), 1, 1))
    sp4 = (Irrep(Sp(4), 1, 0), Irrep(Sp(4), 0, 1), Irrep(Sp(4), 1, 1), Irrep(Sp(4), 2, 0))   # 4, 5, 16, 10
    g2 = (Irrep(G_series(2), 1, 0), Irrep(G_series(2), 0, 1))                                # 7, 14

    @testset "returned arrays do not alias the caches" begin
        a = su3[3]
        F = fsymbol(a, a, a, a, a, a); F0 = copy(F); F .= 0
        @test fsymbol(a, a, a, a, a, a) == F0
        R = rsymbol(a, a, a); R0 = copy(R); R .= 0
        @test rsymbol(a, a, a) == R0
        C = fusion_tensor(a, a, a); C0 = copy(C); C .= 0
        @test fusion_tensor(a, a, a) == C0
        S = fusion_tensor(a, a, a; sparse = true); S0 = copy(S); nonzeros(S) .= 0
        @test fusion_tensor(a, a, a; sparse = true) == S0
        r = fsymbol(a, a, a, a, a, a; T = Q, normalized = false)
        rF, rn = copy(r.F), copy(r.norms[1])
        r.F .= 0; r.norms[1] .= 0
        r2 = fsymbol(a, a, a, a, a, a; T = Q, normalized = false)
        @test r2.F == rF && r2.norms[1] == rn
        rr = rsymbol(a, a, a; T = Q, normalized = false); rR = copy(rr.R); rr.R .= 0; rr.norms[2] .= 0
        @test rsymbol(a, a, a; T = Q, normalized = false).R == rR
        @test all(!iszero, rsymbol(a, a, a; T = Q, normalized = false).norms[2])
        ft = fusion_tensor(a, a, a; T = Q, normalized = false); ft.norms2 .= 0
        @test all(!iszero, fusion_tensor(a, a, a; T = Q, normalized = false).norms2)
        @test all(!iszero, intertwiner(a, a, a; T = Q).norms2)
    end

    @testset "SqrtRational hashing" begin
        x, y = SqrtRational(1, 1 // 4), SqrtRational(1, big(1) // 4)
        @test x == y && hash(x) == hash(y)
        @test length(Set([x, y, -x])) == 2
        @test zero(SqrtRational) == SqrtRational(0, 7 // 3) == SqrtRational(1, 0 // 1)   # zero is canonical
        @test hash(zero(SqrtRational)) == hash(SqrtRational(0, 7 // 3))
        @test float(SqrtRational(0, 7 // 3)) == 0
    end

    @testset "exact Chevalley–Serre relations (non-simply-laced and exceptional)" begin
        for rep in [Irrep(Sp(4), 2, 1), Irrep(SO(7), 0, 0, 1), Irrep(SO(7), 1, 0, 0), Irrep(Sp(6), 0, 0, 1),
                    Irrep(G_series(2), 1, 0), Irrep(G_series(2), 0, 1), Irrep(F_series(4), 0, 0, 0, 1),
                    Irrep(SO(9), 0, 0, 0, 1), Irrep(SO(8), 0, 1, 0, 0), Irrep(SU(4), 1, 1, 0)]
            @test AR.exact_relations(rep)
        end
        # modulo the reference prime as well
        @test AR.exact_relations(Irrep(G_series(2), 1, 0); T = FP)
        @test AR.exact_relations(Irrep(Sp(4), 1, 1); T = FP)
    end

    @testset "exact intertwiners, including outer multiplicity" begin
        for (a, b, c, N) in [(su3[3], su3[3], su3[3], 2), (sp4[4], sp4[3], sp4[3], 2), (sp4[3], sp4[3], sp4[4], 2),
                             (g2[1], g2[2], g2[1], 1), (g2[2], g2[2], g2[2], 1),
                             (Irrep(SO(7), 1, 0, 0), Irrep(SO(7), 0, 0, 1), Irrep(SO(7), 0, 0, 1), 1)]
            ok, n = AR.exact_intertwiner_ok(a, b, c)
            @test ok
            @test n == N
        end
    end

    @testset "exact pentagon and hexagon in the rational gauge" begin
        # over Q (su(3), multiplicity 2) and modulo 2⁶¹ − 1 (sp(4) and G₂ with multiplicity 2)
        ok, n = AR.exact_pentagon(su3[1], su3[3], su3[2], su3[3], Q)
        @test ok && n > 0
        for (a, b, c, d) in [(sp4[3], sp4[3], sp4[1], sp4[3]), (sp4[4], sp4[3], sp4[1], sp4[2]),
                             (g2[1], g2[2], g2[1], g2[1]), (su3[3], su3[3], su3[3], su3[1])]
            ok, n = AR.exact_pentagon(a, b, c, d, FP)
            @test ok && n > 0
        end
        ok, n = AR.exact_hexagon(su3[3], su3[3], su3[1], Q)
        @test ok && n > 0
        for (a, b, c) in [(sp4[3], sp4[3], sp4[1]), (sp4[4], sp4[3], sp4[2]), (g2[2], g2[1], g2[1])]
            ok, n = AR.exact_hexagon(a, b, c, FP)
            @test ok && n > 0
        end
    end

    @testset "unitarity and the full-contraction definition (sp(4), G₂, multiplicity)" begin
        @test AR.F_unitarity_error(sp4[3], sp4[3], sp4[1]) < 1e-12
        @test AR.F_unitarity_error(sp4[4], sp4[3], sp4[2]) < 1e-12
        @test AR.F_unitarity_error(g2[1], g2[2], g2[1]) < 1e-12
        a, b, c = sp4[3], sp4[3], sp4[1]
        nmult = 0
        for e in AR.fus(a, b), f in AR.fus(b, c), d in intersect(AR.fus(e, c), AR.fus(a, f))
            F = fsymbol(a, b, c, d, e, f)
            nmult += length(F) > 1
            # Float64 Clebsch–Gordan tensors of 16 ⊗ 16 carry O(1e-12) rounding errors (the
            # lowering recursion amplifies them); in BigFloat the agreement is to ~1e-60
            @test AR.F_from_tensors(a, b, c, d, e, f) ≈ F atol = 1e-10
            @test AR.F_from_tensors(a, b, c, d, e, f; T = BigFloat) ≈ fsymbol(a, b, c, d, e, f; T = BigFloat) atol = 1e-50
            @test fsymbol(a, b, c, d, e, f; T = BigFloat) ≈ F atol = 1e-13
        end
        @test nmult > 0
        # A-symbols are unitary; exact A, B agree with floating point
        for (x, y) in [(sp4[1], sp4[3]), (sp4[3], sp4[3]), (g2[1], g2[2]), (su3[3], su3[3])]
            for z in AR.fus(x, y)
                A = asymbol(x, y, z); B = bsymbol(x, y, z)
                @test norm(A' * A - I, Inf) < 1e-12
                @test norm(B' * B - I, Inf) < 1e-12
            end
        end
        for (x, y) in [(sp4[1], sp4[3]), (g2[1], g2[1])], z in AR.fus(x, y)
            @test float.(asymbol(x, y, z; T = Q)) ≈ asymbol(x, y, z) atol = 1e-13
            @test float.(bsymbol(x, y, z; T = Q)) ≈ bsymbol(x, y, z) atol = 1e-13
        end
        # raw F modulo the reference prime reduces the rational data (multiplicity 2)
        a, b, c = sp4[4], sp4[3], sp4[3]
        for e in AR.fus(a, b), f in AR.fus(b, c), d in intersect(AR.fus(e, c), AR.fus(a, f))
            nsymbol(a, b, e) * nsymbol(a, f, d) > 1 || continue
            r = fsymbol(a, b, c, d, e, f; T = Q, normalized = false)
            rp = fsymbol(a, b, c, d, e, f; T = FP, normalized = false)
            @test rp.F == FP.(r.F)
            @test all(rp.norms[i] == FP.(r.norms[i]) for i in 1:4)
        end
    end

    @testset "BigFloat scalars (no generic SVD in LinearAlgebra)" begin
        # outer multiplicity and nontrivial PRV conditions need null spaces / left inverses
        a = su3[3]
        Fx = fsymbol(a, a, a, a, a, a; T = Q)
        Fb = fsymbol(a, a, a, a, a, a; T = BigFloat)
        @test Fb isa Array{BigFloat, 4}
        @test maximum(abs.(BigFloat.(Fx) .- Fb)) < 1e-60
        for (x, y, z) in [(su3[1], su3[2], su3[3]), (a, a, a), (sp4[3], sp4[1], sp4[4]), (g2[1], g2[2], g2[1])]
            Cb = fusion_tensor(x, y, z; T = BigFloat)
            @test size(Cb, 4) == nsymbol(x, y, z) > 0
            @test maximum(abs.(Cb .- fusion_tensor(x, y, z))) < 1e-12
            for μ in axes(Cb, 4)
                M = reshape(Cb[:, :, :, μ], :, size(Cb, 3))
                @test maximum(abs.(M' * M - I)) < 1e-60
            end
        end
        @test maximum(abs.(twoj(a; T = BigFloat) .- twoj(a))) < 1e-14
        @test maximum(abs.(rsymbol(a, a, a; T = BigFloat) .- rsymbol(a, a, a))) < 1e-14
    end

    @testset "gauge-invariant data against independent formulas" begin
        reps = [Irrep(SU(2), 3), Irrep(SU(2), 4), su3[1], su3[3], Irrep(SU(3), 2, 0), sp4[1], sp4[2],
                Irrep(Sp(6), 0, 0, 1), Irrep(Sp(6), 1, 0, 0), Irrep(SO(7), 0, 0, 1), Irrep(SO(9), 0, 0, 0, 1),
                Irrep(SO(11), 0, 0, 0, 0, 1), Irrep(SO(10), 0, 0, 0, 1, 0), Irrep(SO(8), 0, 0, 0, 1), g2[1],
                Irrep(F_series(4), 0, 0, 0, 1), Irrep(E_series(7), 0, 0, 0, 0, 0, 1, 0)]
        # known Frobenius–Schur indicators of self-conjugate irreps (pseudoreal: −1)
        known = Dict(Irrep(SU(2), 3) => -1, Irrep(SU(2), 4) => 1, su3[3] => 1, sp4[1] => -1, sp4[2] => 1,
                     Irrep(Sp(6), 0, 0, 1) => -1, Irrep(Sp(6), 1, 0, 0) => -1, Irrep(SO(7), 0, 0, 1) => 1,
                     Irrep(SO(9), 0, 0, 0, 1) => 1, Irrep(SO(11), 0, 0, 0, 0, 1) => -1, Irrep(SO(8), 0, 0, 0, 1) => 1,
                     g2[1] => 1, Irrep(F_series(4), 0, 0, 0, 1) => 1, Irrep(E_series(7), 0, 0, 0, 0, 0, 1, 0) => -1)
        for a in reps
            g = a.algebra
            F = fsymbol(a, conjugate(a), a, a, AR.unit(g), AR.unit(g))[1]
            @test 1 / abs(F) ≈ dimension(a)                         # quantum = ordinary dimension
            @test onej(a) == sign(F)
            if is_self_conjugate(a)
                @test onej(a) == known[a]
                @test rsymbol(a, a, AR.unit(g))[1] ≈ known[a]       # swap eigenvalue on the invariant
                @test frobenius_schur_indicator(a) == known[a]
            end
        end
        # R² = 1 and the weight-refined swap trace, with multiplicities
        for a in [su3[3], Irrep(SU(3), 2, 1), sp4[3], g2[1], g2[2], Irrep(SO(7), 0, 1, 0)]
            @test all(norm(rsymbol(a, a, c)^2 - I, Inf) < 1e-12 for c in AR.fus(a, a))
            @test AR.swap_trace_error(a) < 1e-10
        end
    end
    if _AUDIT_HAS_TKS
        @testset "TensorKitSectors equations with outer multiplicity beyond su(3)" begin
            # TensorKitSectors' own test suite only samples sectors of dimension < 10, which
            # for sp(4) and G₂ never have outer multiplicity; check the 16 and 10 of sp(4)
            TKS = TensorKitSectors
            S = tensorkit_sector
            kw = (atol = 1e-11, rtol = 1e-11)
            @test TKS.Nsymbol(S(sp4[3]), S(sp4[3]), S(sp4[4])) == 2
            @test TKS.pentagon_equation(S(sp4[3]), S(sp4[3]), S(sp4[1]), S(sp4[3]); kw...)
            @test TKS.pentagon_equation(S(sp4[4]), S(sp4[3]), S(sp4[1]), S(sp4[2]); kw...)
            @test TKS.hexagon_equation(S(sp4[3]), S(sp4[3]), S(sp4[1]); kw...)
            @test TKS.hexagon_equation(S(g2[2]), S(g2[1]), S(g2[1]); kw...)
            @test TKS.triangle_equation(S(sp4[3]), S(sp4[4]); kw...)
            for (x, y) in [(sp4[3], sp4[3]), (sp4[4], sp4[3]), (g2[2], g2[1])], z in AR.fus(x, y)
                @test TKS.Asymbol(S(x), S(y), S(z)) ≈ asymbol(x, y, z) atol = 1e-12
                @test TKS.Bsymbol(S(x), S(y), S(z)) ≈ bsymbol(x, y, z) atol = 1e-12
            end
            @test TKS.frobenius_schur_phase(S(sp4[1])) == -1
            @test TKS.frobenius_schur_indicator(S(sp4[1])) == -1
            @test TKS.frobenius_schur_indicator(S(su3[1])) == 0
            # the sector API hands out fresh arrays as well
            s = S(su3[3])
            F = TKS.Fsymbol(s, s, s, s, s, s); F0 = copy(F); F .= 0
            @test TKS.Fsymbol(s, s, s, s, s, s) == F0
        end
    end
end
