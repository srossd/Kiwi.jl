# Explicit irreducible modules: weight-space bases and the matrices of the Chevalley
# generators Eᵢ, Fᵢ (simple roots only) between neighbouring weight spaces.
#
# Conventions (the "LieKiwi basis", `basis = :lowering`)
# ---------------------------------------------------
# * Weights of V(λ) are ordered by depth (the height of λ − μ), and within a depth
#   by decreasing Dynkin labels (lexicographically).  The highest weight comes first.
# * The contravariant (Shapovalov) form ⟨·,·⟩ is normalised by ⟨v_λ, v_λ⟩ = 1 and
#   satisfies ⟨Fᵢx, y⟩ = ⟨x, Eᵢy⟩; it is positive definite (compact real form).
# * The candidates spanning V(λ)_μ are the vectors Fᵢ b, for i = 1, …, n in turn and
#   b running over the basis of V(λ)_{μ+αᵢ} in order.  The basis of V(λ)_μ is the
#   first independent subfamily of the candidates, taken greedily in this order.
# * Exact arithmetic keeps these vectors (Gram matrix = Shapovalov form).  Over Q the
#   choice is decided exactly; over a prime field Fp{P} it is decided modulo the
#   reference prime 2⁶¹ − 1 and reused for every other P, so all primes reduce the same
#   rational basis.  The
#   orthonormal basis is their Gram–Schmidt orthonormalisation in the same order,
#   so that each new vector has positive overlap with its candidate.  With that
#   normalisation Fᵢ has nonnegative entries along the candidate it came from, and
#   for su(2) it reproduces the Condon–Shortley basis |j m⟩ with F = J₋.
#
# In an orthonormal basis Eᵢ = Fᵢᵀ.  In the exact basis Eᵢ = G⁻¹ Fᵢᵀ G.

"""
    WeightStructure

Weights of an irrep with multiplicities, in LieKiwi's canonical order, and the
neighbour tables `up[i, k]` / `down[i, k]` giving the index of `wₖ ± αᵢ` (or 0).
"""
struct WeightStructure
    irrep::Irrep
    weights::Vector{Vector{Int}}
    depth::Vector{Int}
    mult::Vector{Int}
    offset::Vector{Int}          # global basis index of the first vector of each weight space, minus 1
    index::Dict{Vector{Int}, Int}
    up::Matrix{Int}
    down::Matrix{Int}
end

Base.length(ws::WeightStructure) = length(ws.weights)

function WeightStructure(rep::Irrep)
    g = rep.algebra
    ad = algebra_data(g)
    n = ad.n
    λ = rep.dynkin_labels
    W, M = _full_character(g, λ)
    mult = Dict{Vector{Int}, Int}(zip(W, M))
    # depth by lowering from the top (every weight is reached by simple lowerings)
    depth = Dict{Vector{Int}, Int}(λ => 0)
    layer = [λ]
    d = 0
    while !isempty(layer)
        next = Vector{Vector{Int}}()
        d += 1
        for w in layer, i in 1:n
            v = w .- view(ad.α, :, i)
            if haskey(mult, v) && !haskey(depth, v)
                depth[v] = d
                push!(next, v)
            end
        end
        layer = next
    end
    length(depth) == length(mult) || error("weight system of $rep is not connected by lowering")
    weights = collect(keys(depth))
    sort!(weights, by = w -> (depth[w], map(-, w)))
    nw = length(weights)
    index = Dict(w => k for (k, w) in enumerate(weights))
    up = zeros(Int, n, nw); down = zeros(Int, n, nw)
    for (k, w) in enumerate(weights), i in 1:n
        up[i, k] = get(index, w .+ view(ad.α, :, i), 0)
        down[i, k] = get(index, w .- view(ad.α, :, i), 0)
    end
    m = [mult[w] for w in weights]
    off = cumsum(vcat(0, m))[1:nw]
    return WeightStructure(rep, weights, [depth[w] for w in weights], m, off, index, up, down)
end

"""
    IrrepModule{T}

An irreducible module with explicit matrices of the simple-root generators.

`F[i, k]` maps the weight space `k + αᵢ` (index `ws.up[i, k]`) to the weight space
`k`; `E[i, k]` maps weight space `k` to `k + αᵢ`.  Missing neighbours give 0×0
placeholders.  For an orthonormal basis `gram` is empty; otherwise `gram[k]` is the
Gram matrix of the basis of weight space `k`.

Weight spaces are built in order (by depth) and on demand: only the first
`built[]` weight spaces are filled in.  [`irrep_module`](@ref) returns a complete
module; the recoupling code works with partially built ones and calls
`_ensure!(M, k)` before it touches weight space `k`.  A partial module agrees with
the complete one on every weight space it has built.
"""
struct IrrepModule{T}
    ws::WeightStructure
    basis::Symbol
    F::Matrix{Matrix{T}}
    E::Matrix{Matrix{T}}
    gram::Vector{Matrix{T}}
    provenance::Vector{Vector{Tuple{Int, Int}}}   # (i, b): basis vector ∝ Fᵢ b (lowering basis)
    cache::Dict{Symbol, Any}
    lock::ReentrantLock
    built::Base.RefValue{Int}                     # weight spaces 1:built[] are filled in
    state::Base.RefValue{Any}                     # builder state while incomplete, else nothing
end

isorthonormal(M::IrrepModule) = isempty(M.gram)
Base.eltype(::IrrepModule{T}) where {T} = T
dimension(M::IrrepModule) = sum(M.ws.mult)
iscomplete(M::IrrepModule) = M.built[] == length(M.ws)

function Base.show(io::IO, M::IrrepModule{T}) where {T}
    print(io, "IrrepModule{$T}(", M.ws.irrep, ", basis = :", M.basis,
          isorthonormal(M) ? ", orthonormal" : ", Shapovalov",
          iscomplete(M) ? "" : ", $(M.built[]) of $(length(M.ws)) weight spaces built", ")")
end

"""
    _ensure!(M, k) -> M

Build the weight spaces of `M` up to and including the whole depth layer of weight
space `k` (`k = 0` builds nothing).
"""
function _ensure!(M::IrrepModule, k::Integer)
    k <= M.built[] && return M
    lock(M.lock) do
        k <= M.built[] && return
        ws = M.ws
        d = ws.depth[k]
        kend = k
        while kend < length(ws) && ws.depth[kend + 1] == d
            kend += 1
        end
        st = M.state[]
        for kk in (M.built[] + 1):kend
            _build_weight!(M, st, kk)
            M.built[] = kk
        end
        iscomplete(M) && (M.state[] = nothing)
    end
    return M
end
_ensure!(M::IrrepModule, ks::AbstractVector{<:Integer}) = _ensure!(M, maximum(ks; init = 0))
_ensure_all!(M::IrrepModule) = _ensure!(M, length(M.ws))

# ---------------------------------------------------------------------------
# Construction in the lowering basis
# ---------------------------------------------------------------------------
#
# Exact types build the unnormalised basis directly: the candidates' Gram matrix
# involves only weight spaces built earlier,
#
#     ⟨Fᵢu, Fⱼv⟩ = ⟨u, EᵢFⱼv⟩ = ⟨u, FⱼEᵢv⟩ + δᵢⱼ ⟨μ+αᵢ, αᵢ^∨⟩ ⟨u, v⟩.
#
# Floating-point types build the same (orthonormalised) basis, but must not run this
# recursion in the canonical basis itself: the canonical basis of a weight space is
# the Gram–Schmidt orthonormalisation of a fixed, often badly conditioned, set of
# candidates, and its rounding error is amplified by the condition number at every
# depth (for G₂ (1,3) the Gram matrices are wrong by O(1) at depth 30).  Instead the
# recursion runs in an auxiliary orthonormal basis of each weight space, the
# eigenbasis of the candidates' Gram matrix (the best-conditioned basis of their
# span; pivoted Cholesky for BigFloat, see `_aux_basis`), and the canonical basis is obtained from it by one orthogonal matrix Q per
# weight space:
#
#     F_canonical[i, k] = Q_k · F_aux[i, k] · Q_{k+αᵢ}ᵀ.
#
# The coordinates of the canonical candidates Fᵢb (b canonical in V_{μ+αᵢ}) in the
# auxiliary basis are Z = [F_aux[i, k] Q_{k+αᵢ}ᵀ]ᵢ, and Q_k comes from the QR
# decomposition of the selected columns of Z (positive diagonal).  Rounding errors
# then enter each weight space once instead of compounding with depth.

mutable struct _LoweringState{T}
    orthonormal::Bool
    exact_selection::Bool                 # always take the selection from the reference prime
    Faux::Matrix{Matrix{T}}               # floats: F in the auxiliary bases
    Q::Vector{Matrix{T}}                  # floats: canonical = Q · auxiliary coordinates
    selection_fallbacks::Int              # floats: weight spaces whose selection came from Fp
end

function _new_lowering_module(rep::Irrep, ::Type{T}; orthonormal::Bool = _isfloat(T),
                              exact_selection::Bool = false) where {T}
    orthonormal && !_isfloat(T) && error("an orthonormal basis needs a floating-point type")
    ws = WeightStructure(rep)
    n = size(ws.up, 1)
    nw = length(ws)
    empty = zeros(T, 0, 0)
    gram = orthonormal ? Matrix{T}[] : Vector{Matrix{T}}(undef, nw)
    orthonormal || (gram[1] = ones(T, 1, 1))
    prov = Vector{Vector{Tuple{Int, Int}}}(undef, nw)
    prov[1] = Tuple{Int, Int}[]
    Q = Vector{Matrix{T}}(undef, orthonormal ? nw : 0)
    orthonormal && (Q[1] = ones(T, 1, 1))
    st = _LoweringState{T}(orthonormal, exact_selection, orthonormal ? fill(empty, n, nw) : fill(empty, 0, 0),
                           Q, 0)
    M = IrrepModule{T}(ws, :lowering, fill(empty, n, nw), fill(empty, n, nw), gram, prov,
                       Dict{Symbol, Any}(), ReentrantLock(), Ref(1), Ref{Any}(st))
    nw == 1 && (M.state[] = nothing)
    return M
end

# candidates (i, u) of weight space k, and the offset of each i
function _candidates(ws::WeightStructure, k::Int)
    n = size(ws.up, 1)
    ups = [i for i in 1:n if ws.up[i, k] != 0]
    cands = Tuple{Int, Int}[]
    start = Dict{Int, Int}()
    for i in ups
        start[i] = length(cands)
        for u in 1:ws.mult[ws.up[i, k]]
            push!(cands, (i, u))
        end
    end
    return ups, cands, start
end

# matrix of EᵢFⱼ : V_{μ+αⱼ} → V_{μ+αᵢ} from the matrices F (E = Fᵀ if orthonormal)
function _EF_block(ws::WeightStructure, F, E, k::Int, i::Int, j::Int, ::Type{T}, orthonormal::Bool) where {T}
    ki, kj = ws.up[i, k], ws.up[j, k]
    Kij = zeros(T, ws.mult[ki], ws.mult[kj])
    if ws.up[j, ki] != 0                              # μ + αᵢ + αⱼ is a weight
        Ei = orthonormal ? transpose(F[i, kj]) : E[i, kj]
        mul!(Kij, F[j, ki], Ei)
    end
    if i == j
        h = ws.weights[ki][i]                         # ⟨μ + αᵢ, αᵢ^∨⟩
        for u in 1:ws.mult[ki]
            Kij[u, u] += h
        end
    end
    return Kij
end

function _build_weight!(M::IrrepModule{T}, st::_LoweringState{T}, k::Int) where {T}
    ws = M.ws
    ups, cands, start = _candidates(ws, k)
    nc = length(cands)
    m = ws.mult[k]
    rows(i) = (start[i] + 1):(start[i] + ws.mult[ws.up[i, k]])
    if st.orthonormal
        # Gram matrix of the auxiliary candidates Fᵢ b' (b' auxiliary basis of V_{μ+αᵢ})
        G = zeros(T, nc, nc)
        for i in ups, j in ups
            G[rows(i), rows(j)] = _EF_block(ws, st.Faux, nothing, k, i, j, T, true)
        end
        # auxiliary basis: a well-conditioned orthonormal basis of the span (eigenbasis)
        Y = _aux_basis(G, m)                          # candidates in the auxiliary basis
        Z = similar(Y)                                # canonical candidates in the auxiliary basis
        for i in ups
            ku = ws.up[i, k]
            st.Faux[i, k] = Y[:, rows(i)]
            Z[:, rows(i)] = st.Faux[i, k] * transpose(st.Q[ku])
        end
        sel = st.exact_selection ? nothing : _confident_greedy_select(Z, m)
        if sel === nothing
            sel = _exact_selection(M.ws.irrep, k)
            st.selection_fallbacks += 1
        end
        length(sel) == m || throw(_SelectionError(M.ws.irrep, ws.weights[k], length(sel), m))
        QR = qr(Z[:, sel])
        Qm = Matrix(QR.Q) * Diagonal(sign.(diag(QR.R)))
        st.Q[k] = Matrix(transpose(Qm))
        X = st.Q[k] * Z                               # canonical candidates in the canonical basis
        for i in ups
            M.F[i, k] = X[:, rows(i)]
            M.E[i, k] = Matrix(transpose(M.F[i, k]))
        end
    else
        K = Dict{Tuple{Int, Int}, Matrix{T}}()
        G = zeros(T, nc, nc)
        for i in ups, j in ups
            Kij = _EF_block(ws, M.F, M.E, k, i, j, T, false)
            K[(i, j)] = Kij
            G[rows(i), rows(j)] = M.gram[ws.up[i, k]] * Kij
        end
        sel = st.exact_selection ? _exact_selection(M.ws.irrep, k) : _greedy_select(G)
        length(sel) == m || throw(_SelectionError(M.ws.irrep, ws.weights[k], length(sel), m))
        GS = G[sel, sel]
        X = _solve(GS, G[sel, :])
        M.gram[k] = GS
        for i in ups
            M.F[i, k] = X[:, rows(i)]
            Ei = zeros(T, ws.mult[ws.up[i, k]], m)
            for (c, s) in enumerate(sel)
                (j, v) = cands[s]
                Ei[:, c] = K[(i, j)][:, v]
            end
            M.E[i, k] = Ei
        end
    end
    M.provenance[k] = cands[sel]
    return nothing
end

"""
    _lowering_module(rep, T; orthonormal, exact_selection) -> IrrepModule{T}

The complete module V(rep) in the lowering basis (see the conventions at the top of
this file).  With `exact_selection = true` the basis choice of every weight space is
taken from the module over the reference prime.
"""
_lowering_module(rep::Irrep, ::Type{T}; kwargs...) where {T} =
    _ensure_all!(_new_lowering_module(rep, T; kwargs...))

struct _SelectionError <: Exception
    rep::Irrep
    weight::Vector{Int}
    found::Int
    expected::Int
end
Base.showerror(io::IO, e::_SelectionError) =
    print(io, "basis selection for $(e.rep) at weight $(e.weight) found $(e.found) independent ",
          "vectors, expected $(e.expected)")

"""
    _exact_selection(rep, k) -> Vector{Int}

The greedy basis choice of weight space `k` (positions among its candidates),
decided in exact arithmetic modulo a large prime (a false dependence would show up
as a wrong multiplicity, which is checked against Freudenthal's formula).
"""
function _exact_selection(rep::Irrep, k::Int)
    k == 1 && return Int[]
    M = _ensure!(_module(rep, :lowering, Fp{_P61}), k)
    _, cands, _ = _candidates(M.ws, k)
    pos = Dict(c => p for (p, c) in enumerate(cands))
    return [pos[p] for p in M.provenance[k]]
end

# ---------------------------------------------------------------------------
# Cache and public constructors
# ---------------------------------------------------------------------------

const _MODULE_CACHE = Dict{Tuple{LieAlgebra, Vector{Int}, Symbol, DataType}, Any}()
const _MODULE_LOCK = ReentrantLock()

# the cached (possibly partially built) module
function _module(rep::Irrep, basis::Symbol, ::Type{T}) where {T}
    key = (rep.algebra, rep.dynkin_labels, basis, T)
    lock(_MODULE_LOCK) do
        get!(_MODULE_CACHE, key) do
            _new_module(rep, basis, T)
        end
    end::IrrepModule{T}
end

"""
    irrep_module(rep::Irrep; basis = :lowering, T = Float64) -> IrrepModule

Explicit module for `rep` with matrices of the simple-root generators.

* `basis = :lowering` — LieKiwi's basis (see the conventions at the top of
  `recoupling/modules.jl`), for every simple Lie algebra.
* `basis = :gelfand_tsetlin` — the Gelfand–Tsetlin basis (su(N) only).

`T` is the scalar type: `Float64` or `BigFloat` give an orthonormal basis;
`Rational{BigInt}` or `Fp{P}` give the exact, unnormalised lowering basis (with its
Gram matrices).
"""
irrep_module(rep::Irrep; basis::Symbol = :lowering, T::Type = Float64) =
    _ensure_all!(_module(rep, basis, T))

function _new_module(rep::Irrep, basis::Symbol, ::Type{T}) where {T}
    if basis == :lowering
        _isfloat(T) && return _new_lowering_module(rep, T)
        # Over other primes, reuse the selection decided modulo the reference prime 2⁶¹ − 1,
        # so that every prime computes residues of the same canonical (rational) basis; a
        # selection that is singular modulo P then fails in the exact solve.
        exact_selection = T <: Fp && T !== Fp{_P61}
        return _new_lowering_module(rep, T; orthonormal = false, exact_selection)
    elseif basis == :gelfand_tsetlin
        return _gt_module(rep, T)
    else
        throw(ArgumentError("unknown basis $basis (use :lowering or :gelfand_tsetlin)"))
    end
end

"""
    clear_recoupling_cache!()

Empty the in-memory caches of modules, intertwiners and recoupling symbols (the
on-disk cache, if enabled, is left alone; see [`clear_disk_cache!`](@ref)).
"""
function clear_recoupling_cache!()
    lock(_MODULE_LOCK) do
        empty!(_MODULE_CACHE)
    end
    _clear_intertwiner_cache!()
    return nothing
end

# ---------------------------------------------------------------------------
# Generators as full matrices
# ---------------------------------------------------------------------------

"""
    generators(rep::Irrep; basis = :lowering, T = Float64) -> (E, F, H)

Matrices of the Chevalley generators `Eᵢ`, `Fᵢ`, `Hᵢ` (i = 1, …, rank) in the basis of
[`irrep_module`](@ref), as vectors of sparse matrices.  They satisfy
`[Eᵢ, Fⱼ] = δᵢⱼ Hᵢ`, `[Hᵢ, Eⱼ] = Cⱼᵢ Eⱼ` and the Serre relations; in an orthonormal
basis `Eᵢ = Fᵢᵀ`.  Basis vectors are ordered by weight (see [`basis_weights`](@ref)).
"""
function generators(rep::Irrep; basis::Symbol = :lowering, T::Type = Float64)
    M = irrep_module(rep; basis, T)
    ws = M.ws
    n = size(ws.up, 1)
    d = dimension(M)
    Es = SparseMatrixCSC{T, Int}[]
    Fs = SparseMatrixCSC{T, Int}[]
    Hs = SparseMatrixCSC{T, Int}[]
    for i in 1:n
        Ei = spzeros(T, d, d); Fi = spzeros(T, d, d); Hi = spzeros(T, d, d)
        for k in 1:length(ws)
            r = (ws.offset[k] + 1):(ws.offset[k] + ws.mult[k])
            for a in r
                Hi[a, a] = ws.weights[k][i]
            end
            ku = ws.up[i, k]
            ku == 0 && continue
            ru = (ws.offset[ku] + 1):(ws.offset[ku] + ws.mult[ku])
            Fi[r, ru] = M.F[i, k]
            Ei[ru, r] = M.E[i, k]
        end
        push!(Es, Ei); push!(Fs, Fi); push!(Hs, Hi)
    end
    return Es, Fs, Hs
end

"""
    basis_weights(rep::Irrep; basis = :lowering) -> Vector{Vector{Int}}

The weight (Dynkin labels) of each basis vector of [`irrep_module`](@ref), in order.
"""
function basis_weights(rep::Irrep; basis::Symbol = :lowering)
    ws = basis == :lowering ? WeightStructure(rep) : irrep_module(rep; basis).ws
    out = Vector{Vector{Int}}()
    for (k, w) in enumerate(ws.weights), _ in 1:ws.mult[k]
        push!(out, w)
    end
    return out
end
