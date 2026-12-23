module KiwiTensorKitExt

# Kiwi's invariant tensors as TensorKit tensors, and contractions of them.
# The sectors themselves are defined in KiwiTensorKitSectorsExt.  Everything here except
# the Lie algebra action works at the level of sectors, hence also for product algebras.

import Kiwi
using Kiwi: AbstractIrrep, LieAlgebra, tensorkit_sector, tensorkit_space, conjugate,
            fusion_vertex, invariant_vertex, cup_tensor, generator_tensor, d_tensor
using LinearAlgebra: I
using TensorKit
using TensorKit: TensorOperations, Nsymbol, GenericFusion, FusionStyle, frobenius_schur_phase, unit
using TensorKit.TensorOperations: ncon

# ---------------------------------------------------------------------------
# Spaces and vertices
# ---------------------------------------------------------------------------

_space(s::I, n::Int = 1) where {I <: Sector} = Vect[I](s => n)

Kiwi.tensorkit_space(r::AbstractIrrep; T::Type = Float64) = _space(tensorkit_sector(r; T))
function Kiwi.tensorkit_space(X::Union{Kiwi.Rep, Kiwi.ProductRep}; T::Type = Float64)
    I = tensorkit_sector(X.algebra; T)
    return Vect[I](tensorkit_sector(r; T) => Int(m) for (r, m) in X.components)
end

_nsymbol(a::AbstractIrrep, b::AbstractIrrep, c::AbstractIrrep) =
    Int(Nsymbol(tensorkit_sector(a), tensorkit_sector(b), tensorkit_sector(c)))

# multiplicity label of the first vertex of a fusion tree
_label(f) = FusionStyle(f) isa GenericFusion ? f.vertices[1] : 1

# coefficients (channels × columns) selected by `μ`, and whether to keep a multiplicity leg
_coefficients(::Colon, N, T) = (Matrix{T}(I, N, N), true)
_coefficients(μ::Integer, N, T) = (Matrix{T}(I, N, N)[:, [Kiwi._check_channel(μ, N)]], false)
function _coefficients(u::AbstractVector{<:Number}, N, T)
    length(u) == N || throw(ArgumentError("$(length(u)) coefficients given for multiplicity $N"))
    return (reshape(Vector{T}(u), N, 1), false)
end
function _coefficients(::Nothing, N, T)
    N == 1 || throw(ArgumentError("multiplicity $N: give a label in 1:$N, a vector of coefficients, or `:`"))
    return (ones(T, 1, 1), false)
end

# the tensor whose first vertex has the coefficients U[:, j], for the index j of the multiplicity leg
function _vertex_tensor(codomain, domain, U)
    t = zeros(eltype(U), codomain ← domain)
    for (f₁, f₂) in fusiontrees(t)
        t[f₁, f₂] .= reshape(U[_label(f₁), :], size(t[f₁, f₂]))
    end
    return t
end
_multiplicity_space(V, U) = _space(unit(sectortype(V)), size(U, 2))

function Kiwi.fusion_vertex(a::AbstractIrrep, b::AbstractIrrep, c::AbstractIrrep, μ = nothing;
                            T::Type = Float64)
    Kiwi._common_algebra((a, b, c))
    U, keep = _coefficients(μ, _nsymbol(a, b, c), T)
    Va, Vb, Vc = tensorkit_space(a; T), tensorkit_space(b; T), tensorkit_space(c; T)
    return _vertex_tensor(Va ⊗ Vb, keep ? Vc ⊗ _multiplicity_space(Vc, U) : ProductSpace(Vc), U)
end

# In TensorKit's tree basis the invariants are a ⊗ b → c̄ (μ), c̄ ⊗ c → 1; the last vertex is
# Z_c̄/√dim(c) = ϰ_c Z_cᵀ/√dim(c), whereas `threej` closes with Z_c.
function Kiwi.invariant_vertex(a::AbstractIrrep, b::AbstractIrrep, c::AbstractIrrep, μ = nothing;
                               T::Type = Float64)
    Kiwi._common_algebra((a, b, c))
    if μ isa Union{Symbol, Kiwi.Partition}
        μ = Kiwi.symmetric_channels(a, b, c; T).U[:, Kiwi._channel_of_type(μ, a, b, c)]
    end
    U, keep = _coefficients(μ, _nsymbol(a, b, conjugate(c)), T)
    Va, Vb, Vc = tensorkit_space(a; T), tensorkit_space(b; T), tensorkit_space(c; T)
    ϰ = frobenius_schur_phase(tensorkit_sector(c; T))
    return _vertex_tensor(Va ⊗ Vb ⊗ Vc, keep ? ProductSpace(_multiplicity_space(Vc, U)) : one(Vc), ϰ * U)
end

function Kiwi.cup_tensor(a::AbstractIrrep; T::Type = Float64)
    V = tensorkit_space(a; T)
    t = zeros(T, V ⊗ tensorkit_space(conjugate(a); T) ← one(V))
    for (f₁, f₂) in fusiontrees(t)
        t[f₁, f₂] .= sqrt(T(Kiwi.dimension(a)))
    end
    return t
end

# ---------------------------------------------------------------------------
# Generators, f and d
# ---------------------------------------------------------------------------

function Kiwi.generator_tensor(r::Kiwi.Irrep; T::Type = Float64)
    adj = Kiwi.adjoint_irrep(r.algebra)
    if Kiwi.is_trivial(r)
        V = tensorkit_space(r; T)
        return zeros(T, V ← tensorkit_space(adj; T) ⊗ V)
    end
    return copy(fusion_vertex(adj, r, r, Kiwi._generator_coefficients(r, T); T)')
end

Kiwi.f_tensor(g::LieAlgebra; T::Type = Float64) = generator_tensor(Kiwi.adjoint_irrep(g); T)

function Kiwi.d_tensor(g::LieAlgebra; T::Type = Float64)
    g.series == :A && g.rank >= 2 ||
        throw(ArgumentError("the symmetric invariant dᵃᵇᶜ exists only for su(n) with n ≥ 3, not for $g"))
    t = generator_tensor(Kiwi.Irrep(g, [i == 1 ? 1 : 0 for i in 1:g.rank]); T)
    @tensor d[c; a b] := 2 * t[x; a y] * t[y; b z] * conj(t[x; c z]) +
                         2 * t[x; b y] * t[y; a z] * conj(t[x; c z])
    return d
end

# ---------------------------------------------------------------------------
# General diagrams
# ---------------------------------------------------------------------------

# Order of the contracted indices that makes `ncon` follow the cheapest contraction tree.
function _contraction_order(network, cost)
    length(network) < 2 && return nothing
    tree, _ = TensorOperations.optimaltree(network, cost)
    order = Int[]
    function visit(node)
        node isa Integer && return network[node]
        l, r = visit(node[1]), visit(node[2])
        append!(order, filter(in(r), l))
        return symdiff(l, r)
    end
    visit(tree)
    return order
end

# the tensors of the vertex n, one per channel
function _vertex_tensors(D, n, μ, T)
    rs = Kiwi._leg_irreps(D, n)
    if μ isa AbstractTensorMap
        W = ProductSpace(map(r -> tensorkit_space(r; T), rs)...)
        space(μ) == (W ← one(W)) || throw(SpaceMismatch(
            "the tensor of vertex $n is in $(space(μ)), but its legs need $(W ← one(W))"))
        return [μ]
    end
    μ isa Colon && return [invariant_vertex(rs..., k; T) for k in 1:_nsymbol(rs[1], rs[2], conjugate(rs[3]))]
    μ isa AbstractMatrix && return [invariant_vertex(rs..., u; T) for u in eachcol(μ)]
    return [invariant_vertex(rs..., μ; T)]
end

function Kiwi._contract_with_tensorkit(D::Kiwi._Diagram, coefficients, open, T::Type)
    second_ends = [x for v in D.vertices for (x, second) in v if second]
    outer = D.edges[setdiff(eachindex(D.edges), second_ends)]
    legs = open === nothing ? outer : collect(Any, open)
    (issetequal(legs, outer) && allunique(legs)) ||
        throw(ArgumentError("`open` must list the labels that appear once: $(join(repr.(outer), ", "))"))

    # labels for ncon: the number of a contracted edge, and −1, −2, … for the open legs
    label = [(i = findfirst(isequal(x), legs); i === nothing ? n : -i) for (n, x) in enumerate(D.edges)]
    network = [[label[x] for (x, _) in v] for v in D.vertices]
    cost = Dict(label[x] => Float64(Kiwi.dimension(r)) for (x, r) in enumerate(D.irreps))

    # tensors of each vertex, with second ends turned into dual legs
    tensors = map(eachindex(D.vertices)) do n
        ts = _vertex_tensors(D, n, coefficients[n], T)
        v = D.vertices[n]
        for (k, (x, second)) in enumerate(v)
            second || continue
            cup = cup_tensor(D.irreps[x]; T)
            inds = [i == k ? 1 : -i for i in eachindex(v)]
            ts = [ncon([t, cup], [inds, [-k, 1]], [false, true]) for t in ts]
        end
        ts
    end

    order = _contraction_order(network, cost)
    conjlist = fill(false, length(network))
    function value(ks)
        x = ncon(Any[ts[k] for (ts, k) in zip(tensors, ks)], network, conjlist; order)
        return isempty(legs) && !(x isa Number) ? TensorOperations.tensorscalar(x) : x
    end
    # one index for each vertex with free channels
    free = [μ isa Union{Colon, AbstractMatrix} for μ in coefficients]
    any(free) || return value(ones(Int, length(tensors)))
    sizes = Tuple(length.(tensors[free]))
    prod(sizes) == 0 && isempty(legs) && return zeros(T, sizes)
    return map(CartesianIndices(sizes)) do K
        ks = ones(Int, length(tensors))
        ks[free] .= Tuple(K)
        value(ks)
    end
end

end # module
