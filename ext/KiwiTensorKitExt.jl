module KiwiTensorKitExt

# Kiwi's invariant tensors as TensorKit tensors, and contractions of them.
# The sectors themselves are defined in KiwiTensorKitSectorsExt.  Everything here except
# the Lie algebra action works at the level of sectors, hence also for product algebras.

import Kiwi
using Kiwi: AbstractIrrep, LieAlgebra, tensorkit_sector, tensorkit_space, conjugate,
            fusion_vertex, invariant_vertex, cup_tensor, generator_tensor, d_tensor
using LinearAlgebra: dot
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

_same_algebra(rs::AbstractIrrep...) =
    all(r -> r.algebra == first(rs).algebra, rs) ||
        throw(ArgumentError("irreps of different algebras: " * join(unique(string(r.algebra) for r in rs), ", ")))

# multiplicity label of the first vertex of a fusion tree
_label(f) = FusionStyle(f) isa GenericFusion ? f.vertices[1] : 1

# coefficients (channels × columns) selected by `μ`, and whether to keep a multiplicity leg
_channels(::Colon, N, T) = (T[i == j for i in 1:N, j in 1:N], true)
function _channels(μ::Integer, N, T)
    1 <= μ <= N || throw(ArgumentError("multiplicity label $μ out of range 1:$N"))
    return (reshape(T[i == μ for i in 1:N], N, 1), false)
end
function _channels(u::AbstractVector{<:Number}, N, T)
    length(u) == N || throw(ArgumentError("$(length(u)) coefficients given for multiplicity $N"))
    return (reshape(Vector{T}(u), N, 1), false)
end
function _channels(::Nothing, N, T)
    N == 1 || throw(ArgumentError("multiplicity $N: give a label in 1:$N, a vector of coefficients, or `:`"))
    return (ones(T, 1, 1), false)
end

function Kiwi.fusion_vertex(a::AbstractIrrep, b::AbstractIrrep, c::AbstractIrrep, μ = nothing;
                            T::Type = Float64)
    _same_algebra(a, b, c)
    U, keep = _channels(μ, _nsymbol(a, b, c), T)
    Va, Vb, Vc = tensorkit_space(a; T), tensorkit_space(b; T), tensorkit_space(c; T)
    M = _space(unit(sectortype(Va)), size(U, 2))
    t = zeros(T, Va ⊗ Vb ← (keep ? Vc ⊗ M : ProductSpace(Vc)))
    for (f₁, f₂) in fusiontrees(t)
        t[f₁, f₂] .= reshape(U[_label(f₁), :], size(t[f₁, f₂]))
    end
    return t
end

# In TensorKit's tree basis the invariants are a ⊗ b → c̄ (μ), c̄ ⊗ c → 1; the last vertex is
# Z_c̄/√dim(c) = ϰ_c Z_cᵀ/√dim(c), whereas `threej` closes with Z_c.
function Kiwi.invariant_vertex(a::AbstractIrrep, b::AbstractIrrep, c::AbstractIrrep, μ = nothing;
                               T::Type = Float64)
    _same_algebra(a, b, c)
    U, keep = _channels(μ, _nsymbol(a, b, conjugate(c)), T)
    Va, Vb, Vc = tensorkit_space(a; T), tensorkit_space(b; T), tensorkit_space(c; T)
    M = _space(unit(sectortype(Va)), size(U, 2))
    t = zeros(T, Va ⊗ Vb ⊗ Vc ← (keep ? ProductSpace(M) : one(Va)))
    ϰ = frobenius_schur_phase(tensorkit_sector(c; T))
    for (f₁, f₂) in fusiontrees(t)
        t[f₁, f₂] .= ϰ .* reshape(U[_label(f₁), :], size(t[f₁, f₂]))
    end
    return t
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
# 9j symbol
# ---------------------------------------------------------------------------

function Kiwi.ninej(a::AbstractIrrep, b::AbstractIrrep, e::AbstractIrrep,
                    c::AbstractIrrep, d::AbstractIrrep, f::AbstractIrrep,
                    g::AbstractIrrep, h::AbstractIrrep, J::AbstractIrrep; T::Type = Float64)
    _same_algebra(a, b, c, d, e, f, g, h, J)
    triples = ((a, b, e), (c, d, f), (e, f, J), (a, c, g), (b, d, h), (g, h, J))
    N = map(t -> _nsymbol(t...), triples)
    any(iszero, N) && return zeros(T, N)
    t1, t2, t3, t4, t5, t6 = map(t -> [fusion_vertex(t..., μ; T) for μ in 1:_nsymbol(t...)], triples)
    # Four legs at most are open at any stage, and the multiplicity labels are looped over
    # rather than carried as extra legs, which keeps the tensors (and compilation) small.
    p = [_couple(x, y) for x in t1, y in t3]                  # ((a b)e f) J
    q = [_couple(x, y) for x in t4, y in t6]                  # ((a c)g h) J
    w = [_overlap_aJ(x, y) for x in p, y in q]
    r = [_exchange(x, y) for x in t2, y in t5]
    x = [dot(w[m1, m3, n1, n3], r[m2, n2])
         for m1 in 1:N[1], m2 in 1:N[2], m3 in 1:N[3], n1 in 1:N[4], n2 in 1:N[5], n3 in 1:N[6]]
    return x ./ T(Kiwi.dimension(J))
end

_couple(x, y) = @tensor p[a b f; J] := x[a b; e] * y[e f; J]
_overlap_aJ(p, q) = @tensor w[c h; b f] := conj(p[a b f; J]) * q[a c h; J]
_exchange(x, y) = @tensor r[c h; b f] := x[c d; f] * conj(y[b d; h])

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

_vertex_entry(v::Pair) = (collect(Any, first(v)), last(v))
_vertex_entry(v) = (collect(Any, v), nothing)

function Kiwi.contract_diagram(vertices, irreps; open = nothing, T::Type = Float64)
    entries = map(_vertex_entry, collect(vertices))
    isempty(entries) && throw(ArgumentError("a diagram needs at least one vertex"))
    rep = Dict{Any, AbstractIrrep}(k => r for (k, r) in pairs(irreps isa AbstractVector ? Dict(irreps) : irreps))

    seen = Any[]                                          # labels in order of appearance
    for (labels, _) in entries, x in labels
        haskey(rep, x) || throw(ArgumentError("no irrep given for the edge $(repr(x))"))
        push!(seen, x)
    end
    _same_algebra((rep[x] for x in seen)...)
    edges = unique(seen)
    times = Dict(x => count(isequal(x), seen) for x in edges)
    for x in edges
        times[x] <= 2 || throw(ArgumentError("the edge $(repr(x)) appears $(times[x]) times"))
    end
    outer = filter(x -> times[x] == 1, edges)
    legs = open === nothing ? outer : collect(Any, open)
    (issetequal(legs, outer) && allunique(legs)) ||
        throw(ArgumentError("`open` must list the labels that appear once: $(join(repr.(outer), ", "))"))

    # integer labels for ncon: −1, −2, … for open legs, 1, 2, … for contracted ones
    label = Dict{Any, Int}(x => -i for (i, x) in enumerate(legs))
    for (i, x) in enumerate(filter(x -> times[x] == 2, edges))
        label[x] = i
    end
    network = [Int[label[x] for x in labels] for (labels, _) in entries]
    cost = Dict{Int, Float64}(label[x] => Float64(Kiwi.dimension(rep[x])) for x in edges)

    # tensors of each vertex, one per channel, with second ends turned into dual legs
    visited = Set{Any}()
    free = Int[]
    tensors = map(enumerate(entries)) do (n, (labels, μ))
        second = map(x -> x in visited || (push!(visited, x); false), labels)
        rs = [s ? conjugate(rep[x]) : rep[x] for (x, s) in zip(labels, second)]
        ts = if μ isa AbstractTensorMap
            W = ProductSpace(map(r -> tensorkit_space(r; T), rs)...)
            space(μ) == (W ← one(W)) || throw(SpaceMismatch(
                "the tensor of vertex $n is in $(space(μ)), but its legs $(Tuple(labels)) need $(W ← one(W))"))
            [μ]
        else
            length(labels) == 3 ||
                throw(ArgumentError("vertex $n has $(length(labels)) legs: give its tensor as `labels => tensor`"))
            if μ === nothing || μ === (:)
                push!(free, n)
                [invariant_vertex(rs..., k; T) for k in 1:_nsymbol(rs[1], rs[2], conjugate(rs[3]))]
            else
                [invariant_vertex(rs..., μ; T)]
            end
        end
        for (k, x) in enumerate(labels)
            second[k] || continue
            cup = cup_tensor(rep[x]; T)
            inds = [i == k ? 1 : -i for i in eachindex(labels)]
            ts = [ncon([t, cup], [inds, [-k, 1]], [false, true]) for t in ts]
        end
        ts
    end

    order = _contraction_order(network, cost)
    conjlist = fill(false, length(network))
    function value(I)
        ts = Any[t[1] for t in tensors]
        for (n, k) in zip(free, Tuple(I))
            ts[n] = tensors[n][k]
        end
        x = ncon(ts, network, conjlist; order)
        return isempty(legs) && !(x isa Number) ? TensorOperations.tensorscalar(x) : x
    end
    isempty(free) && return value(())
    sizes = Tuple(length(tensors[n]) for n in free)
    prod(sizes) == 0 && isempty(legs) && return zeros(T, sizes)
    return [value(I) for I in CartesianIndices(sizes)]
end

end # module
