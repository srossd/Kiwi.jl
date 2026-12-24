# Networks of invariant tensors, evaluated by recoupling alone.
#
# The state of a partially contracted diagram is an invariant vector of V_{x₁} ⊗ … ⊗ V_{xₙ}, the
# product of its open legs.  It is stored in the basis of left-associated fusion trees
#
#     1 ⊗ x₁ → c₁ (μ₁),   c₁ ⊗ x₂ → c₂ (μ₂),   …,   cₙ₋₁ ⊗ xₙ → 1 (μₙ),
#
# built from the raw (rational gauge) intertwiners, see `symbols.jl`.  Three moves evaluate any
# diagram:
#
#   * a new vertex (a, b, c) appends 1 ⊗ a → a, a ⊗ b → c̄ (μ), c̄ ⊗ c → 1 to every tree;
#   * exchanging two neighbouring legs is a local change of basis, `_exchange_blocks`;
#   * contracting neighbouring legs a, ā with the invariant of V_a ⊗ V_ā projects on
#     c_{k−1} = c_{k+1}, with the raw F-symbol F^{p a ā}_p[e, 1] as coefficient.
#
# In the raw gauge all three are rational.  Normalizing the vertices and the cups only
# multiplies each entry of the result by one overall factor √scale2: hence every entry of a
# closed diagram is ±√(rational), and the whole computation also runs over a prime field.

# A leg of a diagram: the number of its edge, and whether it is the second end of the edge, which
# carries the conjugate irrep.
const _Leg = Tuple{Int, Bool}
const _Legs = Vector{_Leg}
_leg_irrep(irreps, (x, second)::_Leg) = second ? conjugate(irreps[x]) : irreps[x]

# the vector v along dimension n, to broadcast against an array with N dimensions
_along(v::AbstractVector, n::Int, N::Int) = reshape(v, ntuple(d -> d == n ? length(v) : 1, N))

# ---------------------------------------------------------------------------
# Local moves
# ---------------------------------------------------------------------------

_channels(p::Irrep, a::Irrep) = [Irrep(p.algebra, copy(l)) for l in sort!(collect(keys(_fusion_rules(p, a))))]

"""
    _exchange_blocks(p, a, b, d, T)

The exchange of the legs `a`, `b` in the trees `(p ⊗ a → e) ⊗ b → d`: a dictionary with, for
each `e`, the list of `e′ => M`, where the tree with labels `(e, μ, ν)` is
`Σ M[μ, ν, μ′, ν′] · (tree (p ⊗ b → e′ μ′) ⊗ a → d ν′)`, all in the raw gauge.
"""
function _exchange_blocks(p::Irrep, a::Irrep, b::Irrep, d::Irrep, ::Type{T}) where {T}
    key = (:exchange, p.algebra, p.dynkin_labels, a.dynkin_labels, b.dynkin_labels, d.dynkin_labels, T)
    return _memo(key) do
        side(x, y) = [(e, A, B, _left_vectors(A, B)) for e in _channels(p, x) if nsymbol(e, y, d) > 0
                      for (A, B) in ((intertwiner(p, x, e; T), intertwiner(e, y, d; T)),)]
        # the exchanged trees, with their blocks reordered to V_p ⊗ V_a ⊗ V_b
        new = [(e, A, B, Dict((kp, ka, kb) => permutedims(v, (1, 3, 2, 4, 5)) for ((kp, kb, ka), v) in L))
               for (e, A, B, L) in side(b, a)]
        out = Dict{Vector{Int}, Vector{Pair{Irrep, Array{T, 4}}}}()
        for (e, A, B, L) in side(a, b)
            out[e.dynkin_labels] = map(new) do (e′, A′, B′, L′)
                M = _overlap(A.Ma, A.Mb, B.Mb, L, L′, A.N, B.N, A′.N, B′.N, T)
                for ν in 1:B′.N, μ in 1:A′.N
                    M[:, :, μ, ν] ./= A′.norms2[μ] * B′.norms2[ν]
                end
                e′ => M
            end
        end
        return out
    end::Dict{Vector{Int}, Vector{Pair{Irrep, Array{T, 4}}}}
end

# the matrix M of the tree with intermediate irrep e′
_matrix_to(blocks, e′) = last(blocks[findfirst(((r, _),) -> r == e′, blocks)::Int])

# Trees are packed in a vector: the chosen channel of every vertex placed so far, then
# (c_k, μ_k) for each open leg, with irreps numbered by an _IrrepTable.
struct _IrrepTable
    irreps::Vector{Irrep}
    index::Dict{Vector{Int}, Int}
end
_IrrepTable(g::LieAlgebra) = _IrrepTable([_unit(g)], Dict(zeros(Int, lie_rank(g)) => 1))
_number!(t::_IrrepTable, r::Irrep) = get!(t.index, r.dynkin_labels) do
    push!(t.irreps, r)
    length(t.irreps)
end

function _add!(state::Dict{Vector{Int}, T}, key, x::T) where {T}
    iszero(x) && return
    state[key] = get(state, key, zero(T)) + x
    return
end

_drop_zeros!(state) = filter!(kv -> !iszero(last(kv)), state)

# append the vertex (a, b, c), for all channels μ; `m` vertices have been placed before
function _append_vertex(state::Dict{Vector{Int}, T}, table, m::Int, a, b, c) where {T}
    ia, ic, i1 = _number!(table, a), _number!(table, conjugate(c)), 1
    out = Dict{Vector{Int}, T}()
    for (key, x) in state, μ in 1:nsymbol(a, b, conjugate(c))
        out[vcat(key[1:m], μ, key[(m + 1):end], ia, 1, ic, μ, i1, 1)] = x
    end
    return out
end

# offset of leg k in the key, and the irrep coupled before it
_slot(m, k) = m + 2k - 1
_coupled(key, table, m, k) = k == 0 ? table.irreps[1] : table.irreps[key[_slot(m, k)]]

# exchange the legs k (irrep a) and k + 1 (irrep b)
function _exchange_legs(state::Dict{Vector{Int}, T}, table, m::Int, k::Int, a, b) where {T}
    out = Dict{Vector{Int}, T}()
    s = _slot(m, k)
    for (key, x) in state
        p, e, d = _coupled(key, table, m, k - 1), _coupled(key, table, m, k), _coupled(key, table, m, k + 1)
        μ, ν = key[s + 1], key[s + 3]
        for (e′, M) in _exchange_blocks(p, a, b, d, T)[e.dynkin_labels]
            i = _number!(table, e′)
            for ν′ in axes(M, 4), μ′ in axes(M, 3)
                iszero(M[μ, ν, μ′, ν′]) && continue
                new = copy(key)
                new[s], new[s + 1], new[s + 3] = i, μ′, ν′
                _add!(out, new, x * M[μ, ν, μ′, ν′])
            end
        end
    end
    return _drop_zeros!(out)
end

# contract the legs k (irrep a) and k + 1 (irrep ā) with the raw invariant of V_a ⊗ V_ā
function _contract_legs(state::Dict{Vector{Int}, T}, table, m::Int, k::Int, a) where {T}
    out = Dict{Vector{Int}, T}()
    s = _slot(m, k)
    ab, one_ = conjugate(a), table.irreps[1]
    for (key, x) in state
        p, e = _coupled(key, table, m, k - 1), _coupled(key, table, m, k)
        p == _coupled(key, table, m, k + 1) || continue
        F = fsymbol(p, a, ab, p, e, one_; T, normalized = false).F
        _add!(out, deleteat!(copy(key), s:(s + 3)), x * F[key[s + 1], key[s + 3], 1, 1])
    end
    return _drop_zeros!(out)
end

# ---------------------------------------------------------------------------
# Order of the contraction
# ---------------------------------------------------------------------------

# Contract every edge with both ends among the open legs, nearest pair first.
# `op(:exchange, k)` and `op(:contract, k)` are called for each move.
function _close_edges!(op, legs::_Legs)
    while true
        best = (0, 0)
        for j in eachindex(legs), i in 1:(j - 1)
            legs[i][1] == legs[j][1] && (best == (0, 0) || j - i < best[2] - best[1]) && (best = (i, j))
        end
        i, j = best
        i == 0 && return
        for k in i:(j - 2)
            op(:exchange, k)
            legs[k], legs[k + 1] = legs[k + 1], legs[k]
        end
        op(:contract, j - 1)
        deleteat!(legs, (j - 1):j)
    end
end

# Order of the vertices.  An exchange with n legs open costs roughly the number of trees, taken
# as 4ⁿ.  From every starting vertex, add the vertex that is cheapest next, and keep the best order.
function _vertex_order(vertices::Vector{_Legs})
    n = length(vertices)
    # (score, cost, open legs) after adding the vertex v
    function add(legs, v)
        legs = vcat(legs, vertices[v])
        cost = 4.0^length(legs)
        _close_edges!(legs) do move, _
            move == :exchange && (cost += 4.0^length(legs))
        end
        return cost + 4.0^length(legs), cost, legs
    end
    best, bestcost = collect(1:n), Inf
    for start in 1:n
        _, total, legs = add(_Leg[], start)
        order = [start]
        while length(order) < n && total < bestcost
            left = setdiff(1:n, order)
            steps = [add(legs, v) for v in left]
            i = argmin(first.(steps))
            _, cost, legs = steps[i]
            push!(order, left[i])
            total += cost
        end
        total < bestcost && ((best, bestcost) = (order, total))
    end
    return best
end

# ---------------------------------------------------------------------------
# Closed diagrams of one simple algebra, or one u(1)
# ---------------------------------------------------------------------------

# The diagram with the given vertices, `irreps` being those of the edges.  Returns
# `(value, scale2)`, arrays with one index per vertex.
function _raw_diagram(vertices::Vector{_Legs}, irreps::Vector{<:Irrep}, ::Type{T}) where {T}
    g = first(irreps).algebra
    triples = [Tuple(_leg_irrep(irreps, leg) for leg in v) for v in vertices]
    N = Tuple(nsymbol(a, b, conjugate(c)) for (a, b, c) in triples)
    value, scale2 = zeros(T, N), ones(T, N)
    any(iszero, N) && return value, scale2

    # normalization of the vertices and of the cups
    sgn = 1
    for (n, (a, b, c)) in enumerate(triples)
        cb = conjugate(c)
        nμ = intertwiner(a, b, cb; T).norms2
        n1 = intertwiner(cb, c, _unit(g); T).norms2[1]
        scale2 ./= _along(nμ .* n1, n, length(N))
        sgn *= onej(c)
    end

    order = _vertex_order(vertices)
    table = _IrrepTable(g)
    state = Dict{Vector{Int}, T}(Int[] => one(T))
    legs = _Leg[]
    for (m, v) in enumerate(order)
        state = _append_vertex(state, table, m - 1, triples[v]...)
        append!(legs, vertices[v])
        _close_edges!(legs) do move, k
            a = _leg_irrep(irreps, legs[k])
            if move == :exchange
                state = _exchange_legs(state, table, m, k, a, _leg_irrep(irreps, legs[k + 1]))
            else
                state = _contract_legs(state, table, m, k, a)
                # the edge is joined with Z of its first end; Z_ā = ϰ_a Z_aᵀ
                legs[k][2] && (sgn *= onej(a))
                scale2 .*= T(dimension(a)) / intertwiner(a, conjugate(a), _unit(g); T).norms2[1]
            end
        end
    end
    position = invperm(order)
    for (key, x) in state
        value[key[position]...] = sgn * x
    end
    return value, scale2
end

# u(1): each invariant is 1 if its charges add up to zero
function _raw_diagram(vertices::Vector{_Legs}, irreps::Vector{<:U1Irrep}, ::Type{T}) where {T}
    N = Tuple(Int(iszero(sum(_leg_irrep(irreps, leg).charge for leg in v))) for v in vertices)
    return ones(T, N), ones(T, N)
end

# products: the invariants are products, with channels ordered as in TensorKitSectors (the
# channel of the last factor runs fastest)
function _raw_diagram(vertices::Vector{_Legs}, irreps::Vector{<:ProductIrrep}, ::Type{T}) where {T}
    return _kron_factors(i -> _raw_diagram(vertices, [r.factors[i] for r in irreps], T), first(irreps))
end

# (value, scale2) of a product algebra, from f(i) = (value, scale2) of its factor i
function _kron_factors(f, r::ProductIrrep)
    parts = map(f, eachindex(r.factors))
    return _kron_all(first.(parts)), _kron_all(last.(parts))
end
_kron_all(As) = foldl(_kron_nd, As)
function _kron_nd(A::AbstractArray, B::AbstractArray)
    sB = size(B)
    return [A[CartesianIndex(cld.(Tuple(I), sB))] * B[CartesianIndex(mod1.(Tuple(I), sB))]
            for I in CartesianIndices(size(A) .* sB)]
end

_common_algebra(rs) = all(r -> r.algebra == first(rs).algebra, rs) ||
    throw(ArgumentError("irreps of different algebras: " * join(unique(string(r.algebra) for r in rs), ", ")))

# value·√scale2, entry by entry
_unitary(value, scale2, ::Type{T}) where {T} = _normalise.(value, inv.(scale2), T)

# ---------------------------------------------------------------------------
# User interface
# ---------------------------------------------------------------------------

# A parsed diagram.  The channel of a vertex is an integer, `:` for all channels, a vector of
# coefficients or a TensorKit tensor.  If `adapted[n]`, the first two refer to `symmetric_channels`.
struct _Diagram{R <: AbstractIrrep}
    edges::Vector{Any}                 # labels, in order of appearance
    irreps::Vector{R}                  # of the edges, at their first ends
    seconds::Vector{R}                 # and at their second ends
    vertices::Vector{_Legs}
    channels::Vector{Any}
    adapted::Vector{Bool}
end
_leg_irreps(D::_Diagram, n::Int) = [second ? D.seconds[x] : D.irreps[x] for (x, second) in D.vertices[n]]

# `conjugate_edges` are the labels of the edges with second ends in conjugate(real_form, a) instead
# of conjugate(a)
function _parse_diagram(vertices, irreps, basis::Symbol, real_form = nothing, conjugate_edges = ())
    isempty(vertices) && throw(ArgumentError("a diagram needs at least one vertex"))
    rep = irreps isa AbstractVector ? Dict(irreps) : irreps
    edges, legs, channels = Any[], _Legs[], Any[]
    second = Set{Int}()                # edges that have appeared twice
    for v in vertices
        labels, μ = v isa Pair ? v : (v, :)
        push!(channels, μ === nothing ? Colon() : μ)
        push!(legs, map(collect(Any, labels)) do x
            haskey(rep, x) || throw(ArgumentError("no irrep given for the edge $(repr(x))"))
            i = findfirst(isequal(x), edges)
            i === nothing && (push!(edges, x); return (length(edges), false))
            i in second && throw(ArgumentError("the edge $(repr(x)) appears more than twice"))
            push!(second, i)
            return (i, true)
        end)
    end
    rs = [rep[x] for x in edges]
    _common_algebra(rs)

    for x in conjugate_edges
        i = findfirst(isequal(x), edges)
        i in second || throw(ArgumentError("the conjugate edge $(repr(x)) must appear twice in the diagram"))
    end
    seconds = map(edges, rs) do x, r
        any(isequal(x), conjugate_edges) ? conjugate(real_form, r) : conjugate(r)
    end
    D = _Diagram(edges, rs, seconds, legs, channels, fill(false, length(legs)))
    for (n, μ) in enumerate(channels)
        μ isa Union{Integer, Colon, Symbol, Partition, AbstractVector} || continue
        length(legs[n]) == 3 || throw(ArgumentError(
            "vertex $n has $(length(legs[n])) legs, not three: give its tensor as `labels => tensor`"))
        if μ isa Union{Symbol, Partition}
            D.channels[n] = _channel_of_type(μ, _leg_irreps(D, n)...)
            D.adapted[n] = true
        else
            D.adapted[n] = basis == :symmetric && !(μ isa AbstractVector)
        end
    end
    return D
end

# the numbers of the edges that appear once, in the order of the labels `open` if given
function _open_edges(D::_Diagram, open)
    outer = setdiff(eachindex(D.edges), [x for v in D.vertices for (x, second) in v if second])
    open === nothing && return outer
    legs = Int[something(findfirst(isequal(x), D.edges), 0) for x in open]
    (issetequal(legs, outer) && allunique(legs)) || throw(ArgumentError(
        "`open` must list the labels that appear once: $(join(repr.(D.edges[outer]), ", "))"))
    return legs
end

# (D, coefficients, open, T), where coefficients[n] is the channel of the vertex n in the basis of
# `threej`, or a matrix with the channels of a free index as columns; in ext/LieKiwiTensorKitExt.jl
function _contract_with_tensorkit end

"""
    contract_diagram(vertices, irreps; T = Float64, normalized = true, channels = :threej,
                     method = :auto, open = nothing, real_form = nothing, conjugate_edges = [])

Contract a network of invariant tensors.

* `irreps` maps each edge label to its irrep (a `Dict`, a `NamedTuple` or a vector of pairs), of a
  simple algebra, u(1) or a product.
* `vertices` is a vector with one entry per vertex:
    - `(:a, :b, :c)`, the invariant [`threej`](@ref) of its three legs, for every
      multiplicity label;
    - `(:a, :b, :c) => μ`, for one multiplicity label (an integer);
    - `(:a, :b, :c) => λ`, for the channel with a given symmetry under permutations of its equal
      legs: `:symmetric`, `:antisymmetric` or a `Partition`.  There must be exactly one;
    - `(:a, :b, :c) => u`, for the combination of channels with coefficients `u` (a vector) †;
    - `(:a, :b, …) => t`, any invariant TensorMap `t` in `V_a ⊗ V_b ⊗ … ← 1`, with any number
      of legs †.

An edge label that appears twice is contracted.  Its first appearance (in the order of
`vertices`) is a leg in the irrep `irreps[label]`, its second a leg in the conjugate irrep, and
they are joined with the 2j symbol [`twoj`](@ref) of the first.  For a pseudoreal irrep, or a
self-conjugate one written as conjugate, exchanging the two ends can change the sign.
A label that appears once is an open leg †; `open` lists these labels in the order wanted for the
result (default: order of appearance).

A closed diagram gives a number and an open one a TensorMap `V_open₁ ⊗ … ← 1`.  If some
vertices have no `μ`, the result is an array of these, with one index per such vertex, in order.

* `channels = :threej` labels the channels of each vertex as [`threej`](@ref) does.
  `channels = :symmetric` uses the basis of [`symmetric_channels`](@ref), adapted to the
  permutations of equal legs.
* `T = Float64` or `BigFloat` gives floating-point numbers.
* `T = Rational{BigInt}` gives exact values.  Every entry of a closed diagram is a
  [`SqrtRational`](@ref), `±√q`.
* `normalized = false` returns `(value, scale2)`, both with scalar type `T`, such that the
  diagram is `value · √scale2`, entry by entry.  This is the form available over a prime field
  `LieKiwi.Fp{P}`.

† needs `using TensorKit` and a floating-point `T`.

`method = :recoupling` evaluates a closed diagram with LieKiwi's own symbols, and
`method = :tensorkit` contracts it with TensorKit.  `:auto` uses TensorKit only for the
features marked †.

# Conjugate edges

`conjugate_edges` lists the labels of edges that are complex-conjugated with respect to the real form
`real_form`, a [`RealForm`](@ref) of the algebra of the diagram.  Such an edge has a leg in `a` at its first
end and a leg in [`conjugate`](@ref)`(real_form, a)`, instead of the dual of `a`, at its second end.
They are joined with `M =` [`conjugation_map`](@ref)`(real_form, a)` instead of the 2j symbol:
`Σᵢⱼ s[… j …] M[i, j] t[… i …]`, with `j` the index of the first end.  For the compact form this is
an ordinary edge.

`M` contains the Cartan involution θ.  If the conjugate edges are those between two groups of
vertices, with all first ends in one group, the result is covariant under the whole real form, with
`θX` in place of `X` acting on the open legs of the second group.  Other diagrams, such as a loop
through a single conjugate edge, are only invariant under K.

LieKiwi evaluates these diagrams by contracting explicit arrays, so the cost grows with the dimensions
of the irreps.  TensorKit is not used: open legs give a plain array, with the legs in the order of
`open`, and vertices cannot be tensors.  Exact and prime-field `T` are available for closed diagrams.

```julia
G = SU(2) × SU(2)
# tr σ^μ, for σ^μ the invariant of (½,0) ⊗ (0,½) ⊗ (½,½): only the time component is not zero
contract_diagram([(:s, :s, :V) => 1], (s = G([1], [0]), V = G([1], [1]));
                 real_form = RealForm(G, :so31), conjugate_edges = [:s])
```

# Example

```julia
o = Irrep(SU(3), 1, 1)
# tetrahedron: size (2, 2, 2, 2), one multiplicity index per vertex
contract_diagram([(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)], Dict(i => o for i in 1:6);
                 T = Rational{BigInt})
# the same with four (normalized) structure constants fᵃᵇᶜ: ±1/16
contract_diagram([v => :antisymmetric for v in [(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)]],
                 Dict(i => o for i in 1:6); T = Rational{BigInt})
```
"""
function contract_diagram(vertices, irreps; T::Type = Float64, normalized::Bool = true,
                          channels::Symbol = :threej, method::Symbol = :auto, open = nothing,
                          real_form::Union{Nothing, RealForm} = nothing, conjugate_edges = ())
    channels in (:threej, :symmetric) || throw(ArgumentError("channels must be :threej or :symmetric"))
    method in (:auto, :recoupling, :tensorkit) ||
        throw(ArgumentError("method must be :auto, :recoupling or :tensorkit"))
    if !isempty(conjugate_edges)
        real_form === nothing && throw(ArgumentError("`conjugate_edges` needs a `real_form`"))
        method == :auto || throw(ArgumentError("diagrams with conjugate edges need `method = :auto`"))
        D = _parse_diagram(vertices, irreps, channels, real_form, conjugate_edges)
        conjugated = [i for (i, x) in enumerate(D.edges) if any(isequal(x), conjugate_edges)]
        return _contract_conjugate(D, real_form, conjugated, open, T, normalized)
    end
    D = _parse_diagram(vertices, irreps, channels)
    closed = sum(length, D.vertices) == 2 * length(D.edges)
    simple = closed && all(μ -> μ isa Union{Integer, Colon}, D.channels)

    if method == :tensorkit || (method == :auto && !simple)
        _isfloat(T) && normalized || throw(ArgumentError(
            "open legs, combinations of channels, tensors as vertices and `method = :tensorkit` need a " *
            "floating-point `T` and `normalized = true`"))
        isempty(methods(_contract_with_tensorkit)) &&
            throw(ArgumentError("this diagram needs TensorKit: run `using TensorKit` first"))
        coefficients = map(eachindex(D.channels)) do n
            D.adapted[n] || return D.channels[n]
            U = symmetric_channels(_leg_irreps(D, n)...; T).U
            return U[:, _check_channel(D.channels[n], size(U, 2), " of vertex $n")]
        end
        return _contract_with_tensorkit(D, coefficients, open, T)
    end

    simple || throw(ArgumentError(
        "`method = :recoupling` needs a closed diagram of three-leg vertices with integer channels"))
    open === nothing || isempty(open) || throw(ArgumentError("the diagram has no open legs"))
    normalized && _check_normalisable(T)
    value, scale2 = _adapt_channels(_raw_diagram(D.vertices, D.irreps, T)..., D, T)
    selected = [_check_channel(μ, size(value, n), " of vertex $n") for (n, μ) in enumerate(D.channels)]
    value, scale2 = value[selected...], scale2[selected...]
    return normalized ? _unitary(value, scale2, T) : (value = value, scale2 = scale2)
end

_check_channel(::Colon, N, where = "") = Colon()
function _check_channel(μ::Integer, N, where = "")
    1 <= μ <= N || throw(ArgumentError("multiplicity label $μ$where out of range 1:$N"))
    return Int(μ)
end

# from the channels of `threej` to those of `symmetric_channels`, at the vertices marked in D
function _adapt_channels(value, scale2, D::_Diagram, ::Type{T}) where {T}
    any(D.adapted) || return value, scale2
    if _isfloat(T)
        # the scale of the raw channels depends on the scalar type: normalize them first
        value, scale2 = _unitary(value, scale2, T), ones(T, size(value))
    end
    for n in findall(D.adapted)
        rs = _leg_irreps(D, n)
        if _isfloat(T)
            value = _apply(transpose(symmetric_channels(rs...; T).U), value, n)
        else
            # scale2 contains 1/(norm² of the raw channel μ), wanted is 1/(norm² of channel i)
            ch = _adapted_channels(rs...)
            value = _apply(T.(ch.W), value, n)
            scale2 = scale2 .* _along(T.(ch.n ./ ch.norms), n, ndims(value))
        end
    end
    return value, scale2
end

# the square matrix M applied to the index n of A
_apply(M::AbstractMatrix, A::AbstractArray, n::Int) =
    isempty(A) ? A : mapslices(x -> M * x, A; dims = n)

# ---------------------------------------------------------------------------
# 9j symbols
# ---------------------------------------------------------------------------

"""
    ninej(j₁, j₂, j₁₂, j₃, j₄, j₃₄, j₁₃, j₂₄, J; T = Float64, normalized = true) -> Array

The 9j recoupling coefficient

    ⟨((j₁ j₂)j₁₂ (j₃ j₄)j₃₄) J | ((j₁ j₃)j₁₃ (j₂ j₄)j₂₄) J⟩ ,

read along the rows of the 9j symbol `{j₁ j₂ j₁₂; j₃ j₄ j₃₄; j₁₃ j₂₄ J}`.  Its six indices
are the multiplicity labels of the three rows, `(j₁ j₂ → j₁₂)`, `(j₃ j₄ → j₃₄)`,
`(j₁₂ j₃₄ → J)`, then of the three columns, `(j₁ j₃ → j₁₃)`, `(j₂ j₄ → j₂₄)`,
`(j₁₃ j₂₄ → J)`.  Like [`fsymbol`](@ref) it is a unitary matrix, from the row labels
`(j₁₂, j₃₄, μ…)` to the column labels `(j₁₃, j₂₄, ν…)`.  It is related to Wigner's
symbol for su(2) by

    ninej = √((2j₁₂+1)(2j₃₄+1)(2j₁₃+1)(2j₂₄+1)) · {9j}.

The arguments are irreps of a simple algebra, u(1) or a product.  With
`T = Rational{BigInt}` the entries are exact [`SqrtRational`](@ref)s.  `normalized = false`
returns `(value, scale2)` with scalar type `T` (also `LieKiwi.Fp{P}`), the symbol being
`value · √scale2` entry by entry.
"""
function ninej(a::AbstractIrrep, b::AbstractIrrep, e::AbstractIrrep,
               c::AbstractIrrep, d::AbstractIrrep, f::AbstractIrrep,
               g::AbstractIrrep, h::AbstractIrrep, J::AbstractIrrep;
               T::Type = Float64, normalized::Bool = true)
    js = (a, b, e, c, d, f, g, h, J)
    _common_algebra(js)
    normalized && _check_normalisable(T)
    value, scale2 = _raw_ninej(js, T)
    return normalized ? _unitary(value, scale2, T) : (value = value, scale2 = scale2)
end

# the vertices x ⊗ y → z of the rows, then of the columns
_ninej_vertices((a, b, e, c, d, f, g, h, J)) =
    ((a, b, e), (c, d, f), (e, f, J), (a, c, g), (b, d, h), (g, h, J))

# Both trees are expanded in the trees ((a b → e) c → x) d → J and ((a c → g) b → x) d → J with
# F-symbols, and these differ by the exchange of b and c.
function _raw_ninej(js::NTuple{9, Irrep}, ::Type{T}) where {T}
    a, b, e, c, d, f, g, h, J = js
    vertices = _ninej_vertices(js)
    N = map(v -> nsymbol(v...), vertices)
    value, scale2 = zeros(T, N), ones(T, N)
    any(iszero, N) && return value, scale2
    norms = [intertwiner(v...; T).norms2 for v in vertices]
    for (n, nμ) in enumerate(norms)
        scale2 ./= _along(nμ, n, 6)
    end
    for x in _channels(e, c)
        (nsymbol(x, d, J) > 0 && nsymbol(g, b, x) > 0) || continue
        L = fsymbol(e, c, d, J, x, f; T, normalized = false)      # [ν, ρ, m2, m3]
        R = fsymbol(g, b, d, J, x, h; T, normalized = false)      # [σ, ρ, n2, n3]
        # tree (e; m1, ν) = Σ M[m1, ν, n1, σ] · tree (g; n1, σ), so ⟨g-tree, e-tree⟩ = M · norms²
        M = _matrix_to(_exchange_blocks(a, b, c, x, T)[e.dynkin_labels], g)
        nν, nρ = L.norms[1], L.norms[2]
        for I in CartesianIndices(value)
            m1, m2, m3, n1, n2, n3 = Tuple(I)
            s = zero(T)
            for ν in axes(L.F, 1), ρ in axes(L.F, 2), σ in axes(R.F, 1)
                s += L.F[ν, ρ, m2, m3] / (nν[ν] * nρ[ρ]) * M[m1, ν, n1, σ] * R.F[σ, ρ, n2, n3]
            end
            value[I] += s * norms[4][n1]
        end
    end
    return value, scale2
end

function _raw_ninej(js::NTuple{9, U1Irrep}, ::Type{T}) where {T}
    N = map(((x, y, z),) -> Int(x.charge + y.charge == z.charge), _ninej_vertices(js))
    return ones(T, N), ones(T, N)
end

_raw_ninej(js::NTuple{9, ProductIrrep}, ::Type{T}) where {T} =
    _kron_factors(i -> _raw_ninej(map(r -> r.factors[i], js), T), first(js))
