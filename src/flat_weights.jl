"""
Flattened weight view of product algebras.

A weight of `G = g₁ × ⋯ × gₖ` is written as one vector, concatenating the factor
weights in factor order: the Dynkin labels of each simple factor, and for each
u(1) factor its charge as one extra coordinate.  The product Weyl group acts block by
block on the simple slots and trivially on the charges.

This view underlies branching (projection matrices act on flattened weights) and
gives a slow but independent way to decompose characters
([`decompose_character`](@ref)), used to check the factorwise fast paths.
"""

struct _Layout
    factors::Vector{Any}
    ranges::Vector{UnitRange{Int}}
    ss::Vector{Int}           # indices (into factors) of simple factors
    u1::Vector{Int}           # indices of u(1) factors
    ss_slots::Vector{Int}     # flattened coordinates belonging to simple factors
    u1_slots::Vector{Int}     # flattened coordinates holding charges
    n::Int
end

function _layout(G::ProductAlgebra)
    fs = Any[G.factors...]
    ranges = UnitRange{Int}[]
    o = 0
    for f in fs
        r = lie_rank(f)
        push!(ranges, (o + 1):(o + r))
        o += r
    end
    ss = [i for (i, f) in enumerate(fs) if f isa LieAlgebra]
    u1 = [i for (i, f) in enumerate(fs) if f isa U1]
    ss_slots = reduce(vcat, [collect(ranges[i]) for i in ss]; init = Int[])
    u1_slots = [first(ranges[i]) for i in u1]
    return _Layout(fs, ranges, ss, u1, ss_slots, u1_slots, o)
end
_layout(g::Union{LieAlgebra, U1}) = _layout(ProductAlgebra(g))

"""
    flat_eltype(G)

Element type of flattened weights of `G`: `Int` when there are no u(1) factors,
and otherwise the promotion of `Int` with the charge types.
"""
flat_eltype(::LieAlgebra) = Int
flat_eltype(::U1{T}) where {T} = promote_type(Int, T)
function flat_eltype(G::ProductAlgebra)
    S = Int
    for f in G.factors
        f isa U1 && (S = promote_type(S, charge_type(f)))
    end
    return S
end

_to_int(x::Integer) = Int(x)
_to_int(x::Rational) = isinteger(x) ? Int(x) : error("Non-integral Dynkin label $x")
_to_int(x::AffineCharge) = isinteger(x) ? Int(x.offset) : error("Non-integral Dynkin label $x")
_to_int(x) = Int(x)

"""
    flat_highest_weight(R)

Highest weight of `R` in the flattened view: concatenated Dynkin labels, with the
u(1) charges as extra coordinates.
"""
function flat_highest_weight(R::ProductIrrep)
    S = flat_eltype(R.algebra)
    w = S[]
    for r in R.factors
        r isa Irrep ? append!(w, r.dynkin_labels) : push!(w, r.charge)
    end
    return w
end
flat_highest_weight(r::Irrep) = copy(r.dynkin_labels)
flat_highest_weight(r::U1Irrep) = [convert(flat_eltype(r.algebra), r.charge)]

_factor_full_character(r::Irrep) = _full_character(r.algebra, r.dynkin_labels)
_factor_full_character(r::U1Irrep) = ([[r.charge]], [1])

"""
    flat_character(R) -> (weights, multiplicities)

All weights of `R` (an `Irrep`, `U1Irrep`, `ProductIrrep`, `Rep` or `ProductRep`) in
the flattened view, with their multiplicities.  For a product irrep this is the
Cartesian product of the factor characters.
"""
function flat_character(R::ProductIrrep)
    S = flat_eltype(R.algebra)
    parts = map(_factor_full_character, R.factors)
    W = Vector{Vector{S}}()
    M = Int[]
    for combo in Iterators.product((zip(p[1], p[2]) for p in parts)...)
        w = S[]
        m = 1
        for (x, k) in combo
            append!(w, x)
            m *= k
        end
        push!(W, w)
        push!(M, m)
    end
    return W, M
end
flat_character(r::Irrep) = _full_character(r.algebra, r.dynkin_labels)
flat_character(r::U1Irrep) = ([flat_highest_weight(r)], [1])

flat_character(X::Rep) = _rep_full_character(X)

function flat_character(X::ProductRep)
    d = Dict{Vector{flat_eltype(X.algebra)}, BigInt}()
    for (R, m) in X.components
        iszero(m) && continue
        W, M = flat_character(R)
        for (w, k) in zip(W, M)
            d[w] = get(d, w, big(0)) + big(k) * m
        end
    end
    filter!(p -> !iszero(p.second), d)
    S = all(c -> typemin(Int) <= c <= typemax(Int), values(d)) ? Int : BigInt
    return collect(keys(d)), S[v for v in values(d)]
end

# ---------------------------------------------------------------------------
# The product Weyl group on flattened weights
# ---------------------------------------------------------------------------

"""
    reflect_to_dominant(G::ProductAlgebra, x::AbstractVector) -> (y, sign)

Reflect the flattened weight `x` into the dominant chamber of the product Weyl
group (each simple block separately; charges are fixed).  Returns the dominant
weight and the sign `(-1)^ℓ(w)` of the Weyl group element used.
"""
function reflect_to_dominant(G::ProductAlgebra, x::AbstractVector)
    lay = _layout(G)
    y = collect(x)
    s = 1
    for i in lay.ss
        rg = lay.ranges[i]
        v = [_to_int(y[j]) for j in rg]
        s *= _reflect_to_dominant!(v, algebra_data(lay.factors[i]))
        y[rg] .= v
    end
    return y, s
end

"""
    is_dominant(G::ProductAlgebra, x::AbstractVector)

Whether every simple block of the flattened weight `x` is dominant.
"""
function is_dominant(G::ProductAlgebra, x::AbstractVector)
    lay = _layout(G)
    return all(j -> _to_int(x[j]) >= 0, lay.ss_slots)
end

"""
    weyl_orbit(G::ProductAlgebra, x::AbstractVector) -> Vector

The orbit of the flattened weight `x` under the product Weyl group: the
Cartesian product of the orbits of its simple blocks, with the charges fixed.
"""
function weyl_orbit(G::ProductAlgebra, x::AbstractVector)
    lay = _layout(G)
    y, _ = reflect_to_dominant(G, x)
    blocks = Vector{Vector{Vector{eltype(y)}}}()
    for (i, f) in enumerate(lay.factors)
        rg = lay.ranges[i]
        if f isa LieAlgebra
            orb, _ = _orbit(algebra_data(f), [_to_int(y[j]) for j in rg])
            push!(blocks, [convert(Vector{eltype(y)}, o) for o in orb])
        else
            push!(blocks, [y[rg]])
        end
    end
    return [reduce(vcat, combo) for combo in Iterators.product(blocks...)][:]
end

"""
    inner_product(G::ProductAlgebra, x, y)

Inner product of flattened weights: the sum of the simple-factor inner products
(long roots of length² 2) and `2κ q q′` for each u(1).
"""
function inner_product(G::ProductAlgebra, x::AbstractVector, y::AbstractVector)
    lay = _layout(G)
    acc = zero(Rational{BigInt})
    for (i, f) in enumerate(lay.factors)
        rg = lay.ranges[i]
        if f isa LieAlgebra
            ad = algebra_data(f)
            a = [_to_int(x[j]) for j in rg]
            b = [_to_int(y[j]) for j in rg]
            acc += big(dot(a, ad.G * b)) // ad.Gden
        else
            acc += 2 * f.normalization * _to_rational(x[first(rg)]) * _to_rational(y[first(rg)])
        end
    end
    return acc
end

# ---------------------------------------------------------------------------
# Decomposing Weyl-invariant characters by peeling off highest weights
# ---------------------------------------------------------------------------

# Height of a dominant weight (sum of its simple-root coordinates), per simple factor
function _height_vectors(lay::_Layout)
    hs = Vector{Vector{Rational{BigInt}}}()
    for i in lay.ss
        C = Rational{BigInt}.(cartan_matrix(lay.factors[i]))
        push!(hs, vec(sum(inv(Matrix(transpose(C))), dims = 1)))
    end
    return hs
end

function _ss_height(hs, ranges, λ::Vector{Int})
    h = zero(Rational{BigInt})
    o = 0
    for (k, hv) in enumerate(hs)
        for j in eachindex(hv)
            h += hv[j] * λ[o + j]
        end
        o += length(hv)
    end
    return h
end

# Dominant character of the product of the simple factors at the concatenated weight λ
function _ss_dominant_character(lay::_Layout, λ::Vector{Int})
    parts = Vector{Tuple{Vector{Vector{Int}}, Vector{Int}}}()
    o = 0
    for i in lay.ss
        r = length(lay.ranges[i])
        push!(parts, dominant_character(lay.factors[i], λ[(o + 1):(o + r)]))
        o += r
    end
    out = Vector{Tuple{Vector{Int}, Int}}()
    for combo in Iterators.product((zip(p[1], p[2]) for p in parts)...)
        w = Int[]
        m = 1
        for (x, k) in combo
            append!(w, x)
            m *= k
        end
        push!(out, (w, m))
    end
    return out
end

"""
    _peel(G, sectors) -> Dict{ProductIrrep, T}

`sectors` maps a vector of u(1) charges to the dominant part (concatenated simple
Dynkin labels ⇒ multiplicity) of a Weyl-invariant character with those charges.
Repeatedly removes the highest dominant weight together with the dominant
character of its irrep.  With `check = true` a negative multiplicity is an error.
"""
function _peel(G::ProductAlgebra, sectors::Dict{<:AbstractVector, Dict{Vector{Int}, T}};
               check::Bool = false) where {T}
    lay = _layout(G)
    hs = _height_vectors(lay)
    result = Dict{ProductIrrep, T}()
    for (q, D) in sectors
        D = copy(D)
        filter!(p -> !iszero(p.second), D)
        order = sort!(collect(keys(D)), by = λ -> _ss_height(hs, lay.ranges, λ), rev = true)
        i = 1
        while i <= length(order)
            λ = order[i]
            i += 1
            m = get(D, λ, zero(T))
            iszero(m) && continue
            check && m < 0 && error("negative multiplicity $m for highest weight $λ")
            fresh = false
            for (μ, k) in _ss_dominant_character(lay, λ)
                v = get(D, μ, nothing)
                if v === nothing
                    D[μ] = -m * k
                    fresh = true
                    push!(order, μ)
                else
                    D[μ] = v - m * k
                end
            end
            if fresh
                tail = sort!(order[i:end], by = λ -> _ss_height(hs, lay.ranges, λ), rev = true)
                order = vcat(order[1:(i - 1)], unique(tail))
            end
            # assemble the irrep
            fs = Any[]
            o = 0
            u = 0
            for (j, f) in enumerate(lay.factors)
                if f isa LieAlgebra
                    r = length(lay.ranges[j])
                    push!(fs, Irrep(f, λ[(o + 1):(o + r)]))
                    o += r
                else
                    u += 1
                    push!(fs, U1Irrep(f, q[u]))
                end
            end
            R = ProductIrrep(G, Tuple(fs))
            result[R] = get(result, R, zero(T)) + m
        end
    end
    filter!(p -> !iszero(p.second), result)
    return result
end

# Group flattened weights by charges, keeping only dominant ones
function _sectors(lay::_Layout, W, M, ::Type{T}) where {T}
    S = isempty(W) ? Int : eltype(first(W))
    sectors = Dict{Vector{S}, Dict{Vector{Int}, T}}()
    for (w, m) in zip(W, M)
        dom = true
        for j in lay.ss_slots
            if _to_int(w[j]) < 0
                dom = false
                break
            end
        end
        dom || continue
        q = w[lay.u1_slots]
        ss = Int[_to_int(w[j]) for j in lay.ss_slots]
        D = get!(() -> Dict{Vector{Int}, T}(), sectors, q)
        D[ss] = get(D, ss, zero(T)) + T(m)
    end
    return sectors
end

"""
    decompose_character(G, weights, multiplicities) -> ProductRep or Rep
    decompose_character(G, dict)

Decompose a Weyl-invariant (virtual) character of `G`, given on flattened
weights, into irreps.  Only the dominant weights are used: the highest one (by
height) is removed together with the dominant character of its irrep until
nothing is left.  `G` may be a `LieAlgebra` (returns a [`Rep`](@ref)) or a
[`ProductAlgebra`](@ref) (returns a [`ProductRep`](@ref)).

This is slow compared to the specialised algorithms, but makes no use of them,
so it serves as an independent check of tensor products, plethysms and branching.
"""
function decompose_character(G::ProductAlgebra, W::AbstractVector, M::AbstractVector)
    lay = _layout(G)
    sectors = _sectors(lay, W, M, BigInt)
    return _product_rep(G, Dict{ProductIrrep, BigInt}(_peel(G, sectors)))
end

function decompose_character(g::LieAlgebra, W::AbstractVector, M::AbstractVector)
    X = decompose_character(ProductAlgebra(g), W, M)
    return _to_simple_rep(g, X)
end

decompose_character(G, d::AbstractDict) = decompose_character(G, collect(keys(d)), collect(values(d)))

function _to_simple_rep(g::LieAlgebra, X::ProductRep)
    d = Dict{Vector{Int}, BigInt}(R.factors[1].dynkin_labels => big(m) for (R, m) in X.components)
    return _dict_to_rep(g, d)
end

# ---------------------------------------------------------------------------
# Character arithmetic on flattened weights (used by the generic methods)
# ---------------------------------------------------------------------------

function _char_dict(R)
    W, M = flat_character(R)
    return Dict{eltype(W), BigInt}(w => big(m) for (w, m) in zip(W, M))
end

function _char_product(a::Dict{V, BigInt}, b::Dict{V, BigInt}) where {V}
    out = Dict{V, BigInt}()
    for (x, m) in a, (y, k) in b
        z = x .+ y
        out[z] = get(out, z, big(0)) + m * k
    end
    filter!(p -> !iszero(p.second), out)
    return out
end

_char_adams(a::Dict{V, BigInt}, k::Int) where {V} = Dict{V, BigInt}(k .* x => m for (x, m) in a)

function _tensor_product_character(R1::ProductIrrep, R2::ProductIrrep)
    d = _char_product(_char_dict(R1), _char_dict(R2))
    return decompose_character(R1.algebra, d)
end
