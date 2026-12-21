"""
Direct sums of simple and abelian Lie algebras and their irreps.

A [`ProductAlgebra`](@ref) stores its factors (simple [`LieAlgebra`](@ref)s and
[`U1`](@ref)s) as a tuple; a [`ProductIrrep`](@ref) stores one irrep per factor.
Everything that is multiplicative over factors (dimension, conjugation,
congruency class, Frobenius–Schur indicator, characters, tensor products) is
computed factor by factor with the existing simple-algebra kernels.
"""

# ---------------------------------------------------------------------------
# ProductAlgebra
# ---------------------------------------------------------------------------

"""
    ProductAlgebra(factors...)
    g × h

The direct sum of the given Lie algebras (simple [`LieAlgebra`](@ref)s and
[`U1`](@ref)s).  Nested products are flattened, so `(g × h) × k == g × (h × k)`.
The factors are stored as a tuple, in order.

```julia
G = SU(3) × SU(2) × U1(:Y; normalization = 3//5)
```
"""
struct ProductAlgebra{F<:Tuple} <: AbstractLieAlgebra
    factors::F
    function ProductAlgebra(fs::Tuple)
        flat = _flatten_algebras(fs)
        isempty(flat) && error("A ProductAlgebra needs at least one factor")
        for f in flat
            f isa Union{LieAlgebra, U1} || error("Unsupported factor $f in ProductAlgebra")
        end
        new{typeof(flat)}(flat)
    end
end

ProductAlgebra(fs::AbstractLieAlgebra...) = ProductAlgebra(fs)

_flatten_algebras(fs::Tuple) = Tuple(Iterators.flatten(f isa ProductAlgebra ? f.factors : (f,) for f in fs))

LinearAlgebra.cross(a::AbstractLieAlgebra, b::AbstractLieAlgebra) = ProductAlgebra(a, b)

"""
    factors(G::ProductAlgebra)
    factors(R::ProductIrrep)

The tuple of factors.
"""
factors(G::ProductAlgebra) = G.factors

Base.:(==)(a::ProductAlgebra, b::ProductAlgebra) = length(a.factors) == length(b.factors) && all(map(==, a.factors, b.factors))
Base.hash(G::ProductAlgebra, h::UInt) = hash((:ProductAlgebra, G.factors...), h)
Base.show(io::IO, G::ProductAlgebra) = join(io, G.factors, " × ")

lie_rank(G::ProductAlgebra) = sum(lie_rank, G.factors)
dimension(G::ProductAlgebra) = sum(dimension, G.factors)

"""
    dual_coxeter_number(G::ProductAlgebra)

Tuple with the dual Coxeter number of each factor (0 for u(1)).
"""
dual_coxeter_number(G::ProductAlgebra) = map(dual_coxeter_number, G.factors)

"""
    weyl_group_order(G::ProductAlgebra)

Order of the product Weyl group (u(1) factors contribute 1).
"""
function weyl_group_order(G::ProductAlgebra)
    o = prod(big(weyl_group_order(f)) for f in G.factors)
    return o <= typemax(Int) ? Int(o) : o
end

_trivial_factor(f::LieAlgebra) = Irrep(f, zeros(Int, lie_rank(f)))
_trivial_factor(f::U1) = U1Irrep(f, 0)
_trivial_irrep(G::ProductAlgebra) = ProductIrrep(G, map(_trivial_factor, G.factors))

_as_product(G::ProductAlgebra) = G
_as_product(g::Union{LieAlgebra, U1}) = ProductAlgebra(g)

# ---------------------------------------------------------------------------
# ProductIrrep
# ---------------------------------------------------------------------------

"""
    ProductIrrep(G::ProductAlgebra, labels...)
    ProductIrrep(irreps...)
    G(labels...)
    a ⊠ b

An irrep of a [`ProductAlgebra`](@ref): one irrep per factor, stored as a tuple.
Each label is an [`Irrep`](@ref) or a vector of Dynkin labels for a simple factor,
and a [`U1Irrep`](@ref) or a charge for a u(1) factor.

```julia
G = SU(3) × SU(2) × U1(:Y)
Q = G([1, 0], [1], 1//6)                # (3, 2)_{1/6}
Q == ProductIrrep(Irrep(SU(3), [1, 0]), Irrep(SU(2), [1]), U1Irrep(U1(:Y), 1//6))
```
"""
struct ProductIrrep{A<:ProductAlgebra, F<:Tuple} <: AbstractIrrep
    algebra::A
    factors::F
    function ProductIrrep(G::ProductAlgebra, fs::Tuple)
        length(fs) == length(G.factors) ||
            error("$(length(fs)) irreps given for the $(length(G.factors)) factors of $G")
        for (g, r) in zip(G.factors, fs)
            r.algebra == g || error("Irrep $r is not an irrep of the factor $g")
        end
        new{typeof(G), typeof(fs)}(G, fs)
    end
end

_factor_irrep(g::LieAlgebra, r::Irrep) = r
_factor_irrep(g::LieAlgebra, x::AbstractVector{<:Integer}) = Irrep(g, collect(Int, x))
_factor_irrep(u::U1, r::U1Irrep) = r
_factor_irrep(u::U1, q::Number) = U1Irrep(u, q)
_factor_irrep(g, x) = error("Cannot interpret $x as an irrep of $g")

function ProductIrrep(G::ProductAlgebra, labels...)
    length(labels) == length(G.factors) ||
        error("$(length(labels)) labels given for the $(length(G.factors)) factors of $G")
    return ProductIrrep(G, Tuple(_factor_irrep(g, x) for (g, x) in zip(G.factors, labels)))
end

function ProductIrrep(rs::AbstractIrrep...)
    flat = Tuple(Iterators.flatten(r isa ProductIrrep ? r.factors : (r,) for r in rs))
    G = ProductAlgebra(Tuple(r.algebra for r in flat))
    return ProductIrrep(G, flat)
end

(G::ProductAlgebra)(labels...) = ProductIrrep(G, labels...)

"""
    a ⊠ b

External tensor product: the irrep of the product of the two algebras.
"""
⊠(a::AbstractIrrep, b::AbstractIrrep) = ProductIrrep(a, b)

factors(R::ProductIrrep) = R.factors

Base.:(==)(a::ProductIrrep, b::ProductIrrep) = a.algebra == b.algebra && all(map(==, a.factors, b.factors))
Base.hash(R::ProductIrrep, h::UInt) = hash((:ProductIrrep, R.factors...), h)

_short(r::Irrep) = "[" * join(r.dynkin_labels, ",") * "]"
_short(r::U1Irrep) = _qstr(r.charge)
Base.show(io::IO, R::ProductIrrep) = print(io, "(", join((_short(r) for r in R.factors), ", "), ")")

_narrow(x::Integer) = typemin(Int) <= x <= typemax(Int) ? Int(x) : big(x)

"""
    dimension(R::ProductIrrep)

Product of the factor dimensions.
"""
dimension(R::ProductIrrep) = _narrow(prod(big(dimension(r)) for r in R.factors))

conjugate(R::ProductIrrep) = ProductIrrep(R.algebra, map(conjugate, R.factors))
is_trivial(R::ProductIrrep) = all(is_trivial, R.factors)
is_self_conjugate(R::ProductIrrep) = all(is_self_conjugate, R.factors)

"""
    congruency_class(R::ProductIrrep)

Tuple of the congruency classes of the factors (the charge for a u(1) factor).
"""
congruency_class(R::ProductIrrep) = map(congruency_class, R.factors)

"""
    frobenius_schur_indicator(R::ProductIrrep)

`0` unless every factor is self-conjugate, and otherwise the product of the
factor indicators.
"""
function frobenius_schur_indicator(R::ProductIrrep)
    s = 1
    for r in R.factors
        f = frobenius_schur_indicator(r)
        f == 0 && return 0
        s *= f
    end
    return s
end

is_real(R::ProductIrrep) = frobenius_schur_indicator(R) == 1

"""
    quadratic_casimir(R::ProductIrrep)

Tuple with the quadratic Casimir of each factor (`κ q²` for a u(1)).
"""
quadratic_casimir(R::ProductIrrep) = map(quadratic_casimir, R.factors)

"""
    dynkin_index(R::ProductIrrep)

Tuple with the Dynkin index of `R` with respect to each factor:
`index(Rₐ) · ∏_{b≠a} dim R_b`, i.e. `tr_R(TₐTₐ)` for a normalized generator `Tₐ`
of factor `a`.
"""
function dynkin_index(R::ProductIrrep)
    dims = map(r -> big(dimension(r)), R.factors)
    total = prod(dims)
    return ntuple(length(R.factors)) do a
        dynkin_index(R.factors[a]) * div(total, dims[a])
    end
end

"""
    dimension_label(R::ProductIrrep)

A label such as `"(3, 2)_1/6"`: the dimension labels of the simple factors and, as
a subscript, the u(1) charges.
"""
function dimension_label(R::ProductIrrep)
    ss = [dimension_label(r) for r in R.factors if r isa Irrep]
    qs = [_qstr(r.charge) for r in R.factors if r isa U1Irrep]
    s = isempty(ss) ? "" : "(" * join(ss, ", ") * ")"
    if !isempty(qs)
        s *= "_" * (length(qs) == 1 ? qs[1] : "(" * join(qs, ", ") * ")")
    end
    return s
end

"""
    highest_weight(R::ProductIrrep)

The highest weight in the flattened view (see [`flat_highest_weight`](@ref)).
"""
highest_weight(R::ProductIrrep) = flat_highest_weight(R)

# ---------------------------------------------------------------------------
# ProductRep: reducible representations of product algebras
# ---------------------------------------------------------------------------

"""
    ProductRep{T}

A (possibly reducible) representation of a [`ProductAlgebra`](@ref), stored as a
dictionary from [`ProductIrrep`](@ref)s to multiplicities.  The analogue of
[`Rep`](@ref) for product algebras.
"""
struct ProductRep{T<:Integer}
    algebra::ProductAlgebra
    components::Dict{ProductIrrep, T}
    function ProductRep(G::ProductAlgebra, comps::Dict{ProductIrrep, T}) where {T<:Integer}
        for R in keys(comps)
            R.algebra == G || error("All irreps must be of $G")
        end
        new{T}(G, comps)
    end
end

ProductRep(R::ProductIrrep) = ProductRep(R.algebra, Dict{ProductIrrep, Int}(R => 1))
ProductRep(G::ProductAlgebra) = ProductRep(G, Dict{ProductIrrep, Int}())
ProductRep(G::ProductAlgebra, pairs::Pair{<:ProductIrrep, <:Integer}...) =
    _product_rep(G, Dict{ProductIrrep, BigInt}(p.first => p.second for p in pairs))

# build from a BigInt dictionary, dropping zeros and narrowing to Int when possible
function _product_rep(G::ProductAlgebra, d::Dict{ProductIrrep, <:Integer})
    S = all(c -> typemin(Int) <= c <= typemax(Int), values(d)) ? Int : BigInt
    comps = Dict{ProductIrrep, S}()
    for (R, c) in d
        iszero(c) && continue
        comps[R] = S(c)
    end
    return ProductRep(G, comps)
end

function Base.show(io::IO, X::ProductRep)
    if isempty(X.components)
        print(io, "0")
        return
    end
    terms = String[]
    for (R, m) in sort(collect(X.components), by = p -> (big(dimension(p.first)), string(p.first)))
        push!(terms, m == 1 ? string(R) : "$m × $R")
    end
    print(io, join(terms, " ⊕ "))
end

Base.getindex(X::ProductRep, R::ProductIrrep) = get(X.components, R, 0)
irreps(X::ProductRep) = collect(X.components)
dimension(X::ProductRep) = isempty(X.components) ? 0 :
    _narrow(sum(big(dimension(R)) * m for (R, m) in X.components))
conjugate(X::ProductRep) = _product_rep(X.algebra, Dict{ProductIrrep, BigInt}(conjugate(R) => m for (R, m) in X.components))
_nonzero_components(X::ProductRep) = Dict{ProductIrrep, BigInt}(R => big(m) for (R, m) in X.components if !iszero(m))
Base.:(==)(a::ProductRep, b::ProductRep) = a.algebra == b.algebra && _nonzero_components(a) == _nonzero_components(b)
Base.hash(X::ProductRep, h::UInt) = hash((:ProductRep, X.algebra, _nonzero_components(X)), h)

function Base.:+(a::ProductRep, b::ProductRep)
    a.algebra == b.algebra || error("Representations must be of the same algebra")
    d = Dict{ProductIrrep, BigInt}()
    for X in (a, b), (R, m) in X.components
        d[R] = get(d, R, big(0)) + m
    end
    return _product_rep(a.algebra, d)
end
Base.:+(a::ProductRep, b::ProductIrrep) = a + ProductRep(b)
Base.:+(a::ProductIrrep, b::ProductRep) = ProductRep(a) + b
Base.:+(a::ProductIrrep, b::ProductIrrep) = ProductRep(a) + ProductRep(b)

Base.:*(n::Integer, X::ProductRep) =
    _product_rep(X.algebra, Dict{ProductIrrep, BigInt}(R => big(n) * m for (R, m) in X.components))
Base.:*(X::ProductRep, n::Integer) = n * X

# ---------------------------------------------------------------------------
# Tensor products, factor by factor
# ---------------------------------------------------------------------------

_factor_tensor(a::Irrep, b::Irrep) = collect(tensor_product(a, b).components)
_factor_tensor(a::U1Irrep, b::U1Irrep) = [tensor_product(a, b) => 1]

"""
    tensor_product(R1::ProductIrrep, R2::ProductIrrep; method = :factorwise)

Decompose `R1 ⊗ R2` into irreps.  The default computes the tensor product of each
factor separately (Klimyk for simple factors, adding charges for u(1)s) and
takes the Cartesian product.  `method = :character` instead multiplies the
flattened characters and decomposes the result with
[`decompose_character`](@ref), which is slower but independent of the fast path.
"""
function tensor_product(R1::ProductIrrep, R2::ProductIrrep; method::Symbol = :factorwise)
    R1.algebra == R2.algebra || error("Representations must be of the same algebra")
    method === :character && return _tensor_product_character(R1, R2)
    method === :factorwise || error("Unknown method $method (use :factorwise or :character)")
    parts = map(_factor_tensor, R1.factors, R2.factors)
    d = Dict{ProductIrrep, BigInt}()
    for combo in Iterators.product(parts...)
        m = prod(big(p.second) for p in combo)
        R = ProductIrrep(R1.algebra, Tuple(p.first for p in combo))
        d[R] = get(d, R, big(0)) + m
    end
    return _product_rep(R1.algebra, d)
end

function tensor_product(A::ProductRep, B::ProductRep)
    A.algebra == B.algebra || error("Representations must be of the same algebra")
    d = Dict{ProductIrrep, BigInt}()
    for (R1, m1) in A.components, (R2, m2) in B.components
        for (R, m) in tensor_product(R1, R2).components
            d[R] = get(d, R, big(0)) + big(m1) * m2 * m
        end
    end
    return _product_rep(A.algebra, d)
end
tensor_product(A::ProductIrrep, B::ProductRep) = tensor_product(ProductRep(A), B)
tensor_product(A::ProductRep, B::ProductIrrep) = tensor_product(A, ProductRep(B))

# ---------------------------------------------------------------------------
# Characters
# ---------------------------------------------------------------------------

"""
    ProductCharacter

Character of a [`ProductIrrep`](@ref), returned by `character(R; lazy)`.  Index it
with a flattened weight (see [`flat_highest_weight`](@ref)) or with a tuple of
factor weights (a `Weight` or vector of Dynkin labels per simple factor, a charge
per u(1)).  The multiplicity is the product of the factor multiplicities; in the
lazy case each factor multiplicity is looked up in its (cached) dominant
character on demand.
"""
mutable struct ProductCharacter
    irrep::ProductIrrep
    weights::Dict{Vector, Int}
    lazy::Bool
end

"""
    character(R::ProductIrrep; lazy = false)

The character of `R` on flattened weights (a [`ProductCharacter`](@ref)).  With
`lazy = false` all weights are computed (the Cartesian product of the factor
characters); with `lazy = true` multiplicities are computed on demand.
"""
function character(R::ProductIrrep; lazy::Bool = false)
    lazy && return ProductCharacter(R, Dict{Vector, Int}(), true)
    W, M = flat_character(R)
    return ProductCharacter(R, Dict{Vector, Int}(zip(W, M)), false)
end

function Base.show(io::IO, χ::ProductCharacter)
    if χ.lazy
        print(io, "ProductCharacter for ", χ.irrep, " (", length(χ.weights), " weights computed)")
    else
        print(io, "ProductCharacter for ", χ.irrep, " with ", length(χ.weights),
              " distinct weights (dimension ", dimension(χ.irrep), ")")
    end
end

dimension(χ::ProductCharacter) = dimension(χ.irrep)
Base.length(χ::ProductCharacter) = length(χ.weights)
Base.iterate(χ::ProductCharacter, st...) = iterate(χ.weights, st...)

_factor_multiplicity(r::Irrep, w::Weight) = _lazy_multiplicity(r, w)
_factor_multiplicity(r::Irrep, w::AbstractVector) = _lazy_multiplicity(r, Weight(r.algebra, collect(w)))
_factor_multiplicity(r::U1Irrep, q) = q == r.charge ? 1 : 0

function Base.getindex(χ::ProductCharacter, ws::Tuple)
    R = χ.irrep
    length(ws) == length(R.factors) || error("Expected one weight per factor")
    m = 1
    for (r, w) in zip(R.factors, ws)
        m *= _factor_multiplicity(r, w)
        m == 0 && return 0
    end
    return m
end

function Base.getindex(χ::ProductCharacter, w::AbstractVector)
    v = get(χ.weights, w, nothing)
    v === nothing || return v
    χ.lazy || return 0
    lay = _layout(χ.irrep.algebra)
    length(w) == lay.n || error("Flattened weight must have $(lay.n) coordinates")
    m = χ[Tuple(f isa U1 ? w[first(rg)] : w[rg] for (f, rg) in zip(lay.factors, lay.ranges))]
    χ.weights[collect(w)] = m
    return m
end

# ---------------------------------------------------------------------------
# Anomaly coefficients
# ---------------------------------------------------------------------------

"""
    anomaly_coefficient(R, legs...; normalized = false)

Anomaly coefficients of a (possibly reducible) representation `R` of a
[`ProductAlgebra`](@ref) (a [`ProductIrrep`](@ref) or [`ProductRep`](@ref)), for
Weyl fermions in `R`.  The `legs` are factor indices, in any order:

* `(a, b, c)`, three u(1) legs: `Σ q_a q_b q_c` over all states;
* `(a, s, s)`, a u(1) and twice the simple factor `s`:
  `Σ q_a · index(R_s) · ∏_{t ≠ s} dim R_t`, i.e. `tr(Q_a T_s T_s)`;
* `(s, s, s)`, three times the simple factor `s`: the non-abelian anomaly
  `Σ A(R_s) · ∏_{t ≠ s} dim R_t`, with `A` the cubic anomaly coefficient
  ([`anomaly_coefficient(::Irrep)`](@ref), `A(□) = 1` for su(N));
* `(a,)`, a single u(1): the mixed gravitational anomaly `Σ q_a`.

Any other combination in which a simple factor appears exactly once (such as
`(s, s, t)`, `(a, b, s)` or `(s,)`) vanishes, since the generators of a simple
algebra are traceless.

Charges are used as stored.  With `normalized = true` each u(1) leg is
multiplied by `√κ` (see [`U1`](@ref)); the result is exact when the product of
the `κ`s is a rational square and a `Float64` otherwise.
"""
function anomaly_coefficient(X::ProductRep, legs::Integer...; normalized::Bool = false)
    G = X.algebra
    n = length(G.factors)
    all(l -> 1 <= l <= n, legs) || error("Factor indices must lie in 1:$n")
    length(legs) in (1, 3) ||
        error("Unsupported anomaly $(legs): give three legs (a triangle) or one leg (mixed gravitational)")
    us = [l for l in legs if G.factors[l] isa U1]
    ss = [l for l in legs if G.factors[l] isa LieAlgebra]
    any(s -> count(==(s), ss) == 1, ss) && return zero(Rational{BigInt})   # tr T_s = 0
    kind = if length(legs) == 1
        :grav
    elseif length(us) == 3
        :u1cubed
    elseif length(us) == 1
        :mixed
    else
        :cubic
    end
    total = zero(Rational{BigInt})
    for (R, m) in X.components
        dims = [big(dimension(r)) for r in R.factors]
        D = prod(dims)
        q(a) = _to_rational(R.factors[a].charge)
        v = if kind === :grav
            q(us[1]) * D
        elseif kind === :u1cubed
            q(us[1]) * q(us[2]) * q(us[3]) * D
        elseif kind === :mixed
            s = ss[1]
            q(us[1]) * dynkin_index(R.factors[s]) * div(D, dims[s])
        else
            s = ss[1]
            anomaly_coefficient(R.factors[s]) * div(D, dims[s])
        end
        total += m * v
    end
    (normalized && !isempty(us)) || return total
    κ = prod(G.factors[a].normalization for a in us)
    rn, rd = isqrt(numerator(κ)), isqrt(denominator(κ))
    if rn^2 == numerator(κ) && rd^2 == denominator(κ)
        return total * (rn // rd)
    end
    return Float64(total) * sqrt(Float64(κ))
end

anomaly_coefficient(R::ProductIrrep, legs::Integer...; kwargs...) =
    anomaly_coefficient(ProductRep(R), legs...; kwargs...)

# ---------------------------------------------------------------------------
# substitute (symbolic charges) on products
# ---------------------------------------------------------------------------

substitute(g::LieAlgebra, subs::Pair...; charge_type = nothing) = g
substitute(r::Irrep, subs::Pair...; charge_type = nothing) = r
substitute(X::Rep, subs::Pair...; charge_type = nothing) = X

substitute(G::ProductAlgebra, subs::Pair...; charge_type = nothing) =
    ProductAlgebra(map(f -> substitute(f, subs...; charge_type = charge_type), G.factors)...)

function substitute(R::ProductIrrep, subs::Pair...; charge_type = nothing)
    G = substitute(R.algebra, subs...; charge_type = charge_type)
    return ProductIrrep(G, map(r -> substitute(r, subs...; charge_type = charge_type), R.factors))
end

function substitute(X::ProductRep, subs::Pair...; charge_type = nothing)
    G = substitute(X.algebra, subs...; charge_type = charge_type)
    d = Dict{ProductIrrep, BigInt}()
    for (R, m) in X.components
        S = substitute(R, subs...; charge_type = charge_type)
        d[S] = get(d, S, big(0)) + m
    end
    return _product_rep(G, d)
end
