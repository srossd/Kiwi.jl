"""
Abelian u(1) factors.

A `U1{T}` is a one-dimensional abelian Lie algebra whose irreps are labelled by a
charge of type `T`.  It is kept separate from [`LieAlgebra`](@ref): it has no roots,
a trivial Weyl group and no Dynkin labels, so none of the simple-algebra kernels
need to know about it.  Products with simple algebras are formed with
[`ProductAlgebra`](@ref).
"""

# ---------------------------------------------------------------------------
# Charges of the form a·Δ₀ + b
# ---------------------------------------------------------------------------

"""
    AffineCharge(sym::Symbol, a, b)
    AffineCharge(sym::Symbol)          # 1·sym + 0
    AffineCharge(b::Real)              # a constant

An exact charge of the form `a·sym + b` with rational `a` and `b`, where `sym` is a
formal symbol.  It is meant for labels that are not numbers, such as a generic
dilatation `Δ = Δ₀ + k/2` of a conformal multiplet:

```julia
Δ₀ = AffineCharge(:Δ₀)
D  = U1(:D; charge_type = AffineCharge)
ψ  = U1Irrep(D, Δ₀ + 1//2)
```

Charges add under tensor products and can be scaled by rationals (as needed by
plethysms and projection matrices); products of two non-constant charges are not
defined.  Quantities quadratic in the charge (Casimirs, Dynkin indices) are
only available when `a = 0`.  Two charges with `a ≠ 0` must use the same symbol.
"""
struct AffineCharge <: Number
    symbol::Symbol
    coeff::Rational{BigInt}
    offset::Rational{BigInt}
    function AffineCharge(s::Symbol, a::Real, b::Real)
        ca = Rational{BigInt}(a)
        cb = Rational{BigInt}(b)
        new(iszero(ca) ? Symbol("") : s, ca, cb)
    end
end

AffineCharge(s::Symbol) = AffineCharge(s, 1, 0)
AffineCharge(b::Union{Integer, Rational}) = AffineCharge(Symbol(""), 0, b)
AffineCharge(x::AffineCharge) = x

_is_constant(x::AffineCharge) = iszero(x.coeff)

function _merge_symbol(x::AffineCharge, y::AffineCharge)
    _is_constant(x) && return y.symbol
    _is_constant(y) && return x.symbol
    x.symbol == y.symbol || error("Cannot combine charges in different symbols ($(x.symbol), $(y.symbol))")
    return x.symbol
end

Base.:+(x::AffineCharge, y::AffineCharge) = AffineCharge(_merge_symbol(x, y), x.coeff + y.coeff, x.offset + y.offset)
Base.:-(x::AffineCharge, y::AffineCharge) = AffineCharge(_merge_symbol(x, y), x.coeff - y.coeff, x.offset - y.offset)
Base.:-(x::AffineCharge) = AffineCharge(x.symbol, -x.coeff, -x.offset)
Base.:*(c::Union{Integer, Rational}, x::AffineCharge) = AffineCharge(x.symbol, c * x.coeff, c * x.offset)
Base.:*(x::AffineCharge, c::Union{Integer, Rational}) = c * x
Base.:/(x::AffineCharge, c::Union{Integer, Rational}) = AffineCharge(x.symbol, x.coeff / c, x.offset / c)
Base.://(x::AffineCharge, c::Integer) = x / c
function Base.:*(x::AffineCharge, y::AffineCharge)
    _is_constant(x) && return x.offset * y
    _is_constant(y) && return y.offset * x
    error("The product of two non-constant charges $x and $y is not defined")
end

Base.zero(::Type{AffineCharge}) = AffineCharge(0)
Base.zero(::AffineCharge) = AffineCharge(0)
Base.one(::Type{AffineCharge}) = AffineCharge(1)
Base.iszero(x::AffineCharge) = iszero(x.coeff) && iszero(x.offset)
Base.isinteger(x::AffineCharge) = _is_constant(x) && isinteger(x.offset)

Base.convert(::Type{AffineCharge}, x::AffineCharge) = x
Base.convert(::Type{AffineCharge}, x::Union{Integer, Rational}) = AffineCharge(x)
Base.promote_rule(::Type{AffineCharge}, ::Type{<:Integer}) = AffineCharge
Base.promote_rule(::Type{AffineCharge}, ::Type{<:Rational}) = AffineCharge

Base.:(==)(x::AffineCharge, y::AffineCharge) =
    x.coeff == y.coeff && x.offset == y.offset && (iszero(x.coeff) || x.symbol == y.symbol)
Base.hash(x::AffineCharge, h::UInt) =
    _is_constant(x) ? hash(x.offset, h) : hash((:AffineCharge, x.symbol, x.coeff, x.offset), h)

_qstr(x::Rational) = denominator(x) == 1 ? string(numerator(x)) : string(numerator(x), "/", denominator(x))
_qstr(x::Integer) = string(x)
_qstr(x) = string(x)

function Base.show(io::IO, x::AffineCharge)
    if _is_constant(x)
        print(io, _qstr(x.offset))
        return
    end
    a = x.coeff
    s = a == 1 ? "" : a == -1 ? "-" : _qstr(a)
    print(io, s, x.symbol)
    if !iszero(x.offset)
        print(io, x.offset > 0 ? " + " : " - ", _qstr(abs(x.offset)))
    end
end

# ---------------------------------------------------------------------------
# u(1)
# ---------------------------------------------------------------------------

"""
    U1{T}
    U1(name::Symbol = :u1; normalization = 1, charge_type = Rational{Int})

The abelian Lie algebra u(1), with irreps [`U1Irrep`](@ref) labelled by charges
of type `T` (`charge_type`).  Charges are exact and may be negative; the default
`Rational{Int}` uses overflow-checked arithmetic, and `Rational{BigInt}` or
[`AffineCharge`](@ref) (for a symbolic dilatation `Δ₀ + k/2`) can be chosen instead.

`normalization` is the number `κ > 0` fixing the generator normalization: the
quadratic Casimir and the Dynkin index of the charge-`q` irrep are `κ q²`, and
the weight-space inner product of charges is `2κ q q′` (the same convention as
for simple algebras, where the fundamental of su(n) has index 1/2).  For
example the GUT-normalized hypercharge with `Q = T₃ + Y` has `κ = 3/5`.

`name` is a label used for display and to distinguish u(1) factors; two `U1`s are
equal when their names, normalizations and charge types agree.
"""
struct U1{T<:Number} <: AbstractLieAlgebra
    name::Symbol
    normalization::Rational{BigInt}
    function U1{T}(name::Symbol = :u1, normalization::Real = 1) where {T<:Number}
        κ = Rational{BigInt}(normalization)
        κ > 0 || error("The u(1) normalization must be positive (got $normalization)")
        new{T}(name, κ)
    end
end

U1(name::Symbol = :u1; normalization::Real = 1, charge_type::Type = Rational{Int}) =
    U1{charge_type}(name, normalization)

charge_type(::U1{T}) where {T} = T

"""
    normalization(u::U1)

The normalization `κ` of the u(1) generator (see [`U1`](@ref)).
"""
normalization(u::U1) = u.normalization

Base.:(==)(a::U1{S}, b::U1{T}) where {S, T} = S == T && a.name == b.name && a.normalization == b.normalization
Base.hash(u::U1{T}, h::UInt) where {T} = hash((:U1, T, u.name, u.normalization), h)

function Base.show(io::IO, u::U1)
    print(io, "u(1)_", u.name)
    u.normalization == 1 || print(io, "[κ=", _qstr(u.normalization), "]")
end

lie_rank(::U1) = 1
dimension(::U1) = 1
dual_coxeter_number(::U1) = 0
weyl_group_order(::U1) = 1

"""
    U1Irrep{T}
    U1Irrep(u::U1{T}, q)

The one-dimensional irrep of `u` with charge `q` (converted to `T`).
"""
struct U1Irrep{T<:Number} <: AbstractIrrep
    algebra::U1{T}
    charge::T
    U1Irrep{T}(u::U1{T}, q::T) where {T<:Number} = new{T}(u, q)
end

function U1Irrep(u::U1{T}, q) where {T}
    c = try
        convert(T, q)
    catch e
        e isa Union{InexactError, OverflowError, MethodError} || rethrow()
        error("Charge $q cannot be represented as $(T) in $u; use a wider charge_type (e.g. Rational{BigInt})")
    end
    return U1Irrep{T}(u, c)
end

"""
    charge(r::U1Irrep)

The u(1) charge of `r`.
"""
charge(r::U1Irrep) = r.charge

Base.:(==)(a::U1Irrep, b::U1Irrep) = a.algebra == b.algebra && a.charge == b.charge
Base.hash(r::U1Irrep, h::UInt) = hash((r.algebra, r.charge), h)

Base.show(io::IO, r::U1Irrep) = print(io, "U1Irrep(", r.algebra, ", ", _qstr(r.charge), ")")

dimension(::U1Irrep) = 1
highest_weight(r::U1Irrep) = r.charge
conjugate(r::U1Irrep) = U1Irrep(r.algebra, -r.charge)
is_trivial(r::U1Irrep) = iszero(r.charge)
is_self_conjugate(r::U1Irrep) = iszero(r.charge)
frobenius_schur_indicator(r::U1Irrep) = iszero(r.charge) ? 1 : 0
is_real(r::U1Irrep) = iszero(r.charge)
dimension_label(r::U1Irrep) = _qstr(r.charge)

"""
    congruency_class(r::U1Irrep)

For u(1) the "center" is the whole group, so the class of an irrep is its charge.
"""
congruency_class(r::U1Irrep) = r.charge

_to_rational(q::Union{Integer, Rational}) = Rational{BigInt}(q)
function _to_rational(q::AffineCharge)
    _is_constant(q) || error("Charge $q is not a number; quadratic invariants are not defined")
    return q.offset
end
_to_rational(q) = Rational{BigInt}(q)

"""
    quadratic_casimir(r::U1Irrep)

`κ q²`, with `κ` the normalization of the u(1).
"""
quadratic_casimir(r::U1Irrep) = r.algebra.normalization * _to_rational(r.charge)^2

"""
    dynkin_index(r::U1Irrep)

`κ q²` (equal to the Casimir, since the irrep and the algebra are one-dimensional).
"""
dynkin_index(r::U1Irrep) = quadratic_casimir(r)

"""
    tensor_product(a::U1Irrep, b::U1Irrep)

The charge-`(qa + qb)` irrep.
"""
function tensor_product(a::U1Irrep, b::U1Irrep)
    a.algebra == b.algebra || error("Irreps must be of the same u(1)")
    return U1Irrep(a.algebra, a.charge + b.charge)
end
