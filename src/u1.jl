"""
Abelian u(1) factors.

A `U1{T}` is a one-dimensional abelian Lie algebra whose irreps are labelled by a
charge of type `T`.  It is kept separate from [`LieAlgebra`](@ref): it has no roots,
a trivial Weyl group and no Dynkin labels, so none of the simple-algebra kernels
need to know about it.  Products with simple algebras are formed with
[`ProductAlgebra`](@ref).
"""

# ---------------------------------------------------------------------------
# Symbolic charges: linear forms  b + Σₛ cₛ·s
# ---------------------------------------------------------------------------

"""
    AffineCharge(sym::Symbol)                    # 1·sym
    AffineCharge(sym::Symbol, a, b)              # a·sym + b
    AffineCharge(b::Real)                        # a constant
    AffineCharge(b, :s₁ => c₁, :s₂ => c₂, …)     # b + c₁ s₁ + c₂ s₂ + …

An exact charge that is a linear form `b + Σₛ cₛ·s` in formal symbols `s`, with
rational coefficients.  It is meant for labels that are not numbers, such as a
generic dilatation `Δ = Δ₀ + k/2` of a conformal multiplet, or charges with several
independent parameters:

```julia
Δ₀ = AffineCharge(:Δ₀)
D  = U1(:D; charge_type = AffineCharge)
ψ  = U1Irrep(D, Δ₀ + 1//2)
x, y = AffineCharge(:x), AffineCharge(:y)
2x - y + 1//3                                # 2x - y + 1/3
```

Charges add (symbols may differ: the coefficients are merged) and can be scaled by
rationals, as needed by tensor products, plethysms, projection matrices and
[`change_u1_basis`](@ref).  Products of two non-constant charges are not defined,
so quantities quadratic in the charge (Casimirs, Dynkin indices, cubic anomalies)
are only available for constant charges.  [`substitute`](@ref) specializes some or
all of the symbols.

The form is kept canonical (terms with a zero coefficient dropped, symbols sorted),
so equal charges are `==` and hash alike; a constant charge equals, and hashes like,
the rational number.  `LieKiwi.coefficients(x)` returns the symbolic part as a `Dict`,
`LieKiwi.symbols(x)` the symbols, and `x.offset` the constant part.
"""
struct AffineCharge <: Number
    offset::Rational{BigInt}
    syms::Vector{Symbol}                 # sorted, distinct
    coeffs::Vector{Rational{BigInt}}     # non-zero, aligned with syms
    # inner constructor: canonicalize (merge repeated symbols, drop zeros, sort)
    function AffineCharge(offset::Rational{BigInt}, terms::AbstractVector{<:Pair})
        d = Dict{Symbol, Rational{BigInt}}()
        for (s, c) in terms
            d[s] = get(d, s, zero(Rational{BigInt})) + Rational{BigInt}(c)
        end
        ks = sort!([k for (k, v) in d if !iszero(v)], by = string)
        new(offset, ks, Rational{BigInt}[d[k] for k in ks])
    end
end

AffineCharge(b::Real, terms::Pair{Symbol}...) = AffineCharge(Rational{BigInt}(b), collect(Pair{Symbol}, terms))
AffineCharge(s::Symbol, a::Real, b::Real) = AffineCharge(b, s => a)
AffineCharge(s::Symbol) = AffineCharge(0, s => 1)
AffineCharge(x::AffineCharge) = x
AffineCharge(d::AbstractDict{Symbol}, b::Real = 0) = AffineCharge(Rational{BigInt}(b), collect(Pair{Symbol}, d))

# fast constructor from already-canonical data
_affine(b, ss::Vector{Symbol}, cs::Vector{Rational{BigInt}}) =
    AffineCharge(Rational{BigInt}(b), Pair{Symbol, Rational{BigInt}}[s => c for (s, c) in zip(ss, cs)])

"""
    coefficients(x::AffineCharge) -> Dict{Symbol, Rational{BigInt}}

The non-zero coefficients of the symbols in `x` (the constant part is `x.offset`).
"""
coefficients(x::AffineCharge) = Dict{Symbol, Rational{BigInt}}(zip(x.syms, x.coeffs))

"""
    symbols(x::AffineCharge) -> Vector{Symbol}

The symbols that occur in `x` with a non-zero coefficient, sorted.
"""
symbols(x::AffineCharge) = copy(x.syms)

_is_constant(x::AffineCharge) = isempty(x.syms)

function Base.:+(x::AffineCharge, y::AffineCharge)
    _is_constant(y) && return _affine(x.offset + y.offset, x.syms, x.coeffs)
    _is_constant(x) && return _affine(x.offset + y.offset, y.syms, y.coeffs)
    return AffineCharge(x.offset + y.offset,
                        vcat(Pair{Symbol, Rational{BigInt}}[s => c for (s, c) in zip(x.syms, x.coeffs)],
                             Pair{Symbol, Rational{BigInt}}[s => c for (s, c) in zip(y.syms, y.coeffs)]))
end
Base.:-(x::AffineCharge) = _affine(-x.offset, x.syms, -x.coeffs)
Base.:-(x::AffineCharge, y::AffineCharge) = x + (-y)
function Base.:*(c::Union{Integer, Rational}, x::AffineCharge)
    iszero(c) && return AffineCharge(0)
    return _affine(c * x.offset, x.syms, c .* x.coeffs)
end
Base.:*(x::AffineCharge, c::Union{Integer, Rational}) = c * x
Base.:/(x::AffineCharge, c::Union{Integer, Rational}) = _affine(x.offset / c, x.syms, x.coeffs ./ c)
Base.://(x::AffineCharge, c::Integer) = x / c
function Base.:*(x::AffineCharge, y::AffineCharge)
    _is_constant(x) && return x.offset * y
    _is_constant(y) && return y.offset * x
    error("The product of two non-constant charges $x and $y is not defined")
end
function Base.:/(x::AffineCharge, y::AffineCharge)
    _is_constant(y) || error("Cannot divide by the non-constant charge $y")
    return x / y.offset
end

Base.zero(::Type{AffineCharge}) = AffineCharge(0)
Base.zero(::AffineCharge) = AffineCharge(0)
Base.one(::Type{AffineCharge}) = AffineCharge(1)
Base.iszero(x::AffineCharge) = _is_constant(x) && iszero(x.offset)
Base.isinteger(x::AffineCharge) = _is_constant(x) && isinteger(x.offset)

Base.convert(::Type{AffineCharge}, x::AffineCharge) = x
Base.convert(::Type{AffineCharge}, x::Union{Integer, Rational}) = AffineCharge(x)
Base.promote_rule(::Type{AffineCharge}, ::Type{<:Integer}) = AffineCharge
Base.promote_rule(::Type{AffineCharge}, ::Type{<:Rational}) = AffineCharge

Base.:(==)(x::AffineCharge, y::AffineCharge) = x.offset == y.offset && x.syms == y.syms && x.coeffs == y.coeffs
Base.hash(x::AffineCharge, h::UInt) =
    _is_constant(x) ? hash(x.offset, h) : hash((:AffineCharge, x.offset, x.syms, x.coeffs), h)

# ---------------------------------------------------------------------------
# substitute
# ---------------------------------------------------------------------------

function _subs_dict(subs)
    d = Dict{Symbol, Any}()
    for p in subs
        p isa Pair{Symbol} || error("Substitutions are given as :symbol => value pairs")
        v = p.second
        v isa Union{Integer, Rational, AffineCharge} ||
            error("Cannot substitute $(p.first) => $v: the value must be rational or an AffineCharge")
        d[p.first] = v
    end
    return d
end

"""
    substitute(x, :s => value, …; charge_type = nothing)

Replace the symbols `s` of symbolic charges ([`AffineCharge`](@ref)) by rational
numbers or by other symbolic charges; symbols not mentioned stay symbolic.  `x` may
be a charge, a [`U1`](@ref) irrep, a [`ProductIrrep`](@ref) or a
[`ProductRep`](@ref) (charges that become equal are merged), or any other number
(returned unchanged).

With `charge_type = T` every u(1) factor of the result is rebuilt with charge type
`T` (name and normalization kept), so that a generic result evaluated at numbers
can be compared with a computation done with numeric charges from the start:

```julia
x = AffineCharge(:x)
G = SU(2) × U1(:q; charge_type = AffineCharge)
X = plethysm(G([1], x), SymmetricIrrep([2]))
substitute(X, :x => 1//3; charge_type = Rational{Int}) ==
    plethysm((SU(2) × U1(:q))([1], 1//3), SymmetricIrrep([2]))     # true
```
"""
function substitute(x::AffineCharge, subs::Pair...)
    d = _subs_dict(subs)
    out = AffineCharge(x.offset)
    for (s, c) in zip(x.syms, x.coeffs)
        out = out + c * get(d, s, AffineCharge(s))
    end
    return out
end
substitute(x::Number, subs::Pair...) = x

_qstr(x::Rational) = denominator(x) == 1 ? string(numerator(x)) : string(numerator(x), "/", denominator(x))
_qstr(x::Integer) = string(x)
_qstr(x) = string(x)

function Base.show(io::IO, x::AffineCharge)
    if _is_constant(x)
        print(io, _qstr(x.offset))
        return
    end
    coef(b) = b == 1 ? "" : isinteger(b) ? _qstr(b) : "(" * _qstr(b) * ")"
    for (k, (sym, a)) in enumerate(zip(x.syms, x.coeffs))
        if k == 1
            print(io, a < 0 ? "-" : "", coef(abs(a)))
        else
            print(io, a > 0 ? " + " : " - ", coef(abs(a)))
        end
        print(io, sym)
    end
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

# substitute for u(1) algebras and irreps (see `substitute(::AffineCharge, ...)`)
_ctype(::U1{T}) where {T} = T

_retype_u1(u::U1, ::Nothing) = u
_retype_u1(u::U1, T::Type) = U1{T}(u.name, u.normalization)

function _as_charge(q, ::Type{T}, u) where {T}
    T === AffineCharge && return AffineCharge(q)
    q isa AffineCharge && (_is_constant(q) || error("Charge $q of $u still contains symbols; cannot convert it to $T"))
    v = q isa AffineCharge ? q.offset : q
    try
        return convert(T, v)
    catch err
        err isa Union{InexactError, OverflowError, MethodError} || rethrow()
        error("Charge $v cannot be represented as $T; use a wider charge_type")
    end
end

substitute(u::U1, subs::Pair...; charge_type = nothing) = _retype_u1(u, charge_type)

function substitute(r::U1Irrep, subs::Pair...; charge_type = nothing)
    u = _retype_u1(r.algebra, charge_type)
    return U1Irrep(u, _as_charge(substitute(r.charge, subs...), _ctype(u), u))
end
