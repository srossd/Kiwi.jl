"""
Truncated power series in one or more grading variables, whose coefficients are
integers or representations.
"""

const _Exponent{K} = NTuple{K, Int}

"""
    GradedSeries{K, C}
    GradedSeries(coefficients; up_to, grading, degree_weights, algebra)

A power series in `K` grading variables, known up to a truncation degree.  The
coefficients are integers (`C` is `Int`, or `BigInt` when one of them does not fit)
or (virtual) representations (`C` is [`Rep`](@ref) or [`ProductRep`](@ref)).

`s[n]` is the coefficient of `tⁿ` for one variable, and `s[(n₁, n₂)]` or `s[n₁, n₂]`
that of a monomial in several.  Asking for a coefficient beyond
[`degree_bound`](@ref) is an error, since it is not known.  Series can be added,
subtracted, multiplied (tensor products of the coefficients), scaled by integers and
truncated (`truncate(s, n)`); the result is known up to the smaller of the bounds.
[`coefficients`](@ref) returns the nonzero coefficients.

Series normally come from [`plethystic_exp`](@ref) and [`hilbert_series`](@ref).  To
build one directly, give a dictionary from exponents to coefficients together with
`up_to`, or the vector of integer coefficients `[s₀, s₁, …]` of a series in one variable:

```julia
GradedSeries([1, 0, 1, 1, 1])                            # 1 + t^2 + t^3 + t^4 + O(t^5)
GradedSeries(Dict((0, 0) => 1, (1, 2) => 3); up_to = 5, grading = (:t, :y))
```

The *total degree* of `t₁^n₁ ⋯ t_K^n_K`, which the truncation refers to, is
`Σ wᵢ nᵢ` with the integers `w = degree_weights` (default: all 1).
"""
struct GradedSeries{K, C}
    coefficients::Dict{_Exponent{K}, C}
    bound::Int
    gradings::NTuple{K, Symbol}
    degree_weights::NTuple{K, Int}
    algebra::Union{Nothing, LieAlgebra, ProductAlgebra}    # nothing for integer coefficients
end

_total_degree(w::NTuple{K, Int}, d::_Exponent{K}) where {K} = sum(w .* d)

_zero_coefficient(::Nothing) = 0
_zero_coefficient(g::LieAlgebra) = Rep(g, Dict{Irrep, Int}())
_zero_coefficient(G::ProductAlgebra) = ProductRep(G)

_one_coefficient(::Nothing) = 1
_one_coefficient(g::LieAlgebra) = Rep(_trivial_factor(g))
_one_coefficient(G::ProductAlgebra) = ProductRep(_trivial_irrep(G))

_is_zero_coefficient(c::Integer) = iszero(c)
_is_zero_coefficient(X::Union{Rep, ProductRep}) = all(iszero, values(X.components))

_check_coefficient(::Nothing, c) = c isa Integer || error("Expected integer coefficients, got $c")
_check_coefficient(G, c) =
    (c isa (G isa LieAlgebra ? Rep : ProductRep) && c.algebra == G) || error("Expected representations of $G, got $c")

# Drops zeros and everything beyond the bound, and picks the coefficient type
function _graded_series(coeffs::Dict{_Exponent{K}}, bound::Int, names::NTuple{K, Symbol},
                        w::NTuple{K, Int}, G) where {K}
    bound >= 0 || error("The truncation degree must be nonnegative (got $bound)")
    kept = filter(coeffs) do (d, c)
        _check_coefficient(G, c)
        n = _total_degree(w, d)
        n >= 0 || _is_zero_coefficient(c) || error("The monomial with exponents $d has negative total degree $n")
        n <= bound && !_is_zero_coefficient(c)
    end
    C = G isa LieAlgebra ? Rep : G isa ProductAlgebra ? ProductRep :
        all(c -> typemin(Int) <= c <= typemax(Int), values(kept)) ? Int : BigInt
    return GradedSeries{K, C}(Dict{_Exponent{K}, C}(kept), bound, names, w, G)
end

# a series with the same variables as `s`
_like(s::GradedSeries{K}, coeffs::Dict{_Exponent{K}}, G = s.algebra; bound::Int = s.bound) where {K} =
    _graded_series(coeffs, bound, s.gradings, s.degree_weights, G)

_exponent(n::Integer) = (Int(n),)
_exponent(d::Tuple{Vararg{Integer}}) = map(Int, d)
_exponent(d) = error("Cannot interpret $d as a degree; give an integer or a tuple of integers")

_default_gradings(K::Int) = K == 1 ? (:t,) : K == 2 ? (:t, :y) : ntuple(i -> Symbol(:t, i), K)

function _grading_names(grading, K::Int)
    grading === nothing && return _default_gradings(K)
    names = grading isa Symbol ? (grading,) : Tuple(grading)
    length(names) == K || error("$(length(names)) names given for $K grading variables")
    all(x -> x isa Symbol, names) && allunique(names) || error("The grading variables need distinct Symbols as names")
    return names
end

_algebra_of(::Integer) = nothing
_algebra_of(X) = X.algebra

function GradedSeries(coeffs::AbstractDict; up_to::Integer, grading = nothing, degree_weights = nothing,
                      algebra = isempty(coeffs) ? nothing : _algebra_of(first(values(coeffs))))
    K = !isempty(coeffs) ? length(_exponent(first(keys(coeffs)))) :
        (grading === nothing || grading isa Symbol) ? 1 : length(grading)
    d = Dict{_Exponent{K}, Any}()
    for (k, c) in coeffs
        e = _exponent(k)
        length(e) == K || error("All exponents need the same number of variables")
        d[e] = c
    end
    w = degree_weights === nothing ? ntuple(_ -> 1, K) : _exponent(degree_weights)
    length(w) == K || error("$(length(w)) degree weights given for $K grading variables")
    return _graded_series(d, Int(up_to), _grading_names(grading, K), w, algebra)
end
GradedSeries(v::AbstractVector{<:Integer}; up_to::Integer = length(v) - 1, grading = nothing) =
    up_to < length(v) ? GradedSeries(Dict(n - 1 => c for (n, c) in enumerate(v)); up_to, grading, algebra = nothing) :
    error("Only $(length(v)) coefficients given for a series up to degree $up_to")

"""
    degree_bound(s::GradedSeries)

The truncation degree: the coefficients of `s` are exact up to this total degree.
"""
degree_bound(s::GradedSeries) = s.bound

"""
    gradings(s::GradedSeries)

The names of the grading variables, e.g. `(:t,)` or `(:t, :y)`.
"""
gradings(s::GradedSeries) = s.gradings

"""
    coefficients(s::GradedSeries) -> Dict

The nonzero coefficients, keyed by the exponent (an integer for one variable, a tuple
for several).
"""
coefficients(s::GradedSeries) = copy(s.coefficients)
coefficients(s::GradedSeries{1, C}) where {C} = Dict{Int, C}(d[1] => c for (d, c) in s.coefficients)

function Base.getindex(s::GradedSeries{K}, d::Tuple{Vararg{Integer}}) where {K}
    length(d) == K || error("Expected $K exponents, got $(length(d))")
    e = _exponent(d)
    _total_degree(s.degree_weights, e) <= s.bound ||
        error("The coefficient at $d is not known: the series is truncated at total degree $(s.bound)")
    return get(() -> _zero_coefficient(s.algebra), s.coefficients, e)
end
Base.getindex(s::GradedSeries, d::Integer...) = s[d]

Base.:(==)(a::GradedSeries{K}, b::GradedSeries{K}) where {K} =
    a.bound == b.bound && a.gradings == b.gradings && a.degree_weights == b.degree_weights &&
    a.algebra == b.algebra && a.coefficients == b.coefficients
Base.:(==)(::GradedSeries, ::GradedSeries) = false
Base.hash(s::GradedSeries, h::UInt) =
    hash((:GradedSeries, s.bound, s.gradings, s.degree_weights, s.algebra, s.coefficients), h)

function _check_compatible(a::GradedSeries, b::GradedSeries)
    a.gradings == b.gradings || error("The series have different grading variables, $(a.gradings) and $(b.gradings)")
    a.degree_weights == b.degree_weights ||
        error("The total degrees of the series are defined differently, with weights $(a.degree_weights) and $(b.degree_weights)")
    a.algebra == b.algebra || a.algebra === nothing || b.algebra === nothing ||
        error("The coefficients are representations of different algebras, $(a.algebra) and $(b.algebra)")
end

# An integer n stands for n copies of the trivial representation
_promote_coefficient(::Nothing, c) = c
_promote_coefficient(G, c) = c
_promote_coefficient(G::Union{LieAlgebra, ProductAlgebra}, n::Integer) = _scale(n, _one_coefficient(G))

# arithmetic that widens to BigInt rather than overflowing
_widen(X::Rep) = Rep(X.algebra, Dict{Irrep, BigInt}(X.components))
_narrow_rep(X::Rep) = _dict_to_rep(X.algebra, Dict{Vector{Int}, BigInt}(r.dynkin_labels => m for (r, m) in X.components))
_scale(n::Integer, c::Integer) = big(n) * c
_scale(n::Integer, X::Rep) = _narrow_rep(Rep(X.algebra, Dict{Irrep, BigInt}(r => big(n) * m for (r, m) in X.components)))
_scale(n::Integer, X::ProductRep) = n * X
_add(a::Integer, b::Integer) = big(a) + b
_add(a::Rep, b::Rep) = _narrow_rep(_widen(a) + b)
_add(a::ProductRep, b::ProductRep) = a + b
_multiply(a::Integer, b) = _scale(a, b)
_multiply(a, b::Integer) = _scale(b, a)
_multiply(a::Integer, b::Integer) = big(a) * b
_multiply(a::ProductRep, b::ProductRep) = tensor_product(a, b)
_total_size(X::Rep) = sum((abs(big(m)) * dimension(r) for (r, m) in X.components); init = big(0))
_multiply(a::Rep, b::Rep) =
    _total_size(a) * _total_size(b) < big(2)^62 ? tensor_product(a, b) : tensor_product(_widen(a), _widen(b))

function Base.:+(a::GradedSeries{K}, b::GradedSeries{K}) where {K}
    _check_compatible(a, b)
    G = something(a.algebra, b.algebra, Some(nothing))
    out = Dict{_Exponent{K}, Any}(d => _promote_coefficient(G, c) for (d, c) in a.coefficients)
    for (d, c) in b.coefficients
        x = _promote_coefficient(G, c)
        out[d] = haskey(out, d) ? _add(out[d], x) : x
    end
    return _like(a, out, G; bound = min(a.bound, b.bound))
end

function Base.:*(a::GradedSeries{K}, b::GradedSeries{K}) where {K}
    _check_compatible(a, b)
    G = something(a.algebra, b.algebra, Some(nothing))
    N = min(a.bound, b.bound)
    deg(d) = _total_degree(a.degree_weights, d)
    out = Dict{_Exponent{K}, Any}()
    for (d1, c1) in a.coefficients, (d2, c2) in b.coefficients
        deg(d1) + deg(d2) <= N || continue
        d = d1 .+ d2
        x = _multiply(c1, c2)
        out[d] = haskey(out, d) ? _add(out[d], x) : x
    end
    return _like(a, out, G; bound = N)
end

Base.:*(n::Integer, s::GradedSeries{K}) where {K} =
    _like(s, Dict{_Exponent{K}, Any}(d => _scale(n, c) for (d, c) in s.coefficients))
Base.:*(s::GradedSeries, n::Integer) = n * s
Base.:-(s::GradedSeries) = -1 * s
Base.:-(a::GradedSeries, b::GradedSeries) = a + (-b)

"""
    truncate(s::GradedSeries, n)

Forget the coefficients of `s` beyond total degree `n`.
"""
function Base.truncate(s::GradedSeries, n::Integer)
    n <= s.bound || error("The series is only known up to total degree $(s.bound)")
    return _like(s, s.coefficients; bound = Int(n))
end

"""
    substitute(s::GradedSeries, :x => value, …; charge_type = nothing)

Substitute into the symbolic u(1) charges of the coefficients.
"""
function substitute(s::GradedSeries{K}, subs::Pair...; charge_type = nothing) where {K}
    s.algebra === nothing && return s
    out = Dict{_Exponent{K}, Any}(d => substitute(c, subs...; charge_type) for (d, c) in s.coefficients)
    return _like(s, out, substitute(s.algebra, subs...; charge_type))
end

# ---------------------------------------------------------------------------
# Display
# ---------------------------------------------------------------------------

function _monomial_string(names, d)
    fs = [n == 1 ? string(x) : "$x^$(n < 0 ? "($n)" : n)" for (x, n) in zip(names, d) if n != 0]
    return join(fs, " ")
end

# Σ c·monomial for integers c, in the given order of exponents
function _polynomial_string(terms, names)
    io = IOBuffer()
    for (i, (d, c)) in enumerate(terms)
        m = _monomial_string(names, d)
        print(io, i == 1 ? (c < 0 ? "-" : "") : (c < 0 ? " - " : " + "))
        a = abs(big(c))
        print(io, isempty(m) ? a : a == 1 ? m : "$a $m")
    end
    return isempty(terms) ? "0" : String(take!(io))
end

# lowest total degree first; within one degree, higher powers of the first variables first
_sorted_terms(coeffs, w) = sort!(collect(coeffs), by = p -> (_total_degree(w, p.first), map(-, p.first)))

function Base.show(io::IO, s::GradedSeries{K}) where {K}
    terms = _sorted_terms(s.coefficients, s.degree_weights)
    if s.algebra === nothing
        print(io, _polynomial_string(terms, s.gradings))
    else
        print(io, isempty(terms) ? "0" :
                  join((strip("($c) " * _monomial_string(s.gradings, d)) for (d, c) in terms), " + "))
    end
    print(io, " + O(", K == 1 && s.degree_weights == (1,) ? "$(s.gradings[1])^$(s.bound + 1)" :
                       "total degree $(s.bound + 1)", ")")
end
