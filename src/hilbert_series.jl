"""
Plethystic exponentials and logarithms, and Hilbert series of invariants and covariants.

The generating function of the symmetric algebra of a graded representation is
computed in one of three ways:

* `:ring`: Newton's recursion in the representation ring.  Representations are
  dictionaries from (encoded) highest weights to multiplicities, and each step is a
  Racah–Speiser product with an Adams operation of the generators.
* `:pieces`: products of the symmetric and exterior powers given by [`plethysm`](@ref).
* `:torus`: expansion on the weights, with only the wanted multiplicities extracted
  at the end (Molien–Weyl).  Only for [`hilbert_series`](@ref).
"""

# ---------------------------------------------------------------------------
# The representation ring on integer vectors
# ---------------------------------------------------------------------------

"""
    _RepRing(G, u1irreps)

Encoding of the weights of `G` as integer vectors, uniformly for simple and product
algebras: the Dynkin labels of the simple factors, and for each u(1) the coefficients
of its charge with respect to 1 and to every symbol, multiplied by a common
denominator.  `u1irreps` are the charges that have to be representable (integer
combinations of them then are, too).
"""
struct _RepRing
    algebra::Union{LieAlgebra, ProductAlgebra}
    factors::Vector{Any}
    ranges::Vector{UnitRange{Int}}
    blocks::Vector{Tuple{UnitRange{Int}, AlgebraData}}    # the simple factors
    n::Int
    denominator::Int
    symbols::Vector{Symbol}
end

_factor_list(g::LieAlgebra) = Any[g]
_factor_list(G::ProductAlgebra) = Any[G.factors...]
_factor_irreps(r::Irrep) = (r,)
_factor_irreps(R::ProductIrrep) = R.factors

# constant part and symbolic part of a charge
_charge_parts(q::AffineCharge) = (q.offset, coefficients(q))
_charge_parts(q) = (_to_rational(q), Dict{Symbol, Rational{BigInt}}())

function _RepRing(G, u1irreps)
    D = big(1)
    syms = Set{Symbol}()
    for r in u1irreps
        b, cs = _charge_parts(r.charge)
        D = lcm(D, denominator(b), (denominator(c) for c in values(cs))...)
        union!(syms, keys(cs))
    end
    return _rep_ring(G, Int(D), sort!(collect(syms)))
end

function _rep_ring(G, D::Int, syms::Vector{Symbol})
    fs = _factor_list(G)
    ranges = UnitRange{Int}[]
    blocks = Tuple{UnitRange{Int}, AlgebraData}[]
    o = 0
    for f in fs
        rg = (o + 1):(o + (f isa U1 ? 1 + length(syms) : lie_rank(f)))
        push!(ranges, rg)
        f isa LieAlgebra && push!(blocks, (rg, algebra_data(f)))
        o = last(rg)
    end
    return _RepRing(G, fs, ranges, blocks, o, D, syms)
end

function _encode(ring::_RepRing, irreps)
    v = Int[]
    for r in irreps
        if r isa Irrep
            append!(v, r.dynkin_labels)
        else
            b, cs = _charge_parts(r.charge)
            push!(v, Int(b * ring.denominator))
            append!(v, (Int(get(cs, s, 0 // 1) * ring.denominator) for s in ring.symbols))
        end
    end
    return v
end

function _decode_factor(ring::_RepRing, i::Int, v::Vector{Int})
    f = ring.factors[i]
    x = v[ring.ranges[i]]
    f isa LieAlgebra && return Irrep(f, x)
    q = Rational{BigInt}.(x .// ring.denominator)
    all(iszero, @view q[2:end]) && return U1Irrep(f, q[1])
    return U1Irrep(f, AffineCharge(q[1], (s => c for (s, c) in zip(ring.symbols, @view q[2:end]))...))
end

function _decode(ring::_RepRing, d::Dict{Vector{Int}, <:Integer})
    G = ring.algebra
    G isa LieAlgebra && return _dict_to_rep(G, d)
    return _product_rep(G, Dict{ProductIrrep, BigInt}(
        ProductIrrep(G, Tuple(_decode_factor(ring, i, v) for i in eachindex(ring.factors))) => m for (v, m) in d))
end

# All weights of the irrep with encoded highest weight `v`, added into `out` with coefficient `c`
function _add_character!(out::Dict{Vector{Int}, T}, ring::_RepRing, v::Vector{Int}, c) where {T}
    parts = [zip(_full_character(ad.algebra, v[rg])...) for (rg, ad) in ring.blocks]
    for combo in Iterators.product(parts...)
        w = copy(v)
        m = T(c)
        for ((rg, _), (x, k)) in zip(ring.blocks, combo)
            w[rg] = x
            m *= k
        end
        out[w] = get(out, w, zero(T)) + m
    end
    return out
end

function _weights(ring::_RepRing, X::Dict{Vector{Int}, T}) where {T}
    d = Dict{Vector{Int}, T}()
    for (v, c) in X
        _add_character!(d, ring, v, c)
    end
    filter!(p -> !iszero(p.second), d)
    return collect(keys(d)), collect(values(d))
end

"""
    _add_product!(out, ring, X, coeff, W, M; scale = 1)

Add `coeff · X ⊗ ψ^scale(Y)` to `out`, where `X` is a virtual representation (encoded
highest weight ⇒ multiplicity) and `Y` has weights `W` with multiplicities `M`: the
analogue of [`_virtual_times_character`](@ref) for products of algebras.
"""
function _add_product!(out::Dict{Vector{Int}, T}, ring::_RepRing, X::Dict{Vector{Int}, T}, coeff::Integer,
                       W::Vector{Vector{Int}}, M::Vector{T}; scale::Int = 1) where {T}
    buf = zeros(Int, ring.n)
    @inbounds for (ν, c) in X
        iszero(c) && continue
        a = T(coeff) * c
        for (y, m) in zip(W, M)
            for j in eachindex(buf)
                buf[j] = ν[j] + scale * y[j]
            end
            s = 1
            for (rg, ad) in ring.blocks
                x = view(buf, rg)
                x .+= 1
                s *= _rs_reflect!(x, ad)
                s == 0 && break
                x .-= 1
            end
            s == 0 && continue
            v = s * a * m
            i = Base.ht_keyindex(out, buf)
            if i > 0
                out.vals[i] += v
            else
                out[copy(buf)] = v
            end
        end
    end
    return out
end

# divide by n, dropping zeros
function _divide_exactly(X::Dict{Vector{Int}, T}, n::Int) where {T}
    out = Dict{Vector{Int}, T}()
    for (v, c) in X
        iszero(c) && continue
        q, r = divrem(c, n)
        iszero(r) || error("Non-integer multiplicity in a plethystic recursion (internal error)")
        out[v] = q
    end
    return out
end

# ---------------------------------------------------------------------------
# Generators
# ---------------------------------------------------------------------------

struct _Generator{K}
    rep::Union{Rep, ProductRep}
    degree::_Exponent{K}
    total::Int                   # total degree
    fermionic::Bool
end

struct _Generators{K}
    algebra::Union{LieAlgebra, ProductAlgebra}
    list::Vector{_Generator{K}}
    gradings::NTuple{K, Symbol}
    degree_weights::NTuple{K, Int}
end

_as_rep(r::Irrep) = Rep(r)
_as_rep(r::U1Irrep) = ProductRep(ProductIrrep(r))
_as_rep(r::ProductIrrep) = ProductRep(r)
_as_rep(X::Union{Rep, ProductRep}) = X
_as_rep(x) = error("$x is not a representation")

_split_generator(p::Pair) = (_as_rep(p.first), _exponent(p.second), false)
function _split_generator(g::Tuple{Pair, Symbol})
    g[2] in (:boson, :fermion) || error("Unknown statistic $(g[2]) (use :boson or :fermion)")
    return (_as_rep(g[1].first), _exponent(g[1].second), g[2] === :fermion)
end
_split_generator(g) = error("Cannot interpret $g as a generator; write V => degree or (V => degree, :fermion)")

function _default_degree_weights(degrees::Vector{_Exponent{K}}) where {K}
    ones_ = ntuple(_ -> 1, K)
    all(d -> sum(d) > 0, degrees) && return ones_
    w = ntuple(i -> all(d -> d[i] >= 0, degrees) ? 1 : 0, K)
    all(d -> _total_degree(w, d) > 0, degrees) && return w
    error("Every generator needs a positive total degree, or infinitely many products have the same degree. " *
          "Give degree_weights so that the weighted sums of the degrees $degrees are positive")
end

function _parse_generators(gens; grading = nothing, degree_weights = nothing)
    parsed = [_split_generator(g) for g in gens]
    isempty(parsed) && error("At least one generator is needed")
    G = parsed[1][1].algebra
    all(p -> p[1].algebra == G, parsed) || error("All generators must be representations of the same algebra")
    K = length(parsed[1][2])
    K >= 1 && all(p -> length(p[2]) == K, parsed) ||
        error("All generators need a degree in the same grading variables")
    all(p -> all(>=(0), values(p[1].components)), parsed) || error("The generators must be genuine (non-virtual) representations")
    degrees = _Exponent{K}[p[2] for p in parsed]
    w = degree_weights === nothing ? _default_degree_weights(degrees) : _exponent(degree_weights)
    length(w) == K || error("$(length(w)) degree weights given for $K grading variables")
    totals = [_total_degree(w, d) for d in degrees]
    all(>(0), totals) || error("Every generator needs a positive total degree; with degree weights $w they are $totals")
    list = [_Generator{K}(X, d, n, f) for ((X, d, f), n) in zip(parsed, totals)]
    return _Generators{K}(G, list, _grading_names(grading, K), w)
end
_parse_generators(g::Union{Pair, Tuple{Pair, Symbol}}; kwargs...) = _parse_generators([g]; kwargs...)
_parse_generators(X::ProductRep; grading, degree_weights = nothing) =
    _parse_generators(graded_generators(X; grading); grading, degree_weights)
_parse_generators(R::ProductIrrep; kwargs...) = _parse_generators(ProductRep(R); kwargs...)

# The algebra or irrep made of the given factors; a single simple factor is not wrapped
_combine_algebras(fs) = length(fs) == 1 && fs[1] isa LieAlgebra ? fs[1] : ProductAlgebra(Tuple(fs))
_combine_irreps(rs) = length(rs) == 1 && rs[1] isa Irrep ? rs[1] : ProductIrrep(rs...)

function _collect_irreps(G, pairs)
    G isa LieAlgebra &&
        return _dict_to_rep(G, _sum_pairs(Vector{Int}, (r.dynkin_labels => m for (r, m) in pairs)))
    return _product_rep(G, _sum_pairs(ProductIrrep, pairs))
end
function _sum_pairs(::Type{V}, pairs) where {V}
    d = Dict{V, BigInt}()
    for (k, m) in pairs
        d[k] = get(d, k, big(0)) + m
    end
    return d
end

"""
    graded_generators(X::ProductRep; grading, statistic = :boson)

Split a representation whose algebra has u(1) factors into the list of generators
taken by [`plethystic_exp`](@ref).  `grading` names the u(1) factors that count
as grading variables, e.g. `(:t, :y)`; their charges, which must be integers, become
the degrees.  The generators are representations of the remaining factors (an
algebra with one simple factor left is returned as that [`LieAlgebra`](@ref)).

```julia
G = SU(3) × U1(:t)
graded_generators(ProductRep(G([1, 1], 1)); grading = :t)      # [([1,1] => (1,), :boson)]
```
"""
function graded_generators(X::ProductRep; grading, statistic::Symbol = :boson)
    names = grading isa Symbol ? (grading,) : Tuple(grading)
    isempty(names) && error("Name at least one u(1) factor as grading variable")
    fs = X.algebra.factors
    at = map(names) do x
        is = findall(f -> f isa U1 && f.name === x, collect(Any, fs))
        length(is) == 1 || error("$(X.algebra) has $(length(is)) u(1) factors named $x; exactly one is needed")
        is[1]
    end
    allunique(at) || error("The grading variables must be distinct")
    rest = [i for i in eachindex(fs) if !(i in at)]
    isempty(rest) && error("Every factor of $(X.algebra) is a grading variable; no algebra is left to act on the generators")
    G = _combine_algebras([fs[i] for i in rest])
    parts = Dict{_Exponent{length(at)}, Vector{Pair}}()
    for (R, m) in X.components
        d = map(at) do i
            q = R.factors[i].charge
            isinteger(q) || error("The charge $q of $R is not an integer, so u(1)_$(fs[i].name) cannot be a grading variable")
            _to_int(q)
        end
        push!(get!(() -> Pair[], parts, d), _combine_irreps([R.factors[i] for i in rest]) => m)
    end
    return [(_collect_irreps(G, parts[d]) => d, statistic) for d in sort!(collect(keys(parts)))]
end
graded_generators(R::ProductIrrep; kwargs...) = graded_generators(ProductRep(R); kwargs...)

_u1_irreps(X::Rep) = U1Irrep[]
_u1_irreps(X::ProductRep) = U1Irrep[r for R in keys(X.components) for r in R.factors if r isa U1Irrep]
_u1_irreps(gens::_Generators) = reduce(vcat, (_u1_irreps(g.rep) for g in gens.list))

# Weights of the generators, merged when they have the same degree and statistic:
# (degree, total degree, fermionic) => (weight => multiplicity)
function _generator_weights(ring::_RepRing, gens::_Generators{K}, ::Type{T}) where {K, T}
    out = Dict{Tuple{_Exponent{K}, Int, Bool}, Dict{Vector{Int}, T}}()
    for g in gens.list
        d = get!(() -> Dict{Vector{Int}, T}(), out, (g.degree, g.total, g.fermionic))
        for (R, m) in g.rep.components
            iszero(m) || _add_character!(d, ring, _encode(ring, _factor_irreps(R)), m)
        end
    end
    return out
end

# Upper bound for the dimensions of the graded pieces (counting fermions as bosons)
function _dimension_bound(gens::_Generators, N::Int)
    dims = Dict{Int, BigInt}()
    for g in gens.list, (R, m) in g.rep.components
        dims[g.total] = get(dims, g.total, big(0)) + big(m) * dimension(R)
    end
    H = [big(1)]
    for n in 1:N
        push!(H, div(sum((e * D * H[n - k * e + 1] for (e, D) in dims for k in 1:div(n, e)); init = big(0)), n))
    end
    return maximum(H)
end

# ---------------------------------------------------------------------------
# Plethystic exponential
# ---------------------------------------------------------------------------

"""
    plethystic_exp(gens; up_to, method = :ring, grading, degree_weights) -> GradedSeries
    plethystic_exp(X::ProductRep; grading, up_to, …)

The graded symmetric algebra of the generators: the tensor product of the symmetric
algebras of the bosonic generators and the exterior algebras of the fermionic ones,
exact up to total degree `up_to`.  For a single `V => 1`, the coefficient of `tⁿ` is
`symmetric_power(V, n)`.

Each generator is `V => degree` or `(V => degree, statistic)`, with `V` a (possibly
reducible) representation, `degree` an integer or a tuple with one entry per grading
variable, and `statistic` `:boson` (the default) or `:fermion`:

```julia
plethystic_exp([Irrep(SU(3), [1, 1]) => 1]; up_to = 4)
plethystic_exp([(Q => (1, 1), :boson), (Qt => (1, -1), :boson)]; up_to = 6)
plethystic_exp([(ψ => 1, :fermion)]; up_to = 2)
```

`grading` gives the names of the variables (by default `(:t,)`, `(:t, :y)` or
`(:t1, :t2, …)`).  A [`ProductRep`](@ref) can be given instead of a list; `grading`
then names the u(1) factors whose charges are the degrees (see
[`graded_generators`](@ref)).

The total degree is `Σ wᵢ nᵢ` with `w = degree_weights`, and must be positive for every
generator.  By default it is the sum of the degrees if that is positive for every
generator, and otherwise the sum over those variables in which no generator has a
negative degree.  In the second example above it is therefore the power of `t`.

# Methods
- `:ring` uses Newton's recursion `n hₙ = Σₖ (±1)^{k+1} ψᵏ(V) hₙ₋ₖ` in the representation
  ring, where generators of degree `d` enter with weight `d`.
- `:pieces` multiplies the symmetric and antisymmetric powers of the generators, computed
  with [`plethysm`](@ref).  It is slower and serves as a check.
"""
function plethystic_exp(gens; up_to::Integer, method::Symbol = :ring, kwargs...)
    P = _parse_generators(gens; kwargs...)
    up_to >= 0 || error("up_to must be nonnegative")
    method === :ring && return _pexp_ring(P, Int(up_to))
    method === :pieces && return _pexp_pieces(P, Int(up_to))
    error("Unknown method $method (use :ring or :pieces)")
end

function _pexp_ring(gens::_Generators{K}, N::Int) where {K}
    ring = _RepRing(gens.algebra, _u1_irreps(gens))
    # N · (dimension) bounds every partial sum of the recursion
    T = _int_type_for(4 * max(N, 1) * _dimension_bound(gens, N))
    V = [(d, e, fermionic, collect(keys(ws)), collect(values(ws)))
         for ((d, e, fermionic), ws) in _generator_weights(ring, gens, T)]
    X = Dict{Vector{Int}, T}
    # levels[n + 1]: the pieces of total degree n.  With D = Σ wᵢ tᵢ∂ᵢ, the recursion is
    # D PE = PE · Σ_V Σ_k (±1)^{k+1} e_V ψᵏ(V) t^{k d_V}.
    levels = [Dict{_Exponent{K}, X}(ntuple(_ -> 0, K) => X(zeros(Int, ring.n) => one(T)))]
    for n in 1:N
        acc = Dict{_Exponent{K}, X}()
        for (d, e, fermionic, W, M) in V, k in 1:div(n, e)
            sgn = fermionic && iseven(k) ? -1 : 1
            for (d0, h) in levels[n - k * e + 1]
                _add_product!(get!(() -> X(), acc, d0 .+ k .* d), ring, h, sgn * e, W, M; scale = k)
            end
        end
        level = Dict{_Exponent{K}, X}(d => _divide_exactly(x, n) for (d, x) in acc)
        push!(levels, filter!(p -> !isempty(p.second), level))
    end
    coeffs = Dict{_Exponent{K}, Any}(d => _decode(ring, x) for level in levels for (d, x) in level)
    return _graded_series(coeffs, N, gens.gradings, gens.degree_weights, gens.algebra)
end

function _pexp_pieces(gens::_Generators{K}, N::Int) where {K}
    series(coeffs) = _graded_series(coeffs, N, gens.gradings, gens.degree_weights, gens.algebra)
    out = series(Dict{_Exponent{K}, Any}(ntuple(_ -> 0, K) => _one_coefficient(gens.algebra)))
    powers = Dict{Any, Any}()
    for g in gens.list
        power(k) = get!(powers, (g.rep, k, g.fermionic)) do
            k == 0 && return _one_coefficient(gens.algebra)
            plethysm(g.rep, SymmetricIrrep(g.fermionic ? fill(1, k) : [k]))
        end
        out = out * series(Dict{_Exponent{K}, Any}(k .* g.degree => power(k) for k in 0:div(N, g.total)))
    end
    return out
end

# ---------------------------------------------------------------------------
# Invariants and covariants
# ---------------------------------------------------------------------------

# Indices of the factors selected by `over`
function _factor_indices(G, over)
    fs = _factor_list(G)
    over === :all && return collect(eachindex(fs))
    items = over isa Union{Tuple, AbstractVector, AbstractRange} ? over :
            over isa ProductAlgebra ? over.factors : (over,)
    idx = Int[]
    for x in items
        if x isa Integer
            x in eachindex(fs) || error("Factor index $x out of range: $G has $(length(fs)) factors")
            push!(idx, x)
        else
            is = findall(f -> x isa Symbol ? f isa U1 && f.name === x : f == x, fs)
            length(is) == 1 || error("$x matches $(length(is)) factors of $G; use the factor's index instead")
            push!(idx, is[1])
        end
    end
    isempty(idx) && error("over must select at least one factor")
    allunique(idx) || error("The same factor is selected twice")
    return sort!(idx)
end

# The factors `idx` of a covariant, as a list of irreps (trivial by default)
function _covariant_factors(G, idx, covariant)
    fs = _factor_list(G)[idx]
    covariant === nothing && return Any[_trivial_factor(f) for f in fs]
    rs = covariant isa U1Irrep ? Any[covariant] : Any[_factor_irreps(covariant)...]
    length(rs) == length(fs) && all(r.algebra == f for (r, f) in zip(rs, fs)) ||
        error("The covariant $covariant must be an irrep of the factors it is taken over, $(join(fs, " × "))")
    return rs
end

# Multiplicity space of the irrep `target` of the factors `idx` in each coefficient
function _project(s::GradedSeries{K}, idx::Vector{Int}, target) where {K}
    fs = _factor_list(s.algebra)
    rest = setdiff(eachindex(fs), idx)
    G = isempty(rest) ? nothing : _combine_algebras(fs[rest])
    out = Dict{_Exponent{K}, Any}()
    for (d, X) in s.coefficients
        parts = Pair[]
        for (R, m) in X.components
            rs = _factor_irreps(R)
            all(rs[i] == t for (i, t) in zip(idx, target)) || continue
            push!(parts, (G === nothing ? nothing : _combine_irreps([rs[i] for i in rest])) => m)
        end
        out[d] = G === nothing ? sum((big(p.second) for p in parts); init = big(0)) : _collect_irreps(G, parts)
    end
    return _like(s, out, G)
end

"""
    invariants(s::GradedSeries; over = :all) -> GradedSeries

The singlets in the coefficients of `s` under some of the factors of its algebra.
`over` is `:all` or a selection of factors: indices, factors (such as `SU(3)`, when only
one factor equals it) or names of u(1)s, alone or in a tuple.  The other factors remain
as labels, so that the coefficients are representations of them; with `over = :all` the
coefficients are integers.  For a u(1) factor, the singlets are the neutral states.

```julia
G = SU(3) × SU(2)
s = plethystic_exp([G([1, 0], [1]) => 1, G([0, 1], [0]) => 1]; up_to = 6)
invariants(s)                       # integer coefficients
invariants(s; over = 1)             # su(3) singlets, as representations of su(2)
```
"""
function invariants(s::GradedSeries; over = :all)
    s.algebra === nothing && error("The coefficients are integers; there is no group action left")
    idx = _factor_indices(s.algebra, over)
    return _project(s, idx, _covariant_factors(s.algebra, idx, nothing))
end

"""
    hilbert_series(gens; up_to, over = :all, covariant, method = :ring, grading, degree_weights)

The Hilbert series of the invariants of the graded symmetric algebra of `gens`, or of
the covariants of type `covariant`: the multiplicity of that irrep (by default the
trivial one) in each graded piece.  The generators, `grading` and `degree_weights` are
those of [`plethystic_exp`](@ref).

With `over` set to some of the factors (as in [`invariants`](@ref)), `covariant` is an
irrep of those factors, and the coefficients are representations of the other ones.

```julia
hilbert_series([Irrep(SU(2), [4]) => 1]; up_to = 6)                  # binary quartic
hilbert_series([adjoint_irrep(SU(3)) => 1]; up_to = 6, covariant = adjoint_irrep(SU(3)))
```

# Methods
- `:ring` and `:pieces` project the result of [`plethystic_exp`](@ref).
- `:torus` uses the Molien–Weyl formula: the multiplicity of the irrep with highest
  weight `λ` is the coefficient of `x^λ` in `PE[χ_V(x) t] · ∏_{α>0} (1 - x^{-α})`.  The
  product over the weights of the generators is expanded one weight at a time, dropping
  the terms that can no longer contribute.  It never builds the full representations,
  which pays off for algebras of small rank and high degrees.  The Weyl
  denominator has as many terms as the Weyl group, so `:ring` is better at high rank.
"""
function hilbert_series(gens; up_to::Integer, over = :all, covariant = nothing, method::Symbol = :ring, kwargs...)
    method in (:ring, :pieces, :torus) || error("Unknown method $method (use :ring, :pieces or :torus)")
    P = _parse_generators(gens; kwargs...)
    up_to >= 0 || error("up_to must be nonnegative")
    N = Int(up_to)
    idx = _factor_indices(P.algebra, over)
    target = _covariant_factors(P.algebra, idx, covariant)
    method === :torus && return _hilbert_torus(P, N, idx, target)
    return _project(method === :ring ? _pexp_ring(P, N) : _pexp_pieces(P, N), idx, target)
end

# ---------------------------------------------------------------------------
# Molien–Weyl
# ---------------------------------------------------------------------------

const _MAX_WEYL_TERMS = 10^7

"""
    _weyl_targets(ring, idx, target) -> Vector{Tuple{Vector{Int}, Int}}

Weights `λ + ρ - wρ` with signs `det w`, for the product Weyl group of the factors `idx`
and `λ` the highest weight of the irrep `target`.  The multiplicity of `target` in a
character `f` is `Σ_w det(w) f[λ + ρ - wρ]`.
"""
function _weyl_targets(ring::_RepRing, idx::Vector{Int}, target)
    order = prod(big(weyl_group_order(ring.factors[i])) for i in idx)
    order <= _MAX_WEYL_TERMS || error("The Weyl group has $order elements, too many for method = :torus; use :ring")
    parts = map(zip(idx, target)) do (i, r)
        λ = _encode(ring, (r,))
        r isa Irrep || return [(λ, 1)]
        orb, par = _orbit(algebra_data(ring.factors[i]), ones(Int, length(λ)))
        [(λ .+ 1 .- x, iseven(p) ? 1 : -1) for (x, p) in zip(orb, par)]
    end
    return [(reduce(vcat, first.(c)), prod(last.(c))) for c in Iterators.product(parts...)][:]
end

"""
    _elimination_order(vs, r) -> permutation

Order in which to multiply the factors with exponent vectors `vs`: one after the other
of the first `r` coordinates is used up, that with the fewest factors left first.  Once
the factors with nonzero `j`-th entry are done, the `j`-th entry of a term is final.
"""
function _elimination_order(vs::Vector{Vector{Int}}, r::Int)
    left = collect(eachindex(vs))
    order = Int[]
    while true
        counts = [(count(i -> vs[i][j] != 0, left), j) for j in 1:r]
        filter!(c -> c[1] > 0, counts)
        isempty(counts) && return append!(order, left)
        j = minimum(counts)[2]
        append!(order, sort!(filter(i -> vs[i][j] != 0, left), by = i -> -vs[i][j]))
        filter!(i -> vs[i][j] == 0, left)
    end
end

function _hilbert_torus(gens::_Generators{K}, N::Int, idx::Vector{Int}, target) where {K}
    charges = U1Irrep[r for r in target if r isa U1Irrep]
    ring = _RepRing(gens.algebra, vcat(_u1_irreps(gens), charges))
    rest = setdiff(eachindex(ring.factors), idx)
    slots(is) = reduce(vcat, (collect(ring.ranges[i]) for i in is); init = Int[])
    inner, outer = slots(idx), slots(rest)
    targets = _weyl_targets(ring, idx, target)
    T = _int_type_for(4 * _dimension_bound(gens, N))

    # A term has exponents (weight under the factors in `idx`, weight under the rest, degree).
    # Its total degree is kept separately.
    factors = [(vcat(w[inner], w[outer], d...), e, fermionic, m)
               for ((d, e, fermionic), ws) in _generator_weights(ring, gens, T) for (w, m) in ws]
    r = length(inner)
    n = r + length(outer) + K
    B = [maximum((div(N * abs(v[j]), e, RoundUp) for (v, e, _, _) in factors); init = 0) for j in 1:n]
    # exponents x with |xⱼ| ≤ Bⱼ are packed into one integer Σ xⱼ Rⱼ
    R = cumprod(vcat(big(1), 2 .* big.(B) .+ 1))
    I = _int_type_for(4 * R[end])
    levels = _expand_weights(factors[_elimination_order(first.(factors), r)], N,
                             I.(B), I.(R[1:n]), T, _target_box(first.(targets), r))

    # Extract the wanted multiplicities.  What is left is a character of the other factors.
    pack(x) = all(abs(x[j]) <= B[j] for j in 1:r) ? sum(I(x[j]) * I(R[j]) for j in 1:r; init = zero(I)) : nothing
    signs = Dict{I, BigInt}()
    for (x, s) in targets
        k = pack(x)
        k === nothing || (signs[k] = get(signs, k, big(0)) + s)
    end
    G = isempty(rest) ? nothing : _combine_algebras(ring.factors[rest])
    outer_ring = G === nothing ? nothing : _rep_ring(G, ring.denominator, ring.symbols)
    period, half = I(R[r + 1]), I(div(R[r + 1] - 1, 2))
    tails = Dict{_Exponent{K}, Dict{Vector{Int}, BigInt}}()
    for level in levels, (key, c) in level
        q, low = fldmod(key + half, period)
        s = get(signs, low - half, nothing)
        s === nothing && continue
        y = Vector{Int}(undef, n - r)
        for j in 1:(n - r)
            b = B[r + j]
            q, x = fldmod(q + b, I(2b + 1))
            y[j] = Int(x) - b
        end
        d = ntuple(i -> y[n - r - K + i], K)
        X = get!(() -> Dict{Vector{Int}, BigInt}(), tails, d)
        w = y[1:(n - r - K)]
        X[w] = get(X, w, big(0)) + s * c
    end
    coeffs = Dict{_Exponent{K}, Any}()
    for (d, X) in tails
        if G === nothing
            coeffs[d] = X[Int[]]
        else
            # Racah–Speiser: a character times the trivial representation
            one_ = Dict(zeros(Int, outer_ring.n) => big(1))
            x = _add_product!(Dict{Vector{Int}, BigInt}(), outer_ring, one_, 1, collect(keys(X)), collect(values(X)))
            coeffs[d] = _decode(outer_ring, x)
        end
    end
    return _graded_series(coeffs, N, gens.gradings, gens.degree_weights, G)
end

_target_box(ts, r::Int) = [(minimum(t[j] for t in ts), maximum(t[j] for t in ts)) for j in 1:r]

"""
    _expand_weights(factors, N, B, R, T, box) -> Vector{Dict}

Expand `∏ (1 - x^v s^e)^{-m}` (or `(1 + x^v s^e)^m` for a fermion) over the `factors`
`(v, e, fermionic, m)` up to `s^N`, with the exponents packed in base `R`.  Element `k + 1`
of the result holds the coefficient of `s^k`.  Terms whose first `length(box)`
exponents can no longer end up inside `box` are dropped along the way.
"""
function _expand_weights(factors, N::Int, B::Vector{I}, R::Vector{I}, ::Type{T}, box) where {I, T}
    levels = [Dict{I, T}() for _ in 0:N]
    levels[1][zero(I)] = one(T)
    offset = sum(B .* R)
    for (i, (v, e, fermionic, m)) in enumerate(factors)
        step = sum(I.(v) .* R)
        if !fermionic && m <= 2
            # multiply by the geometric series, m times
            for _ in 1:m, k in e:N
                _add_shifted!(levels[k + 1], levels[k - e + 1], step, one(T))
            end
        else
            c = [T(fermionic ? binomial(big(m), k) : binomial(big(m) + k - 1, k)) for k in 1:div(N, e)]
            for k in N:-1:e, l in 1:div(k, e)      # sources of lower degree are still unmodified
                iszero(c[l]) || _add_shifted!(levels[k + 1], levels[k - l * e + 1], l * step, c[l])
            end
        end
        # a term of degree k can still move by at most (N - k)·v/e in each direction
        up = [maximum((w[j] // f for (w, f, _, _) in @view factors[(i + 1):end]); init = 0 // 1) for j in eachindex(box)]
        dn = [minimum((w[j] // f for (w, f, _, _) in @view factors[(i + 1):end]); init = 0 // 1) for j in eachindex(box)]
        for k in 0:N
            lo = [I(clamp(box[j][1] - floor(Int, (N - k) * up[j]), -B[j], B[j] + 1) + B[j]) for j in eachindex(box)]
            hi = [I(clamp(box[j][2] - ceil(Int, (N - k) * dn[j]), -B[j] - 1, B[j]) + B[j]) for j in eachindex(box)]
            all(j -> lo[j] <= 0 && hi[j] >= 2 * B[j], eachindex(box)) && continue
            filter!(p -> _in_box(p.first + offset, lo, hi, B), levels[k + 1])
        end
    end
    return levels
end

function _add_shifted!(out::Dict{I, T}, src::Dict{I, T}, step::I, c::T) where {I, T}
    for (x, a) in src
        y = x + step
        out[y] = get(out, y, zero(T)) + c * a
    end
    return out
end

@inline function _in_box(key::I, lo::Vector{I}, hi::Vector{I}, B::Vector{I}) where {I}
    @inbounds for j in eachindex(lo)
        key, x = divrem(key, 2 * B[j] + 1)
        lo[j] <= x <= hi[j] || return false
    end
    return true
end

# ---------------------------------------------------------------------------
# Plethystic logarithm
# ---------------------------------------------------------------------------

"""
    plethystic_log(s::GradedSeries) -> GradedSeries

The inverse of the (bosonic) plethystic exponential: `Σₖ μ(k)/k · ψᵏ log s(tᵏ)`, with `μ`
the Möbius function and `ψᵏ` the Adams operations, which are trivial on integer
coefficients.  The only term of `s` of total degree 0 must be the constant 1.  The
coefficients of the result are integers or virtual representations.

For the Hilbert series of a ring of invariants, the positive terms of lowest degree
are the generators, and the first negative terms are relations between them:

```julia
plethystic_log(hilbert_series([adjoint_irrep(SU(4)) => 1]; up_to = 8))    # t^2 + t^3 + t^4 + O(t^9)
```

!!! warning
    Only the terms up to the first relations have this meaning.  Beyond them,
    generators, relations and higher syzygies contribute with alternating signs to the
    same coefficients, and cannot be read off one at a time.  Even at low degree, a
    generator and a relation of the same degree cancel.

The logarithm treats every generator as a boson.  Since `1 + t = PE[t - t²]`, a fermionic
generator `V t` shows up as `V t - ψ²(V) t²`.
"""
function plethystic_log(s::GradedSeries{K}) where {K}
    w = s.degree_weights
    origin = ntuple(_ -> 0, K)
    low = filter(p -> _total_degree(w, p.first) == 0, s.coefficients)
    low == Dict(origin => _one_coefficient(s.algebra)) ||
        error("The plethystic logarithm needs a series that starts with 1 (its only term of total degree 0)")
    # integer coefficients are multiples of the empty weight
    ring = s.algebra === nothing ? nothing :
        _RepRing(s.algebra, reduce(vcat, (_u1_irreps(X) for X in values(s.coefficients))))
    X = Dict{Vector{Int}, BigInt}
    enc(c::Integer) = X(Int[] => big(c))
    enc(c) = X(_encode(ring, _factor_irreps(R)) => big(m) for (R, m) in c.components if !iszero(m))
    weights(x) = ring === nothing ? (collect(keys(x)), collect(values(x))) : _weights(ring, x)
    ring_ = ring === nothing ? _RepRing(ProductAlgebra(U1()), Any[], UnitRange{Int}[], Tuple{UnitRange{Int}, AlgebraData}[],
                                        0, 1, Symbol[]) : ring
    one_ = X(zeros(Int, ring_.n) => big(1))
    f = [Dict{_Exponent{K}, X}() for _ in 0:s.bound]
    for (d, c) in s.coefficients
        f[_total_degree(w, d) + 1][d] = enc(c)
    end
    # With D = Σ wᵢ tᵢ∂ᵢ and A = D log s:  D s = A s,  and  A_d = Σ_{k | d} |d/k| ψᵏ(g_{d/k})
    # for the plethystic logarithm g.  Both relations are solved degree by degree.
    A = [Dict{_Exponent{K}, Tuple{Vector{Vector{Int}}, Vector{BigInt}}}() for _ in 0:s.bound]
    g = Dict{_Exponent{K}, X}()
    gw = Dict{_Exponent{K}, Tuple{Vector{Vector{Int}}, Vector{BigInt}}}()     # weights of g
    for n in 1:s.bound
        acc = Dict{_Exponent{K}, X}(d => X(v => n * c for (v, c) in x) for (d, x) in f[n + 1])
        for e in 1:(n - 1), (d1, (W, M)) in A[e + 1], (d2, x) in f[n - e + 1]
            _add_product!(get!(() -> X(), acc, d1 .+ d2), ring_, x, -1, W, M)
        end
        for (d, x) in acc
            filter!(p -> !iszero(p.second), x)
            isempty(x) || (A[n + 1][d] = weights(x))
        end
        for k in 2:n, (d, (W, M)) in gw
            _total_degree(w, d) * k == n || continue
            _add_product!(get!(() -> X(), acc, k .* d), ring_, one_, -div(n, k), W, M; scale = k)
        end
        for (d, x) in acc
            y = _divide_exactly(x, n)
            isempty(y) && continue
            g[d] = y
            gw[d] = weights(y)
        end
    end
    coeffs = Dict{_Exponent{K}, Any}(d => ring === nothing ? x[Int[]] : _decode(ring, x) for (d, x) in g)
    return _like(s, coeffs)
end

# ---------------------------------------------------------------------------
# Rational functions
# ---------------------------------------------------------------------------

"""
    RationalHilbertSeries{K}

A Hilbert series written as `N(t) / ∏ᵢ (1 - t^{dᵢ})`, as found by
[`rational_hilbert_series`](@ref).

- `numerator(h)`: the coefficients of `N`, as a vector `[N₀, N₁, …]` for one grading
  variable, and as a dictionary from exponents to coefficients for several;
- `denominator(h)`: the sorted list of the `dᵢ` (integers, or tuples for several variables);
- [`verified_to`](@ref)`(h)`: the degree up to which the expansion was compared.
"""
struct RationalHilbertSeries{K}
    numerator::Dict{_Exponent{K}, BigInt}
    denominator::Vector{_Exponent{K}}
    verified_to::Int
    gradings::NTuple{K, Symbol}
    degree_weights::NTuple{K, Int}
end

_narrow_values(v) = all(c -> typemin(Int) <= c <= typemax(Int), v) ? Int : BigInt

function Base.numerator(h::RationalHilbertSeries)
    S = _narrow_values(values(h.numerator))
    return Dict{keytype(h.numerator), S}(h.numerator)
end
function Base.numerator(h::RationalHilbertSeries{1})
    S = _narrow_values(values(h.numerator))
    p = maximum(d[1] for d in keys(h.numerator); init = 0)
    return S[get(h.numerator, (n,), 0) for n in 0:p]
end
Base.denominator(h::RationalHilbertSeries) = copy(h.denominator)
Base.denominator(h::RationalHilbertSeries{1}) = [d[1] for d in h.denominator]

"""
    verified_to(h::RationalHilbertSeries)

The total degree up to which the expansion of `h` agrees with the truncated series it was
found from.  Beyond it, `h` is an extrapolation.
"""
verified_to(h::RationalHilbertSeries) = h.verified_to

Base.:(==)(a::RationalHilbertSeries{K}, b::RationalHilbertSeries{K}) where {K} =
    all(f -> getfield(a, f) == getfield(b, f), fieldnames(RationalHilbertSeries))
Base.hash(h::RationalHilbertSeries, u::UInt) =
    hash((:RationalHilbertSeries, h.numerator, h.denominator, h.verified_to, h.gradings, h.degree_weights), u)

function Base.show(io::IO, h::RationalHilbertSeries)
    num = _polynomial_string(_sorted_terms(h.numerator, h.degree_weights), h.gradings)
    isempty(h.denominator) && return print(io, num)
    fs = map(unique(h.denominator)) do d
        m = count(==(d), h.denominator)
        "(1 - " * _monomial_string(h.gradings, d) * ")" * (m == 1 ? "" : "^$m")
    end
    print(io, length(h.numerator) == 1 ? num : "($num)", " / ", length(fs) == 1 ? fs[1] : "(" * join(fs, " ") * ")")
end

# s · ∏ (1 - t^d), up to the truncation of s
function _times_denominator(s::GradedSeries{K}, ds) where {K}
    w = s.degree_weights
    P = Dict{_Exponent{K}, BigInt}(s.coefficients)
    for d in ds
        Q = copy(P)
        for (x, c) in P
            y = x .+ d
            _total_degree(w, y) <= s.bound && (Q[y] = get(Q, y, big(0)) - c)
        end
        P = filter!(p -> !iszero(p.second), Q)
    end
    return P
end

_polynomial_degree(P, w) = maximum((_total_degree(w, d) for d in keys(P)); init = 0)

# P / (1 - t^d), or nothing if it is not a polynomial
function _divide_binomial(P::Dict{_Exponent{K}, BigInt}, d::_Exponent{K}, w) where {K}
    top = _polynomial_degree(P, w)
    Q = Dict{_Exponent{K}, BigInt}()
    rem = copy(P)
    for (x, _) in _sorted_terms(P, w)
        while true                        # carry the remainder at x along x, x + d, x + 2d, …
            c = pop!(rem, x, big(0))
            iszero(c) && break
            y = x .+ d
            _total_degree(w, y) <= top || return nothing
            Q[x] = c
            rem[y] = get(rem, y, big(0)) + c
            x = y
            haskey(P, x) && break         # reached again later, with its own coefficient
        end
    end
    return Q
end

"""
    rational_hilbert_series(s::GradedSeries; denominator = :auto) -> RationalHilbertSeries

Write a truncated series with integer coefficients as a rational function
`N(t) / ∏ᵢ (1 - t^{dᵢ})`.  `denominator` lists the degrees `dᵢ` (integers, or tuples for
several grading variables).

With `:auto`, they are the degrees of the generators found by [`plethystic_log`](@ref),
except for factors that divide the numerator, which are cancelled.  The positive terms before the first
negative one are used; if that is not enough, positive terms of higher degree are added
one degree at a time.

The product of `s` with the denominator is accepted as a polynomial of degree `p` if it
vanishes in the `max(p, d₁, d₂, …)` degrees after `p`, and these are within the truncation.  (With a
factor missing from the denominator, the product would continue periodically.)  Otherwise
an error is raised; a larger `up_to` or another denominator is then needed.  The result is
a reconstruction, not a proof: it reproduces `s` up to [`verified_to`](@ref), but an
invariant whose degree lies beyond the truncation would go unnoticed.

```julia
s = hilbert_series([Irrep(SU(2), [4]) => 1]; up_to = 12)
h = rational_hilbert_series(s)             # 1 / ((1 - t^2) (1 - t^3))
numerator(h), denominator(h), verified_to(h)       # ([1], [2, 3], 12)
```
"""
function rational_hilbert_series(s::GradedSeries{K}; denominator = :auto) where {K}
    s.algebra === nothing ||
        error("rational_hilbert_series needs integer coefficients; use invariants(s) or hilbert_series with over = :all")
    w = s.degree_weights
    deg(d) = _total_degree(w, d)
    # truncation needed to accept P as the numerator: if a factor 1 - t^m were missing, with m
    # at most the degree of P, then P would go on with period m
    needed(P, ds) = (p = _polynomial_degree(P, w); p + max(p, maximum(deg, ds; init = 1)))
    accept(P, ds) = needed(P, ds) <= s.bound
    result(P, ds) = RationalHilbertSeries{K}(P, sort(ds, by = d -> (deg(d), d)), s.bound, s.gradings, w)
    if denominator !== :auto
        ds = _Exponent{K}[_exponent(d) for d in denominator]
        all(d -> deg(d) > 0, ds) || error("The factors 1 - t^d of the denominator need positive total degree")
        P = _times_denominator(s, ds)
        accept(P, ds) || error("The series times the denominator is not recognizably a polynomial: it has terms up to " *
                               "degree $(_polynomial_degree(P, w)), which takes a series up to degree $(needed(P, ds)) " *
                               "to confirm, and this one ends at $(s.bound). Increase up_to or use another denominator")
        return result(P, ds)
    end

    get(s.coefficients, ntuple(_ -> 0, K), 0) == 1 ||
        error("The series does not start with 1, so the denominator cannot be guessed. For covariants, give the " *
              "denominator of the invariants")
    pl = _sorted_terms(plethystic_log(s).coefficients, w)
    first_relation = minimum((deg(d) for (d, c) in pl if c < 0); init = s.bound + 1)
    positive = [(d, c) for (d, c) in pl if c > 0]
    later = unique!([deg(d) for (d, _) in positive if deg(d) >= first_relation])
    for cutoff in vcat(first_relation - 1, later)
        ds = reduce(vcat, (fill(d, c) for (d, c) in positive if deg(d) <= cutoff); init = _Exponent{K}[])
        P = _times_denominator(s, ds)
        for d in reverse(ds)
            Q = _divide_binomial(P, d, w)
            Q === nothing && continue
            P = Q
            deleteat!(ds, findfirst(==(d), ds))
        end
        accept(P, ds) && return result(P, ds)
    end
    error("No rational function was found from the series up to degree $(s.bound); increase up_to or give the denominator")
end

"""
    is_palindromic(p)

Whether the polynomial `p` reads the same in both directions, `p(t) = ± t^k p(1/t)` for some
`k`.  `p` is a vector of coefficients, or a dictionary from exponents to
coefficients, such as the `numerator` of a [`RationalHilbertSeries`](@ref).

By a theorem of Stanley, a graded Cohen–Macaulay domain, such as the ring of
invariants of a reductive group in a polynomial ring, is Gorenstein if and only if the
numerator of its Hilbert series has this property.  The sign `-1` occurs when the
numerator vanishes at `t = 1` to odd order, as in `(1 - t^5) / ((1 - t^2) (1 - t^3))`.
"""
function is_palindromic(p::AbstractDict{<:Tuple})
    q = filter(x -> !iszero(x.second), p)
    isempty(q) && return true
    k = reduce((a, b) -> min.(a, b), keys(q)) .+ reduce((a, b) -> max.(a, b), keys(q))
    return any(s -> all(get(q, k .- d, 0) == s * c for (d, c) in q), (1, -1))
end
is_palindromic(p::AbstractVector{<:Integer}) = is_palindromic(Dict((n,) => c for (n, c) in pairs(p)))
