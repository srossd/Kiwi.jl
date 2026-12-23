# Real forms of semisimple Lie algebras: classification, maximal compact subalgebra,
# and the action of the conjugation on irreps.
#
# A real form g_ℝ of g_ℂ is given by its Cartan involution θ, an involution of g_ℂ commuting
# with the conjugation ω: Eᵢ ↦ −Fᵢ of the compact form (ω antilinear).  Then
#
#     g_ℂ = k ⊕ p  (θ = +1, −1),     g_ℝ = fixed points of σ = θω = k_c ⊕ i p_c,
#
# where k_c, p_c are the parts of k, p in the compact form.  Kiwi stores θ as a Vogan
# diagram: an involution τ of the Dynkin diagram and a set of painted nodes fixed by τ, with
#
#     θ(Eᵢ) = sᵢ E_τ(i),   θ(Fᵢ) = sᵢ F_τ(i),   sᵢ = −1 for painted nodes, +1 for the others.
#
# So θ = τ·exp(iπ ad x), x the sum of the fundamental coweights of the painted nodes, and θ is inner
# iff τ = 1.  The matrices of θ and σ on irreps are in recoupling/real_forms.jl.

# The real forms of one simple algebra g, or g itself regarded as a real algebra, whose
# complexification is g ⊕ g with θ exchanging the two factors.
struct _SimpleForm
    algebra::LieAlgebra
    complex::Bool
    name::String
    label::String
    aliases::Vector{String}
    involution::Vector{Int}                 # τ, on the nodes of g
    painted::Vector{Int}
    real_rank::Int
    black::Vector{Int}                      # Satake diagram: painted nodes and arrows
    arrows::Vector{Tuple{Int, Int}}
end

"""
    RealForm(g, name)
    rf₁ × rf₂

A real form of the semisimple Lie algebra `g`, a [`LieAlgebra`](@ref) or a
[`ProductAlgebra`](@ref) without u(1) factors.  [`real_forms`](@ref) lists them.

The name is a `Symbol` or a `String` in one of these forms:

| real form | names |
|---|---|
| compact | `:compact`, or `:su4`, `:so7`, `:sp6`, `:E7`, … |
| su(p,q), so(p,q), sp(p,q) | `:su22` or `"su(2,2)"`; `:so10_2` or `"so(10,2)"` |
| sl(n,ℝ), sp(2n,ℝ) | `:sl4R` or `"sl(4,R)"`, `:sp6R` or `"sp(6,R)"` |
| su\\*(2n), so\\*(2n) | `:sustar4` or `"su*(4)"`, `:sostar10` or `"so*(10)"` |
| exceptional | `:E7_7` or `"E7(7)"`, `:E7_m5` or `"E7(-5)"`, … |
| g ⊕ g ⊃ g, a complex algebra regarded as real | `:sl2C` or `"sl(2,C)"`, `:so7C`, `:sp4C`, `:E7C`, … |
| products | `"su(2) × su(1,1)"`, or `×` of two real forms |

As in Kiwi's `Sp(2n)`, sp(2n,ℝ) has rank n and complexification sp(2n,ℂ), while in sp(p,q) the
numbers are quaternionic dimensions, p + q = n.  For so(4) = su(2) ⊕ su(2) the names `:so4`,
`:so31`, `:so22` and `:sostar4` are also accepted.

```julia
RealForm(SU(4), :su22)
RealForm(E_series(7), :E7_7)
RealForm(SU(2) × SU(2), :so31)          # sl(2,ℂ) as a real algebra
RealForm(SU(3), :su21) × RealForm(SU(2), :su2)
```
"""
struct RealForm{G <: AbstractLieAlgebra}
    algebra::G
    parts::Vector{Pair{_SimpleForm, Vector{Int}}}     # with the factors of `algebra` they live on
    name::Symbol
    involution::Vector{Int}                           # τ, on all nodes of `algebra`
    painted::Vector{Int}
end

function RealForm(G::AbstractLieAlgebra, parts::Vector{Pair{_SimpleForm, Vector{Int}}})
    lay = _layout(G)
    τ = collect(1:lay.n)
    painted = Int[]
    for (f, idx) in parts
        r = [lay.ranges[i] for i in idx]
        if f.complex
            τ[r[1]], τ[r[2]] = r[2], r[1]
        else
            τ[r[1]] = r[1][f.involution]
            append!(painted, r[1][f.painted])
        end
    end
    return RealForm{typeof(G)}(G, parts, Symbol(join((f.name for (f, _) in parts), "×")), τ, sort!(painted))
end

Base.:(==)(a::RealForm, b::RealForm) =
    a.algebra == b.algebra && a.involution == b.involution && a.painted == b.painted
Base.hash(rf::RealForm, h::UInt) = hash((:RealForm, rf.algebra, rf.involution, rf.painted), h)
Base.show(io::IO, rf::RealForm) = join(io, (f.label for (f, _) in rf.parts), " × ")

function RealForm(G::AbstractLieAlgebra, name::Union{Symbol, AbstractString})
    key = _name_key(name)
    all = _all_real_forms(G, _named_forms)
    for parts in all
        key in _names(G, parts) && return RealForm(G, parts)
    end
    names = join(unique(":" * string(RealForm(G, p).name) for p in all), ", ")
    throw(ArgumentError("no real form $name of $G (available: $names)"))
end

LinearAlgebra.cross(a::RealForm, b::RealForm) =
    RealForm(ProductAlgebra(a.algebra, b.algebra),
             vcat(a.parts, [f => idx .+ length(_as_product(a.algebra).factors) for (f, idx) in b.parts]))

# names are compared as lists of words and numbers: "su(2,2)" and :su2_2 are su, 2, 2
function _name_key(name)
    s = replace(lowercase(String(name)), "star" => "*", "-" => "m", "ℝ" => "r", "ℂ" => "c")
    return join((m.match for m in eachmatch(r"[a-z]+|\*|\d+", s)), " ")
end

function _names(G::AbstractLieAlgebra, parts)
    lists = [_name_key.([f.name; f.label; f.aliases]) for (f, _) in parts]
    out = Set(join(t, " ") for t in Iterators.product(lists...))
    if G isa ProductAlgebra && G.factors == (SU(2), SU(2))        # so(4)
        names = [f.name for (f, _) in parts]
        extra = names == ["sl2C"] ? ["so31", "so(3,1)", "so(1,3)", "so13"] :
                names == ["su2", "su2"] ? ["so4"] :
                names == ["sl2R", "sl2R"] ? ["so22", "so(2,2)"] : ["so*(4)"]
        union!(out, _name_key.(extra))
    end
    all(((f, _),) -> isempty(f.painted) && !f.complex && f.involution == 1:lie_rank(f.algebra), parts) &&
        push!(out, "compact")
    return out
end

# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------

function _simple_form(g::LieAlgebra, name, label, real_rank; τ = 1:g.rank, painted = Int[],
                      black = Int[], arrows = Tuple{Int, Int}[], aliases = String[])
    return _SimpleForm(g, false, name, label, aliases, collect(τ), collect(painted), real_rank,
                       sort!(collect(Int, black)), collect(Tuple{Int, Int}, arrows))
end

# the names of a form labelled by two numbers, in both orders
function _pq_names(s, p, q)
    short(x, y) = x < 10 && y < 10 ? "$s$x$y" : "$s$(x)_$y"
    return short(p, q), "$s($p,$q)", [short(q, p), "$s($q,$p)"]
end

_standard_name(g::LieAlgebra) =
    g.series == :A ? ("su", "sl", g.rank + 1) : g.series == :B ? ("so", "so", 2g.rank + 1) :
    g.series == :C ? ("sp", "sp", 2g.rank) : g.series == :D ? ("so", "so", 2g.rank) :
    (string(g.series), string(g.series), g.rank)

function _compact_form(g::LieAlgebra)
    s, _, N = _standard_name(g)
    label = g.series in (:A, :B, :C, :D) ? "$s($N)" : "$s$N"
    return _simple_form(g, "$s$N", label, 0; black = 1:g.rank)
end

function _complex_form(g::LieAlgebra)
    _, s, N = _standard_name(g)
    label = g.series in (:A, :B, :C, :D) ? "$s($N,C)" : "$s$N(C)"
    n = g.rank
    return _SimpleForm(g, true, "$s$(N)C", label, String[], collect(1:n), Int[], n, Int[],
                       [(i, n + i) for i in 1:n])
end

# The non-compact forms.  The painted node of the Vogan diagram and the Satake diagram are those of
# the standard tables (Helgason; Knapp, Lie Groups Beyond an Introduction, App. C; Onishchik and
# Vinberg), in Kiwi's numbering of the nodes.  The tests check them against each other.
function _noncompact_forms(g::LieAlgebra)
    n = g.rank
    out = _SimpleForm[]
    add!(args...; kw...) = push!(out, _simple_form(g, args...; kw...))
    if g.series == :A
        N = n + 1
        flip = n:-1:1
        for q in 1:div(N, 2)
            N == 2 && break                           # su(1,1) ≅ sl(2,ℝ)
            p = N - q
            name, label, aliases = _pq_names("su", p, q)
            add!(name, label, q; painted = [p], black = (q + 1):(p - 1),
                 arrows = [(i, N - i) for i in 1:q if i < N - i], aliases)
        end
        if N == 2
            add!("sl2R", "sl(2,R)", 1; painted = [1], aliases = ["su11", "su(1,1)", "sp(2,R)"])
        else
            add!("sl$(N)R", "sl($N,R)", n; τ = flip, painted = iseven(N) ? [div(N, 2)] : Int[])
            iseven(N) && add!("sustar$N", "su*($N)", div(N, 2) - 1; τ = flip, black = 1:2:n)
        end
    elseif g.series == :B
        N = 2n + 1
        for q in 1:n
            p = N - q
            name, label, aliases = _pq_names("so", p, q)
            add!(name, label, q; painted = [div(iseven(q) ? q : p, 2)], black = (q + 1):n, aliases)
        end
    elseif g.series == :C
        for q in 1:div(n, 2)
            name, label, aliases = _pq_names("sp", n - q, q)
            add!(name, label, q; painted = [q], black = [1:2:(2q - 1); (2q + 1):n], aliases)
        end
        add!("sp$(2n)R", "sp($(2n),R)", n; painted = [n])
    elseif g.series == :D
        swap = [1:(n - 2); n; n - 1]
        for q in 1:n
            name, label, aliases = _pq_names("so", 2n - q, q)
            add!(name, label, q; τ = isodd(q) ? swap : 1:n,
                 painted = q == 1 ? Int[] : [div(q, 2)],
                 black = q <= n - 2 ? ((q + 1):n) : Int[], arrows = q == n - 1 ? [(n - 1, n)] : [], aliases)
        end
        # so*(8) ≅ so(6,2) by triality
        n == 4 || push!(out, _sostar(g))
    elseif g.series == :E && n == 6
        flip = [5, 4, 3, 2, 1, 6]
        add!("E6_6", "E6(6)", 6; τ = flip, painted = [6])
        add!("E6_2", "E6(2)", 4; painted = [6], arrows = [(1, 5), (2, 4)])
        add!("E6_m14", "E6(-14)", 2; painted = [1], black = 2:4, arrows = [(1, 5)])
        add!("E6_m26", "E6(-26)", 2; τ = flip, black = [2, 3, 4, 6])
    elseif g.series == :E && n == 7
        add!("E7_7", "E7(7)", 7; painted = [7])
        add!("E7_m5", "E7(-5)", 4; painted = [1], black = [4, 6, 7])
        add!("E7_m25", "E7(-25)", 3; painted = [6], black = [2, 3, 4, 7])
    elseif g.series == :E
        add!("E8_8", "E8(8)", 8; painted = [1])
        add!("E8_m24", "E8(-24)", 4; painted = [7], black = [2, 3, 4, 8])
    elseif g.series == :F
        add!("F4_4", "F4(4)", 4; painted = [1])
        add!("F4_m20", "F4(-20)", 1; painted = [4], black = 1:3)
    else
        add!("G2_2", "G2(2)", 2; painted = [findfirst(==(2), _marks(g))])
    end
    return out
end

function _sostar(g::LieAlgebra)
    n = g.rank
    return _simple_form(g, "sostar$(2n)", "so*($(2n))", div(n, 2); painted = [n], black = 1:2:(n - 1 - isodd(n)),
                        arrows = isodd(n) ? [(n - 1, n)] : [])
end

_simple_real_forms(g::LieAlgebra) = [_compact_form(g); _noncompact_forms(g)]
_named_forms(g::LieAlgebra) = g.series == :D && g.rank == 4 ? [_simple_real_forms(g); _sostar(g)] :
    _simple_real_forms(g)

# all choices of a real form for each simple factor, or of a pair of equal factors to be exchanged
function _all_real_forms(G::AbstractLieAlgebra, forms)
    fs = _as_product(G).factors
    all(f -> f isa LieAlgebra, fs) || throw(ArgumentError("real forms are defined for semisimple algebras, not $G"))
    lists = Dict(f => forms(f) for f in fs)
    out = Vector{Pair{_SimpleForm, Vector{Int}}}[]
    function choose(parts, left)
        isempty(left) && return push!(out, parts)
        i, rest = left[1], left[2:end]
        for f in lists[fs[i]]
            choose([parts; f => [i]], rest)
        end
        for j in rest
            fs[j] == fs[i] && choose([parts; _complex_form(fs[i]) => [i, j]], filter(!=(j), rest))
        end
    end
    choose(Pair{_SimpleForm, Vector{Int}}[], collect(1:length(fs)))
    return out
end

"""
    real_forms(g) -> Vector{RealForm}

The real forms of the semisimple Lie algebra `g` up to isomorphism, the compact one first.

For a product these are the products of real forms of the factors, and those in which a pair of
equal factors is the complexification of a complex algebra regarded as a real one.

```julia
real_forms(SU(4))               # su(4), su(3,1), su(2,2), sl(4,R), su*(4)
real_forms(SU(2) × SU(2))       # so(4), su(2) × sl(2,R), so(2,2) and so(3,1) ≅ sl(2,C)
```
"""
function real_forms(g::AbstractLieAlgebra)
    all = _all_real_forms(g, _simple_real_forms)
    return [RealForm(g, parts) for parts in unique(ps -> sort([f.name for (f, _) in ps]), all)]
end

# ---------------------------------------------------------------------------
# Properties
# ---------------------------------------------------------------------------

"""
    complexification(rf::RealForm)

The complexification g_ℂ of `rf`, the algebra whose irreps are the finite-dimensional complex irreps
of `rf`.
"""
complexification(rf::RealForm) = rf.algebra

"""
    real_rank(rf::RealForm)

The real rank of `rf`: the dimension of a maximal abelian subalgebra of p.
"""
real_rank(rf::RealForm) = sum(f.real_rank for (f, _) in rf.parts)

"""
    is_compact(rf::RealForm)

Whether `rf` is the compact real form.
"""
is_compact(rf::RealForm) = real_rank(rf) == 0

"""
    is_split(rf::RealForm)

Whether `rf` is the split real form, such as sl(n,ℝ) or E₇₍₇₎: its real rank equals its rank.
"""
is_split(rf::RealForm) = real_rank(rf) == lie_rank(rf.algebra)

"""
    satake_diagram(rf::RealForm) -> (painted, arrows)

The Satake diagram of `rf`: the list of painted (black) nodes and the pairs of white nodes joined by
an arrow.  Nodes are numbered as in [`cartan_matrix`](@ref), and through the factors in order for a
product.

```julia
satake_diagram(RealForm(SU(5), :su41))         # (painted = [2, 3], arrows = [(1, 4)])
```
"""
function satake_diagram(rf::RealForm)
    ranges = _layout(rf.algebra).ranges
    painted, arrows = Int[], Tuple{Int, Int}[]
    for (f, idx) in rf.parts
        nodes = reduce(vcat, [ranges[i] for i in idx])
        append!(painted, nodes[f.black])
        append!(arrows, [(nodes[i], nodes[j]) for (i, j) in f.arrows])
    end
    return (painted = sort!(painted), arrows = sort!(arrows))
end

# ---------------------------------------------------------------------------
# Maximal compact subalgebra
# ---------------------------------------------------------------------------

# coefficients of the highest root in the simple roots
_marks(g::LieAlgebra) = algebra_data(g).pos_roots_simple[end]

# the vector of so(p) as a representation of so(p) (of su(2) for p = 3)
_so_vector(p::Int) = p == 3 ? Irrep(SU(2), [2]) : Irrep(SO(p), [Int(i == 1) for i in 1:div(p, 2)])

function _k_embedding(f::_SimpleForm)
    g, n = f.algebra, f.algebra.rank
    f.complex && return diagonal_embedding(ProductAlgebra(g, g))
    if f.involution == 1:n
        isempty(f.painted) && return identity_embedding(g)
        # θ is inner: delete the painted node, together with the lowest root if its mark is 1
        i = only(f.painted)
        return _marks(g)[i] == 1 ? levi_embedding(g, [i]) : regular_embedding(g, [i])
    elseif g.series == :A
        N = n + 1
        if isempty(f.painted) && iseven(N)                                 # su*(N) ⊃ sp(N)
            return embedding_from_rep(Irrep(Sp(N), [Int(i == 1) for i in 1:div(N, 2)]); kind = :SU)
        end                                                                 # sl(N,ℝ) ⊃ so(N)
        return embedding_from_rep(N == 4 ? ProductIrrep(SU(2) × SU(2), [1], [1]) : _so_vector(N); kind = :SU)
    elseif g.series == :D                                                  # so(p,q), p and q odd
        q = isempty(f.painted) ? 1 : 2 * only(f.painted) + 1
        V = _so_vector(2n - q)
        q == 1 && return embedding_from_rep(Rep(V) + Rep(_trivial_factor(V.algebra)); kind = :SO)
        W = _so_vector(q)
        return embedding_from_rep(ProductRep(V ⊠ _trivial_factor(W.algebra)) + _trivial_factor(V.algebra) ⊠ W;
                                  kind = :SO)
    else                                                                    # E₆₍₋₂₆₎ and E₆₍₆₎
        return special_embedding(g, isempty(f.painted) ? F_series(4) : Sp(8))
    end
end

"""
    k_embedding(rf::RealForm) -> Embedding

The embedding of the complexified maximal compact subalgebra K of `rf` in `complexification(rf)`.
`decompose(R, k_embedding(rf))` gives the K-types of `R`.

```julia
decompose(Irrep(E_series(7), [0, 0, 0, 0, 0, 1, 0]), k_embedding(RealForm(E_series(7), :E7_7)))   # 28 ⊕ 28̄
```
"""
function k_embedding(rf::RealForm)
    es = [_k_embedding(f) for (f, _) in rf.parts]
    order = reduce(vcat, [idx for (_, idx) in rf.parts])
    length(es) == 1 && issorted(order) && return only(es)
    e = product_embedding(es...)
    # from the factors in the order of the parts to those of the algebra
    ranges = _layout(rf.algebra).ranges
    P = similar(e.projection)
    P[:, reduce(vcat, [ranges[i] for i in order])] = e.projection
    return Embedding(rf.algebra, e.target, P; validate = false, name = e.name)
end

"""
    maximal_compact(rf::RealForm)

The maximal compact subalgebra K of `rf`, a [`LieAlgebra`](@ref) or a [`ProductAlgebra`](@ref),
with a [`U1`](@ref) factor for each Hermitian symmetric factor.
"""
maximal_compact(rf::RealForm) = target(k_embedding(rf))

"""
    cartan_decomposition(rf::RealForm) -> (k, p)

The Cartan decomposition of the adjoint representation as representations of K: `k` is the adjoint of
[`maximal_compact`](@ref)`(rf)` and `p` the isotropy representation.

```julia
cartan_decomposition(RealForm(E_series(8), :E8_8)).p      # the 128 of so(16)
```
"""
function cartan_decomposition(rf::RealForm)
    e = k_embedding(rf)
    H = _as_product(e.target)
    # work with ProductReps throughout
    total = ProductRep(H)
    for A in _adjoint_pieces(rf.algebra)
        X = decompose(rf.algebra isa ProductAlgebra ? A : only(A.factors), e)
        total = total + (X isa Rep ? _product_rep(H, Dict{ProductIrrep, BigInt}(ProductIrrep(r) => m for (r, m) in X.components)) : X)
    end
    k = foldl(+, _adjoint_pieces(H); init = ProductRep(H))
    p = _product_rep(H, Dict{ProductIrrep, BigInt}(R => m - k[R] for (R, m) in total.components))
    return e.target isa LieAlgebra ? (k = _to_simple_rep(e.target, k), p = _to_simple_rep(e.target, p)) :
        (k = k, p = p)
end

# ---------------------------------------------------------------------------
# Conjugation of irreps
# ---------------------------------------------------------------------------

_check_irrep(rf::RealForm, R::AbstractIrrep) = R.algebra == rf.algebra ||
    throw(ArgumentError("$R is not an irrep of $(rf.algebra), the complexification of $rf"))

_flat_labels(R::Irrep) = R.dynkin_labels
_flat_labels(R::ProductIrrep) = reduce(vcat, [r.dynkin_labels for r in R.factors])

# the irrep R∘θ: Dynkin labels permuted by τ
function _twist(rf::RealForm, R::AbstractIrrep)
    λ = _flat_labels(R)[rf.involution]
    G = rf.algebra
    G isa LieAlgebra && return Irrep(G, λ)
    return ProductIrrep(G, (λ[r] for r in _layout(G).ranges)...)
end

"""
    conjugate(rf::RealForm, R) -> irrep

The complex conjugate `V̄_R` of the irrep `R`, as a representation of the real form `rf`: the irrep of
`complexification(rf)` that restricts to it.  It is the dual `conjugate(R)` composed with the
Cartan involution, so it agrees with the dual if `rf` is compact or, more generally, if the
involution is inner (su(p,q), for example).  [`conjugation_map`](@ref) is the isomorphism.

```julia
so31 = RealForm(SU(2) × SU(2), :so31)
conjugate(so31, (SU(2) × SU(2))([1], [0]))             # ([0], [1]); the dual is ([1], [0])
```
"""
function conjugate(rf::RealForm, R::AbstractIrrep)
    _check_irrep(rf, R)
    return _twist(rf, conjugate(R))
end

"""
    reality_type(rf::RealForm, R) -> 1, -1 or 0

The type of the irrep `R` of the real form `rf`: real (`1`), quaternionic (`-1`) or complex (`0`,
`V̄_R ≇ V_R`).  For the compact form it is [`frobenius_schur_indicator`](@ref)`(R)`.  For so(p,q)
spinors it reproduces the table in (p − q) mod 8.

For `V̄_R ≅ V_R` the sign is `(−1)^⟨λ, 2ρ^∨ + 2x⟩`, with λ the highest weight and x the sum of the
fundamental coweights of the painted nodes of the Vogan diagram: `J²` of the antilinear map `J` of
[`real_structure`](@ref).
"""
function reality_type(rf::RealForm, R::AbstractIrrep)
    conjugate(rf, R) == R || return 0
    n = zero(Rational{Int})
    ranges = _layout(rf.algebra).ranges
    for (r, range) in zip(R isa ProductIrrep ? R.factors : (R,), ranges)
        ad = algebra_data(r.algebra)
        λ = r.dynkin_labels
        n += dot(reduce(+, ad.coroots), λ)
        # ⟨λ, ϖᵢ^∨⟩ is the coefficient of αᵢ in λ
        any(in(range), rf.painted) || continue
        m = Rational{Int}.(ad.α) \ Rational{Int}.(λ)
        n += 2 * sum(m[i - first(range) + 1] for i in rf.painted if i in range)
    end
    return iseven(Int(n)) ? 1 : -1
end
