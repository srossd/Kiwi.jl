# Real forms of semisimple Lie algebras: classification, maximal compact subalgebra,
# and the action of the conjugation on irreps.
#
# A real form g_ℝ of g_ℂ is given by its Cartan involution θ, an involution of g_ℂ commuting
# with the conjugation ω: Eᵢ ↦ −Fᵢ of the compact form (ω antilinear).  Then
#
#     g_ℂ = k ⊕ p  (θ = +1, −1),     g_ℝ = fixed points of σ = θω = k_c ⊕ i p_c,
#
# where k_c, p_c are the parts of k, p in the compact form.  LieKiwi stores θ as a Vogan
# diagram: an involution τ of the Dynkin diagram and a set of painted nodes fixed by τ, with
#
#     θ(Eᵢ) = sᵢ E_τ(i),   θ(Fᵢ) = sᵢ F_τ(i),   sᵢ = −1 for painted nodes, +1 for the others.
#
# So θ = τ·exp(iπ ad x), x the sum of the fundamental coweights of the painted nodes, and θ is
# inner iff τ = 1.  The matrices of θ and σ on irreps are in recoupling/real_forms.jl.

# The real forms of one simple algebra g, or g itself regarded as a real algebra, whose
# complexification is g ⊕ g with θ exchanging the two factors.
struct _SimpleForm
    algebra::LieAlgebra
    complex::Bool
    labels::Vector{String}                  # "su(3,1)", then other labels it is known by
    involution::Vector{Int}                 # Vogan diagram: τ, on the nodes of g, and painted nodes
    painted::Vector{Int}
    black::Vector{Int}                      # Satake diagram: painted nodes and arrows
    arrows::Vector{Tuple{Int, Int}}
end

_SimpleForm(g::LieAlgebra, labels::String...; complex = false, τ = 1:g.rank, painted = Int[], black = Int[],
            arrows = Tuple{Int, Int}[]) =
    _SimpleForm(g, complex, collect(labels), τ, painted, black, arrows)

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

As in LieKiwi's `Sp(2n)`, sp(2n,ℝ) has rank n and complexification sp(2n,ℂ), while in sp(p,q) the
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
    name = Symbol(join((_short_name(f.labels[1]) for (f, _) in parts), "×"))
    return RealForm{typeof(G)}(G, parts, name, τ, sort!(painted))
end

Base.:(==)(a::RealForm, b::RealForm) =
    a.algebra == b.algebra && a.involution == b.involution && a.painted == b.painted
Base.hash(rf::RealForm, h::UInt) = hash((:RealForm, rf.algebra, rf.involution, rf.painted), h)
Base.show(io::IO, rf::RealForm) = join(io, (f.labels[1] for (f, _) in rf.parts), " × ")

function RealForm(G::AbstractLieAlgebra, name::Union{Symbol, AbstractString})
    key = _name_key(name)
    forms = _all_real_forms(G; sostar8 = true)
    i = findfirst(parts -> key in _name_keys(G, parts), forms)
    i === nothing || return RealForm(G, forms[i])
    names = join(unique(":$(RealForm(G, parts).name)" for parts in forms), ", ")
    throw(ArgumentError("no real form $name of $G (available: $names)"))
end

LinearAlgebra.cross(a::RealForm, b::RealForm) =
    RealForm(ProductAlgebra(a.algebra, b.algebra),
             vcat(a.parts, [f => idx .+ length(_as_product(a.algebra).factors) for (f, idx) in b.parts]))

# "su(3,1)" → "su31", "so(10,2)" → "so10_2", "su*(4)" → "sustar4", "E7(-5)" → "E7_m5"
function _short_name(label)
    s = replace(label, "*" => "star", "-" => "m")
    s = replace(s, r"(?<=\d\d),(?=\d)|(?<=\d),(?=\d\d)|(?<=^[EFG]\d)\((?=m?\d)" => "_")
    return replace(s, r"[(),]" => "")
end

# names are compared as lists of words and numbers: "su(2,2)" and :su2_2 are su, 2, 2
function _name_key(name)
    s = replace(lowercase(String(name)), "star" => "*", "-" => "m", "ℝ" => "r", "ℂ" => "c")
    return join((m.match for m in eachmatch(r"[a-z]+|\*|\d+", s)), " ")
end

const _SO4_LABELS = Dict(["su(2)", "su(2)"] => ["so(4)"], ["sl(2,R)", "sl(2,R)"] => ["so(2,2)"],
                         ["su(2)", "sl(2,R)"] => ["so*(4)"], ["sl(2,R)", "su(2)"] => ["so*(4)"],
                         ["sl(2,C)"] => ["so(3,1)", "so(1,3)"])

function _name_keys(G::AbstractLieAlgebra, parts)
    spellings = [[f.labels; _short_name.(f.labels)] for (f, _) in parts]
    labels = vec([join(t, " ") for t in Iterators.product(spellings...)])
    if G isa ProductAlgebra && G.factors == (SU(2), SU(2))
        so4 = _SO4_LABELS[[f.labels[1] for (f, _) in parts]]
        append!(labels, so4, _short_name.(so4))
    end
    all(((f, _),) -> !f.complex && length(f.black) == f.algebra.rank, parts) && push!(labels, "compact")
    return _name_key.(labels)
end

# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------

_standard_label(g::LieAlgebra) =
    g.series == :A ? "su($(g.rank + 1))" : g.series == :B ? "so($(2g.rank + 1))" :
    g.series == :C ? "sp($(2g.rank))" : g.series == :D ? "so($(2g.rank))" : "$(g.series)$(g.rank)"

_compact_form(g::LieAlgebra) = _SimpleForm(g, _standard_label(g); black = 1:g.rank)

function _complex_form(g::LieAlgebra)
    s = replace(_standard_label(g), "su" => "sl", ")" => "")
    label = '(' in s ? "$s,C)" : "$s(C)"
    return _SimpleForm(g, label; complex = true, arrows = [(i, g.rank + i) for i in 1:g.rank])
end

# The non-compact forms.  The painted node of the Vogan diagram and the Satake diagram are those of
# the standard tables (Helgason; Knapp, Lie Groups Beyond an Introduction, App. C; Onishchik and
# Vinberg), in LieKiwi's numbering of the nodes.  The tests check them against each other.
function _noncompact_forms(g::LieAlgebra; sostar8::Bool = false)
    n = g.rank
    out = _SimpleForm[]
    add!(labels...; kw...) = push!(out, _SimpleForm(g, labels...; kw...))
    if g.series == :A && n == 1                       # su(1,1) ≅ sl(2,ℝ)
        add!("sl(2,R)", "su(1,1)", "sp(2,R)"; painted = [1])
    elseif g.series == :A
        N = n + 1
        for q in 1:div(N, 2)
            p = N - q
            add!("su($p,$q)", "su($q,$p)"; painted = [p], black = (q + 1):(p - 1),
                 arrows = [(i, N - i) for i in 1:q if i < N - i])
        end
        add!("sl($N,R)"; τ = n:-1:1, painted = iseven(N) ? [div(N, 2)] : Int[])
        iseven(N) && add!("su*($N)"; τ = n:-1:1, black = 1:2:n)
    elseif g.series == :B
        for q in 1:n
            p = 2n + 1 - q
            add!("so($p,$q)", "so($q,$p)"; painted = [div(iseven(q) ? q : p, 2)], black = (q + 1):n)
        end
    elseif g.series == :C
        for q in 1:div(n, 2)
            add!("sp($(n - q),$q)", "sp($q,$(n - q))"; painted = [q], black = [1:2:(2q - 1); (2q + 1):n])
        end
        add!("sp($(2n),R)"; painted = [n])
    elseif g.series == :D
        spinors = [(n - 1, n)]
        for q in 1:n
            p = 2n - q
            add!("so($p,$q)", "so($q,$p)"; τ = isodd(q) ? [1:(n - 2); n; n - 1] : 1:n,
                 painted = q == 1 ? Int[] : [div(q, 2)], black = q <= n - 2 ? ((q + 1):n) : Int[],
                 arrows = q == n - 1 ? spinors : [])
        end
        # so*(8) ≅ so(6,2) by triality
        (n != 4 || sostar8) &&
            add!("so*($(2n))"; painted = [n], black = 1:2:(n - 1 - isodd(n)), arrows = isodd(n) ? spinors : [])
    elseif g.series == :E && n == 6
        flip = [5, 4, 3, 2, 1, 6]
        add!("E6(6)"; τ = flip, painted = [6])
        add!("E6(2)"; painted = [6], arrows = [(1, 5), (2, 4)])
        add!("E6(-14)"; painted = [1], black = 2:4, arrows = [(1, 5)])
        add!("E6(-26)"; τ = flip, black = [2, 3, 4, 6])
    elseif g.series == :E && n == 7
        add!("E7(7)"; painted = [7])
        add!("E7(-5)"; painted = [1], black = [4, 6, 7])
        add!("E7(-25)"; painted = [6], black = [2, 3, 4, 7])
    elseif g.series == :E
        add!("E8(8)"; painted = [1])
        add!("E8(-24)"; painted = [7], black = [2, 3, 4, 8])
    elseif g.series == :F
        add!("F4(4)"; painted = [1])
        add!("F4(-20)"; painted = [4], black = 1:3)
    else
        add!("G2(2)"; painted = [findfirst(==(2), _marks(g))])
    end
    return out
end

# all choices of a real form for each simple factor, or of a pair of equal factors to be exchanged
function _all_real_forms(G::AbstractLieAlgebra; kw...)
    fs = _as_product(G).factors
    all(f -> f isa LieAlgebra, fs) ||
        throw(ArgumentError("real forms are defined for semisimple algebras, not $G"))
    lists = Dict(f => [_compact_form(f); _noncompact_forms(f; kw...)] for f in fs)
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
    forms = unique(parts -> sort([f.labels[1] for (f, _) in parts]), _all_real_forms(g))
    return [RealForm(g, parts) for parts in forms]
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

The real rank of `rf`: the dimension of a maximal abelian subalgebra of p.  It is the number of
white nodes of the [`satake_diagram`](@ref), with two nodes joined by an arrow counted once.
"""
function real_rank(rf::RealForm)
    painted, arrows = satake_diagram(rf)
    return lie_rank(rf.algebra) - length(painted) - length(arrows)
end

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

# the irrep [1, 0, …, 0]
_defining_irrep(g::LieAlgebra) = Irrep(g, [Int(i == 1) for i in 1:g.rank])

# the vector of so(p) as a representation of so(p), of su(2) or su(2) ⊕ su(2) for p = 3 or 4
_so_vector(p::Int) = p == 3 ? Irrep(SU(2), [2]) : p == 4 ? ProductIrrep(SU(2) × SU(2), [1], [1]) :
    _defining_irrep(SO(p))

function _k_embedding(f::_SimpleForm)
    g, n = f.algebra, f.algebra.rank
    f.complex && return diagonal_embedding(ProductAlgebra(g, g))
    if f.involution == 1:n
        isempty(f.painted) && return identity_embedding(g)
        # θ is inner: delete the painted node, together with the lowest root if its mark is 1
        i = only(f.painted)
        return _marks(g)[i] == 1 ? levi_embedding(g, [i]) : regular_embedding(g, [i])
    elseif g.series == :A                             # su*(N) ⊃ sp(N) and sl(N,ℝ) ⊃ so(N)
        N = n + 1
        V = isempty(f.painted) && iseven(N) ? _defining_irrep(Sp(N)) : _so_vector(N)
        return embedding_from_rep(V; kind = :SU)
    elseif g.series == :D                             # so(p,q) ⊃ so(p) ⊕ so(q), p and q odd
        q = isempty(f.painted) ? 1 : 2 * only(f.painted) + 1
        V = _so_vector(2n - q)
        q == 1 && return embedding_from_rep(Rep(V) + Rep(_trivial_factor(V.algebra)); kind = :SO)
        W = _so_vector(q)
        return embedding_from_rep(V ⊠ _trivial_factor(W.algebra) + _trivial_factor(V.algebra) ⊠ W; kind = :SO)
    else                                              # E₆₍₋₂₆₎ ⊃ f₄ and E₆₍₆₎ ⊃ sp(8)
        return special_embedding(g, isempty(f.painted) ? F_series(4) : Sp(8))
    end
end

"""
    k_embedding(rf::RealForm) -> Embedding

The embedding of the complexified maximal compact subalgebra K of `rf` in `complexification(rf)`.
`decompose(R, k_embedding(rf))` gives the K-types of `R`.

```julia
e = k_embedding(RealForm(E_series(7), :E7_7))           # su(8)
decompose(Irrep(E_series(7), [0, 0, 0, 0, 0, 1, 0]), e)   # 28 ⊕ 28̄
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
    k = sum(ProductRep, _adjoint_pieces(H))
    p = _adjoint_branching(e) + (-1) * k
    e.target isa LieAlgebra || return (k = k, p = p)
    return (k = _to_simple_rep(e.target, k), p = _to_simple_rep(e.target, p))
end

# ---------------------------------------------------------------------------
# Conjugation of irreps
# ---------------------------------------------------------------------------

_check_irrep(rf::RealForm, R::AbstractIrrep) = R.algebra == rf.algebra ||
    throw(ArgumentError("$R is not an irrep of $(rf.algebra), the complexification of $rf"))

_factors(R::Irrep) = (R,)
_factors(R::ProductIrrep) = R.factors

# the irrep R∘θ: Dynkin labels permuted by τ
function _twist(rf::RealForm, R::AbstractIrrep)
    λ = flat_highest_weight(R)[rf.involution]
    G = rf.algebra
    G isa LieAlgebra && return Irrep(G, λ)
    return ProductIrrep(G, (λ[r] for r in _layout(G).ranges)...)
end

"""
    conjugate(rf::RealForm, R) -> irrep

The complex conjugate `V̄_R` of the irrep `R`, as a representation of the real form `rf`: the
irrep of `complexification(rf)` that restricts to it.  It is the dual `conjugate(R)` composed with
the Cartan involution, so it agrees with the dual if `rf` is compact or, more generally, if the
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
    # The pairing of ρ^∨ + x with λ: this coweight has pairing 1 with each simple root, and 2 with the
    # painted ones.
    n = zero(Rational{Int})
    for (r, range) in zip(_factors(R), _layout(rf.algebra).ranges)
        pairing = Rational{Int}[i in rf.painted ? 2 : 1 for i in range]
        # λ = Σ mᵢ αᵢ
        m = Rational{Int}.(algebra_data(r.algebra).α) \ Rational{Int}.(r.dynkin_labels)
        n += 2 * dot(m, pairing)
    end
    return iseven(Int(n)) ? 1 : -1
end
