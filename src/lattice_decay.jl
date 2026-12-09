"""
Strong-coupling vacua of Hamiltonian lattice gauge theories with Majorana
fermions, from the *lattice decay rule* of Dempsey et al.,
"Vacuum structure of gapped QCD₂ theories from the infinite Hamiltonian
lattice" (arXiv:2601.16262), Section 3.3.

Setting.  A gauge group `G = G₁ × ⋯ × G_k` with Majorana fermions in a real
representation `λ`.  Gauge-invariant lattice states carry an irrep `r_n` on
every link, with `r_{n+1} ⊂ r_n ⊗ R(λ)`, where the on-site representation
`R(λ)` is fixed by

    ∏_{w ∈ λ} (e^{w/2} + e^{-w/2}) = 2^{n₀(λ)} χ[R(λ)]²            (C.4)

(`n₀` = number of zero weights of `λ`).  At strong coupling the energy density
of the two-site translation-invariant state `{r₁, r₂}` is
`(g²/4)(C₂(r₁) + C₂(r₂))`.

Decay rule.  `{r₁, r₂}` decays to `{r₁', r₂'}` when

    r₂' ⊂ r₁ ⊗ R,   r₁' ⊂ r₂ ⊗ R,   r₂' ⊂ r₁' ⊗ R,
    C₂(r₁') ≤ C₂(r₁),   C₂(r₂') ≤ C₂(r₂).

The conjecture is that the endpoints of decay chains (the sink strongly
connected components of the decay graph) are in one-to-one correspondence with
the degenerate vacua of the continuum theory.  A component with several
states is the paper's `{r₁ ⊕ r₁', r₂}` notation.

Algorithm.  Two facts make the search finite and cheap:

1. A sink state is a *local minimum*: `r₂` has the smallest Casimir among the
   irreps of `r₁ ⊗ R`, and `r₁` the smallest among those of `r₂ ⊗ R` (otherwise
   changing a single link is already a decay to strictly lower energy).
2. Decays between states of equal energy are symmetric (if `R ≅ R̄`), so the
   sink components are the connected components, inside one box of fixed
   `(C₂(r₁), C₂(r₂))`, all of whose members are local minima.

Every test is phrased so that only tensor products `c ⊗ R` with
`C₂(c) ≤ min(C₂(r₁), C₂(r₂))` are needed, using
`c ⊂ r ⊗ R ⟺ r ⊂ c ⊗ R`.  The state space is symmetric under
`{r₁, r₂} ↔ {r₂, r₁}`, so it suffices to enumerate the side with the smaller
Casimir up to a cutoff; vacua whose *smaller* Casimir is at most the cutoff are
found exactly.  Completeness beyond the cutoff is not proven: increase the
cutoff until the list is stable (see [`lattice_decay_vacua`](@ref)).
"""

# ---------------------------------------------------------------------------
# Semisimple bookkeeping: an irrep of G₁×⋯×G_k is a tuple of Dynkin label vectors
# ---------------------------------------------------------------------------

const _MultiLabel = Vector{Vector{Int}}

struct _SemisimpleData
    algebras::Vector{LieAlgebra}
    ads::Vector{AlgebraData}
    coupling::Vector{Rational{Int}}    # relative weights g_i² of the factors' Casimirs
end

function _SemisimpleData(algs::Vector{LieAlgebra}, coupling)
    _SemisimpleData(algs, [algebra_data(g) for g in algs], Rational{Int}.(coupling))
end

# Kiwi's normalisation: C₂(λ) = (λ, λ + 2ρ)/2 (so C₂(adjoint) = h^∨)
@inline function _casimir_int(ad::AlgebraData, λ::AbstractVector{Int})
    (dot(λ, ad.G * λ) + 2 * dot(λ, ad.Gρ)) // (2 * ad.Gden)
end

function _casimir(S::_SemisimpleData, x::_MultiLabel)
    c = 0 // 1
    for i in eachindex(x)
        c += S.coupling[i] * _casimir_int(S.ads[i], x[i])
    end
    return c
end

"""
    _irreps_below(ad, cmax) -> Vector{Vector{Int}}

All Dynkin labels of the simple algebra with `C₂ ≤ cmax`.  The Casimir is
strictly increasing in every Dynkin label, so a breadth-first search that stops
at the cutoff finds all of them.
"""
function _irreps_below(ad::AlgebraData, cmax::Rational{Int})
    n = ad.n
    start = zeros(Int, n)
    out = [start]
    seen = Set{Vector{Int}}([start])
    k = 1
    while k <= length(out)
        λ = out[k]
        for i in 1:n
            μ = copy(λ); μ[i] += 1
            μ in seen && continue
            _casimir_int(ad, μ) <= cmax || continue
            push!(seen, μ); push!(out, μ)
        end
        k += 1
    end
    return out
end

function _multi_irreps_below(S::_SemisimpleData, cmax::Rational{Int})
    k = length(S.algebras)
    lists = Vector{Vector{Tuple{Vector{Int}, Rational{Int}}}}()
    for i in 1:k
        S.coupling[i] > 0 || throw(ArgumentError("couplings must be positive"))
        L = _irreps_below(S.ads[i], cmax / S.coupling[i])
        push!(lists, [(λ, S.coupling[i] * _casimir_int(S.ads[i], λ)) for λ in L])
    end
    out = _MultiLabel[]
    function rec(i, acc, c)
        if i > k
            push!(out, copy(acc))
            return
        end
        for (λ, cλ) in lists[i]
            c + cλ <= cmax || continue
            push!(acc, λ)
            rec(i + 1, acc, c + cλ)
            pop!(acc)
        end
    end
    rec(1, Vector{Int}[], 0 // 1)
    return out
end

# ---------------------------------------------------------------------------
# The on-site representation R(λ)
# ---------------------------------------------------------------------------

"""
    lattice_site_rep(λ::Irrep) -> (n0, R::Rep)
    lattice_site_rep(λ::AbstractVector{<:Irrep}) -> (n0, R::Vector{Pair{Vector{Irrep}, Int}})

The on-site representation `R(λ)` of the Hamiltonian lattice model with
Majorana fermions in the real representation `λ`, defined by

    ∏_{w ∈ λ} (e^{w/2} + e^{-w/2}) = 2^{n₀} χ[R(λ)]²,

together with the number `n₀` of zero weights of `λ`.  Equivalently,
`χ[R(λ)] = ∏_{w ∈ Φ⁺(λ)} (e^{w/2} + e^{-w/2})` with one weight from each `±w`
pair, i.e. `R(λ) = cosh_product(λ) / 2^{n₀}`; the full fermionic Hilbert space
on `N` sites is `2^{N n₀/2}` copies of `R(λ)^{⊠N}` (arXiv:2601.16262, App. C).

For a product group `G₁ × ⋯ × G_k` pass the factors of `λ = (λ₁, …, λ_k)` as a
vector of irreps; the result is a list of `[r₁, …, r_k] => multiplicity`.  The
product-group version expands the weight product explicitly and is meant for
small representations.

# Examples
```julia
lattice_site_rep(Irrep(SU(2), [4]))           # (1, [3])        R(5) = 4
lattice_site_rep(adjoint_irrep(SU(4)))        # (3, [1,1,1])    R(adj) = [11…1]
lattice_site_rep([Irrep(SU(2), [1]), Irrep(SU(2), [3])])   # (2,4) of su(2)⊕su(2)
```
"""
function lattice_site_rep(λ::Irrep)
    g = λ.algebra
    is_self_conjugate(λ) || throw(ArgumentError("$λ is not self-conjugate"))
    frobenius_schur_indicator(λ) == 1 ||
        throw(ArgumentError("$λ is pseudo-real; Majorana fermions need a real representation"))
    doms, mults = _dominant_character_cached(g, λ.dynkin_labels)
    i = findfirst(d -> all(==(0), d), doms)
    n0 = i === nothing ? 0 : mults[i]
    cp = cosh_product(λ)
    q = big(2)^n0
    T = valtype(cp.components)
    comps = Dict{Irrep, T}()
    for (r, m) in cp.components
        iszero(m % q) || error("cosh_product($λ) is not divisible by 2^$n0")
        comps[r] = T(div(m, q))
    end
    return n0, Rep(g, comps)
end

function lattice_site_rep(λs::AbstractVector{<:Irrep})
    length(λs) == 1 && begin
        n0, R = lattice_site_rep(λs[1])
        return n0, [[r] => Int(m) for (r, m) in R.components]
    end
    algs = [λ.algebra for λ in λs]
    ads = [algebra_data(g) for g in algs]
    # weights of the product representation (doubled, concatenated)
    chars = [_full_character(g, λ.dynkin_labels) for (g, λ) in zip(algs, λs)]
    W = Vector{Vector{Int}}()
    function rec(i, acc)
        if i > length(chars)
            push!(W, vcat(acc...))
            return
        end
        for (w, m) in zip(chars[i]...)
            for _ in 1:m
                push!(acc, w); rec(i + 1, acc); pop!(acc)
            end
        end
    end
    rec(1, Vector{Int}[])
    for (λ, w) in zip(λs, chars)
        is_self_conjugate(λ) || throw(ArgumentError("$λ is not self-conjugate"))
    end
    # the product is real iff the number of pseudo-real factors is even
    isodd(count(λ -> frobenius_schur_indicator(λ) == -1, λs)) &&
        throw(ArgumentError("the representation is pseudo-real"))
    n0 = count(w -> all(==(0), w), W)
    # one weight of each ±pair
    pos = Vector{Vector{Int}}()
    neg = Dict{Vector{Int}, Int}()
    for w in W
        all(==(0), w) && continue
        if get(neg, w, 0) > 0
            neg[w] -= 1
        else
            push!(pos, w)
            neg[-w] = get(neg, -w, 0) + 1
        end
    end
    length(pos) * 2 + n0 == length(W) || error("weights of λ do not pair up")
    prod = Dict{Vector{Int}, Int}(zeros(Int, length(W[1])) => 1)
    for w in pos
        new = Dict{Vector{Int}, Int}()
        for (x, c) in prod
            for s in (1, -1)
                y = x .+ s .* w
                new[y] = get(new, y, 0) + c
            end
        end
        prod = new
    end
    ch = Dict{Vector{Int}, Int}()
    for (x, c) in prod
        all(iseven, x) || error("χ[R(λ)] has non-integral weights")
        ch[div.(x, 2)] = c
    end
    # peel off irreducible characters, highest (w, ρ) first
    offs = cumsum([0; [ad.n for ad in ads]])
    split(x) = [x[offs[i]+1:offs[i+1]] for i in eachindex(ads)]
    level(x) = sum(dot(p, ad.Gρ) // ad.Gden for (p, ad) in zip(split(x), ads))
    out = Pair{Vector{Irrep}, Int}[]
    while !isempty(ch)
        filter!(p -> p.second != 0, ch)
        isempty(ch) && break
        top = argmax(x -> level(x), collect(keys(ch)))
        parts = split(top)
        all(p -> all(>=(0), p), parts) || error("peeling failed: highest weight not dominant")
        m = ch[top]
        m > 0 || error("peeling failed: negative multiplicity")
        push!(out, [Irrep(g, p) for (g, p) in zip(algs, parts)] => m)
        fc = [_full_character(g, p) for (g, p) in zip(algs, parts)]
        function sub(i, acc, mult)
            if i > length(fc)
                x = vcat(acc...)
                ch[x] = get(ch, x, 0) - m * mult
                return
            end
            for (w, mm) in zip(fc[i]...)
                push!(acc, w); sub(i + 1, acc, mult * mm); pop!(acc)
            end
        end
        sub(1, Vector{Int}[], 1)
    end
    return n0, out
end

# ---------------------------------------------------------------------------
# Decay-rule search
# ---------------------------------------------------------------------------

"""
    LatticeVacuum

A sink of the lattice decay rule: a set of strong-coupling states
`{r₁, r₂}` (odd-link irrep `r₁`, even-link irrep `r₂`) of equal energy that
decay into each other but into nothing else.

Fields
* `states`: the member states, as pairs `(r₁, r₂)` of `Vector{Irrep}` (one irrep
  per simple factor of the gauge group).
* `odd`, `even`: the distinct odd-link and even-link irreps, i.e. the paper's
  `{r₁ ⊕ r₁', r₂ ⊕ r₂'}` label.
* `casimirs`: `(C₂(r₁), C₂(r₂))` in Kiwi's normalisation `C₂(adj) = h^∨`.
* `congruency`: the congruency classes of the odd-link irrep(s), which label the
  flux-tube sector (the representation of the unbroken one-form symmetry is
  obtained by restricting this central character to `Z_λ(G)`).
"""
struct LatticeVacuum
    states::Vector{Tuple{Vector{Irrep}, Vector{Irrep}}}
    odd::Vector{Vector{Irrep}}
    even::Vector{Vector{Irrep}}
    casimirs::Tuple{Rational{Int}, Rational{Int}}
    congruency::Vector{Any}
end

function Base.show(io::IO, v::LatticeVacuum)
    lab(x) = length(x) == 1 ? string(dimension_label(x[1])) :
             "(" * join(string.(dimension_label.(x)), ",") * ")"
    side(xs) = join(lab.(xs), "⊕")
    print(io, "{", side(v.odd), ", ", side(v.even), "}")
end

# highest weights of the irreps in a ⊗ b for one simple factor (multiplicities
# dropped), expanding the character of the smaller of the two
function _factor_product(S::_SemisimpleData, i::Int, a::Vector{Int}, b::Vector{Int},
                         chars::Dict{Vector{Int}, Tuple{Vector{Vector{Int}}, Vector{Int}}})
    ad = S.ads[i]
    if _dimension(ad, a) > _dimension(ad, b)
        a, b = b, a
    end
    W, M = get!(chars, a) do
        # uncached: the global character cache would otherwise hold every irrep the
        # search touches (thousands of large ones)
        ad = S.ads[i]
        doms, mults = _dominant_character(ad, copy(a))
        Wf = Vector{Vector{Int}}(); Mf = Int[]
        for (μ, m) in zip(doms, mults)
            orb, _ = _orbit(ad, μ)
            append!(Wf, orb); append!(Mf, fill(m, length(orb)))
        end
        (Wf, Mf)
    end
    out = Dict{Vector{Int}, Int}()
    _klimyk!(out, ad, b .+ 1, 1, W, M)
    return [λ for (λ, m) in out if m != 0]
end

"""
Call `f(y)` for every irrep `y` of `x ⊗ R` (an irrep may be visited more than
once).  Nothing is cached between calls, so this is safe to run on several
threads and uses memory proportional to one product only.
"""
function _foreach_in_product(f, S::_SemisimpleData, R::Vector{_MultiLabel}, x::_MultiLabel)
    chars = [Dict{Vector{Int}, Tuple{Vector{Vector{Int}}, Vector{Int}}}() for _ in x]
    for Rc in R
        parts = [_factor_product(S, i, x[i], Rc[i], chars[i]) for i in eachindex(x)]
        for combo in Iterators.product(parts...)
            f(collect(combo))
        end
    end
end

function _threaded_map(f, xs::Vector)
    out = Vector{Any}(undef, length(xs))
    Threads.@threads for t in eachindex(xs)
        out[t] = f(xs[t])
    end
    return out
end

"""
    lattice_decay_vacua(R; casimir_cutoff, coupling=nothing, verbose=false)
        -> Vector{LatticeVacuum}

Strong-coupling states selected by the lattice decay rule of arXiv:2601.16262
for a lattice gauge theory with on-site representation `R` (see
[`lattice_site_rep`](@ref)).  `R` is either a `Rep` of a simple algebra, or (for
a product group) a vector of `Vector{Irrep} => multiplicity` pairs / of
`Vector{Irrep}` as returned by `lattice_site_rep`.  Multiplicities in `R` do not
matter.

All sinks whose smaller link Casimir `min(C₂(r₁), C₂(r₂))` is at most
`casimir_cutoff` are returned (Kiwi normalisation `C₂(adj) = h^∨`), sorted by
energy.  Vacua with a larger smaller-side Casimir are not searched for: to
gain confidence that the list is complete, rerun with a larger cutoff and check
that nothing new appears.  The default cutoff is the smallest Casimir among the
components of `R`, i.e. the energy density (in units of g²/4) of the state
`{1, R}`; this finds every sink whose energy is at most twice that of `{1, R}`,
which covers all examples in arXiv:2601.16262 (for `USp(8) + 42` the largest
smaller-side Casimir of a vacuum is 12, against a default cutoff of 63/2).

`coupling` gives the relative weights `gᵢ²` of the Casimirs of the simple
factors (all equal by default).

The conjectured vacuum count is `length(result)`; the flux-tube sector of each
vacuum is read off from `congruency`.
"""
function lattice_decay_vacua(R::Rep; kwargs...)
    comps = [[r] for (r, m) in R.components if m != 0]
    return lattice_decay_vacua(comps; kwargs...)
end

function lattice_decay_vacua(R::AbstractVector{<:Pair}; kwargs...)
    return lattice_decay_vacua([first(p) for p in R if last(p) != 0]; kwargs...)
end

function lattice_decay_vacua(R::AbstractVector{<:AbstractVector{<:Irrep}};
                             casimir_cutoff = nothing, coupling = nothing,
                             verbose::Bool = false)
    isempty(R) && throw(ArgumentError("R is empty"))
    algs = [r.algebra for r in R[1]]
    for Rc in R
        [r.algebra for r in Rc] == algs ||
            throw(ArgumentError("all components of R must be irreps of the same algebras"))
    end
    S = _SemisimpleData(algs, coupling === nothing ? ones(Int, length(algs)) : coupling)
    Rl = unique([[r.dynkin_labels for r in Rc] for Rc in R])
    # R must be self-conjugate for the decay relation to be symmetric
    Set([[conjugate(Irrep(g, λ)).dynkin_labels for (g, λ) in zip(algs, Rc)] for Rc in Rl]) == Set(Rl) ||
        throw(ArgumentError("R must be self-conjugate"))
    Cof(x) = _casimir(S, x)

    cmax = casimir_cutoff === nothing ? minimum(Cof, Rl) : Rational{Int}(rationalize(casimir_cutoff))
    small = _multi_irreps_below(S, cmax)
    sort!(small, by = Cof)
    Csmall = Cof.(small)
    index = Dict(x => t for (t, x) in enumerate(small))
    log(msg) = verbose && (println(msg); flush(stdout))
    log("lattice_decay_vacua: $(length(small)) irreps with C₂ ≤ $cmax, $(Threads.nthreads()) thread(s)")

    # Pass 1: for every small a, the smallest Casimir in a ⊗ R and the irreps attaining it.
    # A sink state (a, b) with C(a) ≤ C(b) must have b among them (otherwise changing one
    # even link is already a decay to lower energy).
    done = Threads.Atomic{Int}(0)
    tick() = (n = Threads.atomic_add!(done, 1) + 1;
              verbose && n % 500 == 0 && (println("    $n / $(length(small))"); flush(stdout)))
    pass1 = _threaded_map(small) do a
        tick()
        cmin = typemax(Int) // 1
        M = Set{_MultiLabel}()
        _foreach_in_product(S, Rl, a) do y
            c = Cof(y)
            if c < cmin
                cmin = c; empty!(M); push!(M, y)
            elseif c == cmin
                push!(M, y)
            end
        end
        (cmin, M)
    end
    minC = Rational{Int}[p[1] for p in pass1]
    Mset = Set{_MultiLabel}[p[2] for p in pass1]
    pass1 = nothing
    # the irreps that can occur as the larger-Casimir side of a candidate
    Q = Set{_MultiLabel}()
    for t in eachindex(small), b in Mset[t]
        Cof(b) >= Csmall[t] && push!(Q, b)
    end
    log("  pass 1 done: $(length(Q)) candidate partner irreps")

    # Pass 2: incidence  inc[y] = { small c : y ⊂ c ⊗ R }  for y ∈ Q.
    done[] = 0
    pass2 = _threaded_map(collect(eachindex(small))) do t
        tick()
        hits = Set{_MultiLabel}()
        _foreach_in_product(S, Rl, small[t]) do y
            y in Q && push!(hits, y)
        end
        hits
    end
    inc = Dict{_MultiLabel, Vector{Int}}(y => Int[] for y in Q)
    for t in eachindex(small), y in pass2[t]
        push!(inc[y], t)                     # indices increase, i.e. sorted by Casimir
    end
    pass2 = nothing
    log("  pass 2 done")

    # (x, y), C(x) ≤ C(y), x small, y ∈ Q is a local minimum iff y attains min C₂ in x ⊗ R
    # and no c with C(c) < C(x) has y ⊂ c ⊗ R (i.e. x attains min C₂ in y ⊗ R).
    islm(tx, y) = Cof(y) == minC[tx] && Csmall[first(inc[y])] == Csmall[tx]

    classes = Vector{Vector{Tuple{Int, _MultiLabel}}}()
    assigned = Set{Tuple{Int, _MultiLabel}}()
    for ta in eachindex(small)
        Ca = Csmall[ta]
        for b in Mset[ta]
            Cb = Cof(b)
            Cb >= Ca || continue
            (ta, b) in assigned && continue
            islm(ta, b) || continue
            # The equal-energy component of (a, b).  Equal-energy decays are symmetric, so
            # this is a strongly connected component; it is a sink iff all its members are
            # local minima.  Neighbours of a local minimum (x, y): (x2, y2) with
            # y2 ⊂ x ⊗ R of the same Casimir (so y2 ∈ M(x)), x2 ⊂ y ⊗ R and y2 ⊂ x2 ⊗ R.
            comp = [(ta, b)]
            push!(assigned, (ta, b))
            sink = true
            i = 1
            while i <= length(comp)
                tx, y = comp[i]
                i += 1
                if !islm(tx, y)
                    sink = false
                    continue
                end
                for y2 in Mset[tx], tx2 in inc[y]
                    Csmall[tx2] == Ca || continue
                    insorted(tx2, inc[y2]) || continue
                    (tx2, y2) in assigned && continue
                    push!(assigned, (tx2, y2))
                    push!(comp, (tx2, y2))
                end
            end
            sink && push!(classes, comp)
        end
    end
    log("  $(length(classes)) sink classes with C(r₁) ≤ C(r₂)")

    toirr(x) = [Irrep(g, λ) for (g, λ) in zip(algs, x)]
    allc = Vector{Vector{Tuple{_MultiLabel, _MultiLabel}}}()
    for comp in classes
        c = [(small[t], y) for (t, y) in comp]
        push!(allc, c)
        # mirror image {r₂, r₁}; when C(r₁) = C(r₂) it is found directly
        Csmall[comp[1][1]] < Cof(comp[1][2]) && push!(allc, [(q, p) for (p, q) in c])
    end
    vacua = LatticeVacuum[]
    for comp in allc
        sort!(comp)
        odd = unique(first.(comp)); even = unique(last.(comp))
        cong = unique([Tuple(congruency_class(r) for r in toirr(x)) for x in odd])
        push!(vacua, LatticeVacuum([(toirr(p), toirr(q)) for (p, q) in comp],
                                   toirr.(odd), toirr.(even), (Cof(comp[1][1]), Cof(comp[1][2])),
                                   collect(Any, cong)))
    end
    sort!(vacua, by = v -> (sum(v.casimirs), v.casimirs, [r.dynkin_labels for r in v.odd[1]]))
    return vacua
end

# ---------------------------------------------------------------------------
# Independent count: branching of the IR coset SO(dim λ)₁ / G_k
# ---------------------------------------------------------------------------

function _vmul(g::LieAlgebra, X::Dict{Vector{Int}, Int}, Y::Dict{Vector{Int}, Int})
    (isempty(X) || isempty(Y)) && return Dict{Vector{Int}, Int}()
    ad = algebra_data(g)
    absdim(Z) = sum(abs(c) * _dimension(ad, λ) for (λ, c) in Z; init = big(0))
    absdim(X) < absdim(Y) && ((X, Y) = (Y, X))
    W = Vector{Vector{Int}}(); M = Int[]
    for (λ, c) in Y                      # expand the character of the smaller side
        w, m = _full_character(g, λ)
        append!(W, w); append!(M, c .* m)
    end
    W, M = _merge_weights(W, M)
    return _virtual_times_character(ad, X, W, M)
end

function _ext_powers(r::Irrep, jmax::Int)
    out = [Dict{Vector{Int}, Int}(zeros(Int, length(r.dynkin_labels)) => 1)]
    for j in 1:jmax
        if j > dimension(r)
            push!(out, Dict{Vector{Int}, Int}())
        else
            A = antisymmetric_power(j, r)
            push!(out, Dict{Vector{Int}, Int}(x.dynkin_labels => Int(m) for (x, m) in A.components))
        end
    end
    return out
end

"""
    coset_branching(λ::Irrep; max_grade=nothing) -> (b, k)

Branching functions of the fermionic coset `SO(dim λ)₁ / G_k`, `k = I(λ)` (the
IR theory of `G` gauge theory with a massless Majorana fermion in the real
irrep `λ`).  Returns a dictionary `μ => [(2h, b), …]` over integrable weights
`μ` of `ĝ_k`: the vacuum + vector characters of `so(dim λ)₁` decompose as
`χ₁ + χ_v = Σ_μ Σ b q^{h} χ_μ` (grades relative to the vacuum, up to
`max_grade`), together with the level `k`.

When the coset is a TQFT (`c_IR = 0`) every branching function is a constant,
so each `μ` appears once, at `h = h_μ`, and the number of degenerate vacua is
`Σ b²` ([`coset_vacuum_count`](@ref)).

Method: by the Weyl–Kac formula, multiplying the numerator character
`q^{-c/24} ∏_{r≥1} ∏_{w∈λ}(1 + q^{r-1/2} e^w)` by the non-finite part of the
affine denominator, `∏_{n≥1} Λ_{-qⁿ}(adj)`, gives a series of virtual finite
`g`-modules whose coefficient of an integrable `μ` is exactly `b_μ(q)` (each
affine Weyl orbit meets the open fundamental alcove once).  All factors are
exterior powers, so the computation stays in finite-dimensional representation
theory.  The default `max_grade` is the largest conformal weight `h_μ ∈ ½ℤ` of
an integrable weight, which captures every branching coefficient of a TQFT.
"""
function coset_branching(λ::Irrep; max_grade = nothing)
    g = λ.algebra
    frobenius_schur_indicator(λ) == 1 || throw(ArgumentError("$λ is not a real representation"))
    ad = algebra_data(g)
    k = dynkin_index(λ)
    isinteger(k) || throw(ArgumentError("level I(λ) = $k is not an integer"))
    k = Int(k)
    hv = dual_coxeter_number(g)
    θ = adjoint_irrep(g).dynkin_labels
    Gθ = ad.G * θ
    integrable(μ) = dot(μ, Gθ) <= k * ad.Gden
    hμ(μ) = _casimir_int(ad, μ) / (k + hv)
    if max_grade === nothing
        # largest h_μ ∈ ½ℤ over integrable μ (BFS: (μ, θ) increases with every label)
        hmax = 0 // 1
        for μ in _irreps_below(ad, (k * (k + 2 * hv)) // 1)
            integrable(μ) || continue
            h = hμ(μ)
            denominator(2h) == 1 && h > hmax && (hmax = h)
        end
        Dmax = Int(2hmax)
    else
        Dmax = Int(floor(2 * max_grade))
    end
    Lλ = _ext_powers(λ, Dmax)
    La = _ext_powers(adjoint_irrep(g), Dmax ÷ 2)
    zero = zeros(Int, ad.n)
    P = [d == 0 ? Dict{Vector{Int}, Int}(zero => 1) : Dict{Vector{Int}, Int}() for d in 0:Dmax]
    for step in 1:Dmax                      # odd steps: fermion modes; even: affine denominator
        fermion = isodd(step)
        L = fermion ? Lλ : La
        Q = [Dict{Vector{Int}, Int}() for _ in 0:Dmax]
        for d in 0:Dmax, j in 0:(length(L) - 1)
            d + j * step <= Dmax || continue
            (isempty(P[d+1]) || isempty(L[j+1])) && continue
            s = !fermion && isodd(j) ? -1 : 1
            prod = j == 0 ? P[d+1] : _vmul(g, P[d+1], L[j+1])
            tgt = Q[d+j*step+1]
            for (μ, c) in prod
                tgt[μ] = get(tgt, μ, 0) + s * c
            end
        end
        foreach(q -> filter!(p -> p.second != 0, q), Q)
        P = Q
    end
    b = Dict{Vector{Int}, Vector{Tuple{Int, Int}}}()
    for d in 0:Dmax, (μ, c) in P[d+1]
        integrable(μ) && push!(get!(b, μ, Tuple{Int, Int}[]), (d, c))
    end
    return b, k
end

"""
    coset_vacuum_count(λ::Irrep) -> Int

Number of degenerate vacua of `G` gauge theory with a massless Majorana fermion
in the real irrep `λ`, from the branching of the IR coset `SO(dim λ)₁ / G_{I(λ)}`
(see [`coset_branching`](@ref)).  Throws if the coset is not a TQFT, detected
by a branching function that is not a single monomial at `q^{h_μ}`.
"""
function coset_vacuum_count(λ::Irrep)
    b, k = coset_branching(λ)
    ad = algebra_data(λ.algebra)
    hv = dual_coxeter_number(λ.algebra)
    n = 0
    for (μ, terms) in b
        h = _casimir_int(ad, μ) / (k + hv)
        (length(terms) == 1 && terms[1][1] == 2h && terms[1][2] > 0) ||
            error("coset is not a TQFT: branching function of $μ is $terms (expected b·q^$h)")
        n += terms[1][2]^2
    end
    return n
end
