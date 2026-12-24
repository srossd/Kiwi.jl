"""
Branching rules through projection matrices.

An [`Embedding`](@ref) of `H` into `G` is described by its projection matrix `P`,
which maps flattened weights of `G` (see [`flat_highest_weight`](@ref)) to
flattened weights of `H`.  [`decompose`](@ref) projects every weight of a
`G`-representation and then repeatedly removes the highest dominant weight
together with the character of its `H`-irrep.

Embeddings can be built
* by hand (`Embedding(G, H, P)`), including ones that mix factors;
* for regular subalgebras, from the extended Dynkin diagram
  ([`regular_embedding`](@ref), [`levi_embedding`](@ref));
* for special maximal subalgebras of the exceptional algebras, from published
  tables ([`special_embedding`](@ref));
* from a representation `H → su(N)`, `so(N)` or `sp(N)` ([`embedding_from_rep`](@ref)),
  which covers the special subalgebras of the classical algebras;
* as the principal su(2) ([`principal_embedding`](@ref)), diagonal subalgebras
  ([`diagonal_embedding`](@ref)), products and compositions of embeddings.

Projections are exact.  Rows for simple factors are evaluated in `Int` with
overflow checks, rows for u(1) factors in `Rational{Int}` (whose arithmetic is
overflow-checked) with an automatic fallback to `Rational{BigInt}`.
"""

"""
    Embedding(G, H, P; validate = true, name = "")

An embedding of `H` (the subalgebra, or *target*) into `G` (the *source*), given by
the projection matrix `P`: row `i` gives the `i`-th flattened coordinate of the
`H`-weight as a linear function of the flattened coordinates of the `G`-weight
(the factor weights concatenated in factor order: Dynkin labels for a simple
factor, the charge for a u(1)).  Entries are exact rationals.

`G` and `H` may be any of `LieAlgebra`, `U1` or `ProductAlgebra`.  Rows belonging to
simple factors of `H` must be integral and must not depend on the u(1) charges of
`G`.  With `validate = true` the adjoint representation of `G` is decomposed and
must contain the adjoint of every simple factor of `H` (and at least one singlet
per u(1) of `H`); a matrix that is not a projection usually fails here with a
negative multiplicity.
"""
struct Embedding{S<:AbstractLieAlgebra, T<:AbstractLieAlgebra}
    source::S
    target::T
    projection::Matrix{Rational{BigInt}}
    name::String
    # cached pieces of the projection
    ss_rows::Matrix{Int}                      # simple rows of H × simple columns of G
    u1_rows::Matrix{Rational{BigInt}}         # u(1) rows of H × all columns of G
    u1_rows_small::Union{Nothing, Matrix{Rational{Int}}}
end

function Embedding(G::AbstractLieAlgebra, H::AbstractLieAlgebra, P::AbstractMatrix;
                   validate::Bool = true, name::AbstractString = "")
    Gl, Hl = _layout(G), _layout(H)
    Pq = Matrix{Rational{BigInt}}(Rational{BigInt}.(P))
    size(Pq) == (Hl.n, Gl.n) ||
        error("Projection matrix must be $(Hl.n)×$(Gl.n) for $G ⊃ $H (got $(size(Pq, 1))×$(size(Pq, 2)))")
    for i in Hl.ss_slots
        for j in Gl.u1_slots
            iszero(Pq[i, j]) || error("Dynkin labels of $H cannot depend on the u(1) charges of $G (entry ($i, $j))")
        end
        for j in Gl.ss_slots
            isinteger(Pq[i, j]) || error("Rows of simple factors must be integral (entry ($i, $j) = $(Pq[i, j]))")
        end
    end
    ss_rows = Int[Int(Pq[i, j]) for i in Hl.ss_slots, j in Gl.ss_slots]
    u1_rows = Pq[Hl.u1_slots, :]
    small = all(x -> typemin(Int) <= numerator(x) <= typemax(Int) && denominator(x) <= typemax(Int), u1_rows) ?
        Matrix{Rational{Int}}(Rational{Int}.(u1_rows)) : nothing
    e = Embedding{typeof(G), typeof(H)}(G, H, Pq, String(name), ss_rows, u1_rows, small)
    validate && _validate(e)
    return e
end

source(e::Embedding) = e.source
target(e::Embedding) = e.target
projection_matrix(e::Embedding) = e.projection

function Base.show(io::IO, e::Embedding)
    print(io, "Embedding(", e.source, " ⊃ ", e.target)
    isempty(e.name) || print(io, ", ", e.name)
    print(io, ")")
end

# ---------------------------------------------------------------------------
# Projection of flattened weights
# ---------------------------------------------------------------------------

@inline function _checked_dot(row, w::AbstractVector, cols::Vector{Int})
    acc = 0
    @inbounds for (k, j) in enumerate(cols)
        a = row[k]
        a == 0 && continue
        acc = Base.Checked.checked_add(acc, Base.Checked.checked_mul(a, _to_int(w[j])))
    end
    return acc
end

function _u1_value(e::Embedding, i::Int, w::AbstractVector)
    if e.u1_rows_small !== nothing
        try
            acc = zero(Rational{Int})
            row = view(e.u1_rows_small, i, :)
            if eltype(w) <: Union{Integer, Rational}
                @inbounds for j in eachindex(row)
                    row[j] == 0 && continue
                    acc += row[j] * w[j]       # Rational{Int} arithmetic is overflow-checked
                end
                return acc
            end
        catch err
            err isa OverflowError || rethrow()
        end
    end
    acc = zero(promote_type(Rational{BigInt}, eltype(w)))
    row = view(e.u1_rows, i, :)
    for j in eachindex(row)
        iszero(row[j]) && continue
        acc += row[j] * w[j]
    end
    return acc
end

function _convert_charge(::Type{T}, x, u::U1) where {T}
    try
        return convert(T, x)
    catch err
        err isa Union{InexactError, OverflowError, MethodError} || rethrow()
        error("Projected charge $x does not fit in the charge type $T of $u; " *
              "use U1(...; charge_type = Rational{BigInt})")
    end
end

"""
    project(e::Embedding, w::AbstractVector)

Project the flattened `G`-weight `w` to a flattened `H`-weight.
"""
function project(e::Embedding, w::AbstractVector)
    Gl, Hl = _layout(e.source), _layout(e.target)
    S = flat_eltype(e.target)
    out = Vector{S}(undef, Hl.n)
    for (k, i) in enumerate(Hl.ss_slots)
        out[i] = _checked_dot(view(e.ss_rows, k, :), w, Gl.ss_slots)
    end
    for (k, i) in enumerate(Hl.u1_slots)
        f = Hl.factors[Hl.u1[k]]
        out[i] = _convert_charge(S, _convert_charge(charge_type(f), _u1_value(e, k, w), f), f)
    end
    return out
end

# ---------------------------------------------------------------------------
# decompose
# ---------------------------------------------------------------------------

_src_check(e::Embedding, R) = _as_product(R.algebra) == _as_product(e.source) ||
    error("$R is not a representation of $(e.source)")

"""
    decompose(R, e::Embedding; method = :auto)

Branching rule: decompose the representation `R` of `source(e)` (an `Irrep`,
`ProductIrrep`, `U1Irrep`, `Rep` or `ProductRep`) into irreps of `target(e)`.
The result is a [`Rep`](@ref) when the target is a simple `LieAlgebra` and a
[`ProductRep`](@ref) otherwise.

Two methods are available:

* `method = :projection` works for every embedding.  All weights of `R` are
  projected with the projection matrix; the dominant ones are grouped by their
  u(1) charges, and in each charge sector the highest dominant weight is removed
  together with the dominant character of its irrep until nothing is left.
* `method = :plethysm` needs the source to be su(N), so(N) or sp(N) (any
  embedding: regular, special, into products with u(1)s, …).  The restriction of
  the defining representation is read off the projection matrix, and the irrep is
  written as a Schur or Koike–Terada universal character of it (with spinor
  product formulas for the spin irreps and the so(2n) chirality split).  The cost
  depends only on characters of the subalgebra, so it is much faster than
  projection for large irreps of high-rank algebras, such as spinors of so(N).

`method = :auto` (default) picks one of the two with a cost estimate.

```julia
e = levi_embedding(SU(5), [3])           # su(5) ⊃ su(3) × su(2) × u(1)
decompose(Irrep(SU(5), [0, 0, 0, 1]), e)
```
"""
function decompose(R, e::Embedding; method::Symbol = :auto)
    _src_check(e, R)
    method in (:auto, :projection, :plethysm) ||
        error("Unknown method $method (use :auto, :projection or :plethysm)")
    X = if method === :projection
        _decompose(R, e; check = true)
    elseif method === :plethysm
        _is_classical(e.source) ||
            error("method = :plethysm needs su(N), so(N) or sp(N) as the source algebra, not $(e.source)")
        _decompose_plethysm(R, e)
    else
        _prefer_plethysm(R, e) ? _decompose_plethysm(R, e) : _decompose(R, e; check = true)
    end
    return e.target isa LieAlgebra ? _to_simple_rep(e.target, X) : X
end

function _decompose(R, e::Embedding; check::Bool = true)
    H = _as_product(e.target)
    Hl = _layout(H)
    W, M = flat_character(R)
    S = flat_eltype(H)
    sectors = Dict{Vector{S}, Dict{Vector{Int}, BigInt}}()
    for (w, m) in zip(W, M)
        p = project(e, w)
        all(j -> _to_int(p[j]) >= 0, Hl.ss_slots) || continue
        q = p[Hl.u1_slots]
        ss = Int[_to_int(p[j]) for j in Hl.ss_slots]
        D = get!(() -> Dict{Vector{Int}, BigInt}(), sectors, q)
        D[ss] = get(D, ss, big(0)) + m
    end
    d = try
        _peel(H, sectors; check = check)
    catch err
        err isa ErrorException && startswith(err.msg, "negative multiplicity") &&
            error("The projection matrix of $e is not a valid embedding: decomposing $R gave a $(err.msg)")
        rethrow()
    end
    X = _product_rep(H, Dict{ProductIrrep, BigInt}(d))
    dimension(X) == dimension(R) || error("Branching of $R through $e lost states (internal error)")
    return X
end

function _adjoint_pieces(G::AbstractLieAlgebra)
    P = _as_product(G)
    out = ProductIrrep[]
    triv = Any[_trivial_factor(f) for f in P.factors]
    for (i, f) in enumerate(P.factors)
        fs = copy(triv)
        fs[i] = f isa U1 ? U1Irrep(f, 0) : adjoint_irrep(f)
        push!(out, ProductIrrep(P, Tuple(fs)))
    end
    return out
end

# the adjoint of the source as a representation of the target
_adjoint_branching(e::Embedding) =
    sum(A -> _decompose(e.source isa ProductAlgebra ? A : A.factors[1], e; check = true), _adjoint_pieces(e.source))

function _validate(e::Embedding)
    G = _as_product(e.source)
    H = _as_product(e.target)
    total = _adjoint_branching(e)
    for A in _adjoint_pieces(H)
        is_trivial(A) && continue
        total[A] >= 1 || error("The adjoint of $G does not contain the adjoint $A of $H: not a valid embedding")
    end
    triv = _trivial_irrep(H)
    nu1 = count(f -> f isa U1, H.factors)
    total[triv] >= nu1 || error("The adjoint of $G has fewer than $nu1 singlets of $H: not a valid embedding")
    return nothing
end

# ---------------------------------------------------------------------------
# Composition, products, identity, diagonal
# ---------------------------------------------------------------------------

"""
    compose(e2::Embedding, e1::Embedding)
    e2 ∘ e1

The embedding `target(e2) ⊂ source(e1)` for `target(e1) == source(e2)`; its
projection matrix is `P₂ P₁`.
"""
function compose(e2::Embedding, e1::Embedding)
    _as_product(e1.target) == _as_product(e2.source) ||
        error("Cannot compose: $(e1.target) is not $(e2.source)")
    name = isempty(e1.name) && isempty(e2.name) ? "" : "$(e2.name) ∘ $(e1.name)"
    return Embedding(e1.source, e2.target, e2.projection * e1.projection; validate = false, name = name)
end
Base.:∘(e2::Embedding, e1::Embedding) = compose(e2, e1)

"""
    identity_embedding(G)

The embedding of `G` in itself.
"""
identity_embedding(G::AbstractLieAlgebra) =
    Embedding(G, G, Matrix{Int}(I, lie_rank(G), lie_rank(G)); validate = false, name = "identity")

"""
    product_embedding(e1, e2, ...)

The block-diagonal embedding `H₁ × H₂ × ⋯ ⊂ G₁ × G₂ × ⋯` of the given embeddings
`Hᵢ ⊂ Gᵢ`.  Combine with [`identity_embedding`](@ref) to act on one factor only.
"""
function product_embedding(es::Embedding...)
    G = ProductAlgebra(map(e -> e.source, es)...)
    H = ProductAlgebra(map(e -> e.target, es)...)
    Gl, Hl = _layout(G), _layout(H)
    P = zeros(Rational{BigInt}, Hl.n, Gl.n)
    gi = 0; hi = 0
    for e in es
        gs, hs = _as_product(e.source).factors, _as_product(e.target).factors
        rg = (gi + 1):(gi + length(gs))
        rh = (hi + 1):(hi + length(hs))
        cols = reduce(vcat, [collect(Gl.ranges[k]) for k in rg])
        rows = reduce(vcat, [collect(Hl.ranges[k]) for k in rh])
        P[rows, cols] = e.projection
        gi += length(gs); hi += length(hs)
    end
    return Embedding(G, H, P; validate = false, name = join((e.name for e in es), " × "))
end

"""
    diagonal_embedding(G::ProductAlgebra, idx = all factors)

The diagonal subalgebra of the (equal) factors `idx` of `G`, with the remaining
factors kept.  The diagonal copy replaces the first factor of `idx`.  For u(1)
factors the diagonal charge is the sum of the charges.

```julia
e = diagonal_embedding(SU(2) × SU(2))
decompose(ProductIrrep(SU(2) × SU(2), [1], [1]), e)   # 3 ⊕ 1
```
"""
function diagonal_embedding(G::ProductAlgebra, idx::AbstractVector{<:Integer} = collect(1:length(G.factors)))
    length(idx) >= 2 || error("Need at least two factors for a diagonal embedding")
    f0 = G.factors[idx[1]]
    all(i -> G.factors[i] == f0, idx) || error("Factors $(idx) of $G are not all equal")
    keep = [i for i in eachindex(G.factors) if !(i in idx[2:end])]
    hf = [G.factors[i] for i in keep]
    H = length(hf) == 1 ? hf[1] : ProductAlgebra(hf...)
    Gl, Hl = _layout(G), _layout(H)
    P = zeros(Rational{BigInt}, Hl.n, Gl.n)
    for (hk, gk) in enumerate(keep)
        srcs = gk == idx[1] ? idx : [gk]
        for s in srcs, (a, b) in zip(Hl.ranges[hk], Gl.ranges[s])
            P[a, b] = 1
        end
    end
    return Embedding(G, H, P; name = "diagonal")
end

# ---------------------------------------------------------------------------
# u(1) basis changes
# ---------------------------------------------------------------------------

function _new_u1s(us::Vector, M::AbstractMatrix, names)
    k = length(us)
    size(M) == (k, k) || error("Basis change must be a $k×$k matrix for the $k u(1) factors")
    Mq = Rational{BigInt}.(M)
    Minv = inv(Mq)
    K = Diagonal([u.normalization for u in us])
    Kn = transpose(Minv) * K * Minv
    for a in 1:k, b in 1:k
        a != b && !iszero(Kn[a, b]) &&
            error("The basis change mixes the u(1) normalizations (off-diagonal metric entry $(Kn[a, b])); " *
                  "choose a basis that is orthogonal for the invariant form")
    end
    nm = names === nothing ? [u.name for u in us] : collect(names)
    length(nm) == k || error("Need $k names")
    T = reduce(promote_type, [charge_type(u) for u in us])
    return [U1{T}(Symbol(nm[a]), Kn[a, a]) for a in 1:k], Mq
end

"""
    change_u1_basis(G::ProductAlgebra, M; names = nothing)
    change_u1_basis(R::Union{ProductIrrep, ProductRep}, M; names = nothing)
    change_u1_basis(e::Embedding, M; names = nothing)

Change the basis of the u(1)^k part of `G` (or of the target of `e`): the new
charges are `q′ = M q`, with `M` an invertible `k×k` rational matrix.  The new
normalizations follow from the invariant form, `K′ = M⁻ᵀ K M⁻¹`, which must stay
diagonal (otherwise the new u(1)s would mix).  `names` optionally renames the
u(1)s.

```julia
e = levi_embedding(SU(5), [3])                     # charge (2, 4, 6, 3)·λ, κ = 1/60
eY = change_u1_basis(e, fill(-1//6, 1, 1); names = [:Y])   # hypercharge, κ = 3/5
```
"""
function change_u1_basis(G::ProductAlgebra, M::AbstractMatrix; names = nothing)
    lay = _layout(G)
    us, _ = _new_u1s([lay.factors[i] for i in lay.u1], M, names)
    fs = Any[G.factors...]
    for (k, i) in enumerate(lay.u1)
        fs[i] = us[k]
    end
    return ProductAlgebra(fs...)
end

function change_u1_basis(R::ProductIrrep, M::AbstractMatrix; names = nothing)
    G2 = change_u1_basis(R.algebra, M; names = names)
    lay = _layout(R.algebra)
    S = reduce(promote_type, [typeof(R.factors[i].charge) for i in lay.u1]; init = Rational{BigInt})
    q = S[R.factors[i].charge for i in lay.u1]          # rational or symbolic charges
    Mq = Rational{BigInt}.(M)
    q2 = [sum((Mq[a, b] * q[b] for b in eachindex(q)); init = zero(S)) for a in eachindex(q)]
    fs = Any[R.factors...]
    for (k, i) in enumerate(lay.u1)
        fs[i] = U1Irrep(G2.factors[i], q2[k])
    end
    return ProductIrrep(G2, Tuple(fs))
end

function change_u1_basis(X::ProductRep, M::AbstractMatrix; names = nothing)
    G2 = change_u1_basis(X.algebra, M; names = names)
    d = Dict{ProductIrrep, BigInt}(change_u1_basis(R, M; names = names) => m for (R, m) in X.components)
    return _product_rep(G2, d)
end

function change_u1_basis(e::Embedding, M::AbstractMatrix; names = nothing)
    H = _as_product(e.target)
    H2 = change_u1_basis(H, M; names = names)
    Hl = _layout(H)
    P = copy(e.projection)
    P[Hl.u1_slots, :] = Rational{BigInt}.(M) * e.projection[Hl.u1_slots, :]
    return Embedding(e.source, H2, P; validate = false, name = e.name)
end

# ---------------------------------------------------------------------------
# Regular subalgebras from the extended Dynkin diagram
# ---------------------------------------------------------------------------

# Rational nullspace of B (rows = constraints), as columns
function _nullspace_q(B::Matrix{Rational{BigInt}})
    m, n = size(B)
    A = copy(B)
    pivots = Int[]
    r = 1
    for c in 1:n
        r > m && break
        p = findfirst(i -> !iszero(A[i, c]), r:m)
        p === nothing && continue
        p += r - 1
        A[r, :], A[p, :] = A[p, :], A[r, :]
        A[r, :] ./= A[r, c]
        for i in 1:m
            i != r && !iszero(A[i, c]) && (A[i, :] .-= A[i, c] .* A[r, :])
        end
        push!(pivots, c)
        r += 1
    end
    free = [c for c in 1:n if !(c in pivots)]
    basis = Vector{Vector{Rational{BigInt}}}()
    for f in free
        v = zeros(Rational{BigInt}, n)
        v[f] = 1
        for (k, c) in enumerate(pivots)
            v[c] = -A[k, f]
        end
        push!(basis, v)
    end
    return basis
end

function _primitive(v::Vector{Rational{BigInt}})
    d = reduce(lcm, denominator.(v); init = big(1))
    w = numerator.(v .* d)
    g = reduce(gcd, w; init = big(0))
    w = div.(w, g)
    k = findfirst(!iszero, w)
    k !== nothing && w[k] < 0 && (w = -w)
    return Rational{BigInt}.(w)
end

# Identify a Cartan matrix: returns (algebra, perm) with A[perm, perm] == cartan_matrix(algebra)
function _identify_cartan(A::Matrix{Int})
    r = size(A, 1)
    cands = LieAlgebra[]
    push!(cands, LieAlgebra(:A, r))
    r >= 2 && push!(cands, LieAlgebra(:B, r), LieAlgebra(:C, r))
    r >= 4 && push!(cands, LieAlgebra(:D, r))
    r in (6, 7, 8) && push!(cands, LieAlgebra(:E, r))
    r == 4 && push!(cands, LieAlgebra(:F, 4))
    r == 2 && push!(cands, LieAlgebra(:G, 2))
    for g in cands
        C = cartan_matrix(g)
        perm = zeros(Int, r)
        used = falses(r)
        function bt(i)
            i > r && return true
            for k in 1:r
                used[k] && continue
                A[k, k] == C[i, i] || continue
                ok = true
                for j in 1:(i - 1)
                    if A[k, perm[j]] != C[i, j] || A[perm[j], k] != C[j, i]
                        ok = false
                        break
                    end
                end
                ok || continue
                perm[i] = k; used[k] = true
                bt(i + 1) && return true
                used[k] = false
            end
            return false
        end
        bt(1) && return g, perm
    end
    error("Could not identify the Cartan matrix $A")
end

"""
    regular_embedding(g::LieAlgebra, removed; u1_names = nothing, charge_type = Rational{Int})

The regular subalgebra of `g` obtained by deleting the nodes `removed` from the
extended Dynkin diagram, where node `0` is the extended node (the lowest root
`-θ`) and `1, …, n` are the simple roots.  The remaining roots are the simple
roots of the semisimple part; each deleted node beyond the first adds a u(1).

* Deleting one node with mark > 1 gives the maximal-rank (Borel–de Siebenthal)
  subalgebras, e.g. `regular_embedding(E_series(6), [3])` is `su(3)³`.
* Deleting node `0` and some simple nodes gives Levi subalgebras (see
  [`levi_embedding`](@ref)).

The simple factors are identified automatically (ordered by their lowest node,
with the extended node counted last) and their nodes are ordered to match LieKiwi's
Cartan matrices.  The u(1) generators span the part of the Cartan subalgebra
orthogonal to the kept roots; they are chosen mutually orthogonal and as
primitive integer combinations of Dynkin labels, and their normalizations κ are
induced from `g` (so that indices are compatible with those of `g`).  Use
[`change_u1_basis`](@ref) to pass to a preferred basis.
"""
function regular_embedding(g::LieAlgebra, removed::AbstractVector{<:Integer};
                           u1_names = nothing, charge_type::Type = Rational{Int})
    n = g.rank
    rem = unique(collect(Int, removed))
    all(k -> 0 <= k <= n, rem) || error("Nodes must lie in 0:$n (0 is the extended node)")
    isempty(rem) && error("Delete at least one node of the extended Dynkin diagram")
    ad = algebra_data(g)
    θ = ad.pos_roots[end]
    θc = ad.coroots[end]
    kept = [k for k in 0:n if !(k in rem)]
    root(k) = k == 0 ? -θ : ad.α[:, k]
    coroot(k) = k == 0 ? -θc : [Int(j == k) for j in 1:n]
    m = length(kept)
    A = [dot(root(kept[a]), coroot(kept[b])) for a in 1:m, b in 1:m]

    # connected components
    comp = zeros(Int, m)
    nc = 0
    for a in 1:m
        comp[a] == 0 || continue
        nc += 1
        stack = [a]
        comp[a] = nc
        while !isempty(stack)
            x = pop!(stack)
            for y in 1:m
                if comp[y] == 0 && A[x, y] != 0
                    comp[y] = nc
                    push!(stack, y)
                end
            end
        end
    end
    comps = [[a for a in 1:m if comp[a] == c] for c in 1:nc]
    sort!(comps, by = c -> minimum(kept[a] == 0 ? n + 1 : kept[a] for a in c))

    simple = LieAlgebra[]
    rows = Vector{Vector{Int}}()
    for c in comps
        h, perm = _identify_cartan(A[c, c])
        push!(simple, h)
        for p in perm
            push!(rows, coroot(kept[c[p]]))
        end
    end

    # u(1)s: orthogonal complement of the kept roots in the Cartan subalgebra
    B = Rational{BigInt}[root(k)[j] for k in kept, j in 1:n]
    null = _nullspace_q(B)
    Ginv = inv(Rational{BigInt}.(ad.G) .// ad.Gden)
    ortho = Vector{Vector{Rational{BigInt}}}()
    for v in null
        w = copy(v)
        for u in ortho
            w -= (dot(u, Ginv * w) / dot(u, Ginv * u)) * u
        end
        push!(ortho, _primitive(w))
    end
    k = length(ortho)
    names = u1_names === nothing ? (k == 1 ? [:u1] : [Symbol("u1_", a) for a in 1:k]) : collect(u1_names)
    length(names) == k || error("Need $k u(1) names")
    u1s = [U1{charge_type}(Symbol(names[a]), 1 / (2 * dot(ortho[a], Ginv * ortho[a]))) for a in 1:k]

    fs = AbstractLieAlgebra[simple..., u1s...]
    H = length(fs) == 1 ? fs[1] : ProductAlgebra(fs...)
    P = vcat([transpose(Rational{BigInt}.(r)) for r in rows]..., [transpose(c) for c in ortho]...)
    label = "regular, nodes $(rem) deleted"
    return Embedding(g, H, P; name = label)
end

"""
    levi_embedding(g::LieAlgebra, removed; u1_names = nothing, charge_type = Rational{Int})

The Levi subalgebra obtained by deleting the simple nodes `removed` from the
(ordinary) Dynkin diagram: the semisimple part spanned by the remaining nodes,
times one u(1) per deleted node.  Equivalent to
`regular_embedding(g, [0; removed])`.

```julia
e = levi_embedding(SU(5), [3])          # su(5) ⊃ su(3) × su(2) × u(1)
```
"""
levi_embedding(g::LieAlgebra, removed::AbstractVector{<:Integer}; kwargs...) =
    regular_embedding(g, vcat(0, collect(Int, removed)); kwargs...)

# ---------------------------------------------------------------------------
# Special embeddings
# ---------------------------------------------------------------------------

"""
    principal_embedding(g::LieAlgebra)

The principal su(2) of `g`: the Dynkin label of the projected weight is
`⟨λ, 2ρ^∨⟩`.  The adjoint decomposes into spins equal to the exponents of `g`.
"""
function principal_embedding(g::LieAlgebra)
    ad = algebra_data(g)
    row = reduce(+, ad.coroots)
    return Embedding(g, SU(2), reshape(row, 1, :); name = "principal")
end

"""
    embedding_from_rep(R; kind = :auto)

The embedding `H ⊂ su(N)`, `so(N)` or `sp(N)` defined by an `N`-dimensional
representation `R` of `H` (an `Irrep`, `ProductIrrep`, `Rep` or `ProductRep`), such
that the defining representation of the big algebra restricts to `R`.

`kind` is `:SU`, `:SO` or `:Sp`; `:auto` picks `:SO` when every component of `R` is
real, `:Sp` when every component is pseudo-real and `:SU` otherwise.  This gives
the special subalgebras of the classical algebras (`su(p) × su(q) ⊂ su(pq)`,
`so(p) × so(q) ⊂ so(pq)`, `g₂ ⊂ so(7)`, the principal subalgebras, …).

For `so(2n)` the choice of the ± weight pairs fixes the embedding only up to the
outer automorphism (which exchanges the two spinors).
"""
function embedding_from_rep(R; kind::Symbol = :auto)
    X = R isa AbstractIrrep ? (R isa ProductIrrep ? ProductRep(R) : R isa Irrep ? Rep(R) : ProductRep(ProductIrrep(R))) : R
    H = X.algebra
    Ht = H isa ProductAlgebra && length(H.factors) == 1 ? H.factors[1] : H
    comps = collect(keys(X.components))
    if kind === :auto
        fs = [frobenius_schur_indicator(r) for r in comps]
        kind = all(==(1), fs) ? :SO : all(==(-1), fs) ? :Sp : :SU
    end
    W, M = flat_character(X)
    S = eltype(eltype(W))
    S <: Union{Integer, Rational} || error("Rational charges are required to build an embedding")
    μ = Vector{Vector{Rational{BigInt}}}()
    for (w, m) in zip(W, M), _ in 1:m
        push!(μ, Rational{BigInt}.(w))
    end
    N = length(μ)
    r = length(first(μ))
    cols = Vector{Vector{Rational{BigInt}}}()
    if kind === :SU
        N >= 2 || error("Need dimension ≥ 2")
        sort!(μ, rev = true)
        G = SU(N)
        acc = zeros(Rational{BigInt}, r)
        for k in 1:(N - 1)
            acc += μ[k]
            push!(cols, copy(acc))
        end
    else
        pos = Vector{Vector{Rational{BigInt}}}()
        neg = Dict{Vector{Rational{BigInt}}, Int}()
        zeros_ = 0
        for w in μ
            if all(iszero, w)
                zeros_ += 1
            else
                _lex_positive(w) ? push!(pos, w) : (neg[w] = get(neg, w, 0) + 1)
            end
        end
        for w in pos
            c = get(neg, -w, 0)
            c > 0 || error("Representation is not self-conjugate: no partner for weight $w")
            neg[-w] = c - 1
        end
        all(iszero, values(neg)) || error("Representation is not self-conjugate")
        if kind === :Sp
            iseven(zeros_) || error("Odd number of zero weights; not symplectic")
            n = div(N, 2)
            n >= 2 || error("sp(2) ≅ su(2): use kind = :SU")
            G = Sp(N)
        elseif kind === :SO
            n = div(N, 2)
            N >= 5 || error("so(N) needs N ≥ 5 here (so(3), so(4) are not simple of the required type)")
            G = SO(N)
        else
            error("kind must be :SU, :SO, :Sp or :auto")
        end
        e = vcat(sort(pos, rev = true), [zeros(Rational{BigInt}, r) for _ in 1:div(zeros_, 2)])
        length(e) == n || error("internal error pairing weights")
        partial(k) = reduce(+, e[1:k]; init = zeros(Rational{BigInt}, r))
        if G.series == :B
            for k in 1:(n - 1); push!(cols, partial(k)); end
            push!(cols, partial(n) / 2)
        elseif G.series == :C
            for k in 1:n; push!(cols, partial(k)); end
        else # :D
            for k in 1:(n - 2); push!(cols, partial(k)); end
            push!(cols, (partial(n - 1) - e[n]) / 2)
            push!(cols, partial(n) / 2)
        end
    end
    P = reduce(hcat, cols)
    return Embedding(G, Ht, P; name = "defined by $(R)")
end

# Special maximal subalgebras of the exceptional algebras.  The projection matrices
# are those of LieART 2.1 (R. Feger, T. W. Kephart, R. Saskowski, Kernel/BranchingRules.wl),
# compiled from N. Yamatsu, arXiv:1511.08771 and C. Kim et al., Phys. Rev. D 27 (1983);
# see also R. Slansky, Phys. Rept. 79 (1981).  LieART's Dynkin-label conventions agree
# with LieKiwi's for all simple algebras (checked against the Cartan matrices).
const _SPECIAL_TABLE = Dict{Tuple{LieAlgebra, Tuple}, Vector{Matrix{Int}}}()
const _SPECIAL_LOCK = ReentrantLock()

_special_table() = lock(_fill_special_table!, _SPECIAL_LOCK)

function _fill_special_table!()
    isempty(_SPECIAL_TABLE) || return _SPECIAL_TABLE
    A1, A2, G2, F4, C3, C4, B2 = SU(2), SU(3), G_series(2), F_series(4), C_series(3), C_series(4), C_series(2)
    E6, E7, E8 = E_series(6), E_series(7), E_series(8)
    t = _SPECIAL_TABLE
    t[(E6, (A2,))] = [[2 2 5 2 2 1; 2 5 5 5 2 4]]
    t[(E6, (G2,))] = [[2 2 5 2 2 1; 0 1 0 1 0 1]]
    t[(E6, (C4,))] = [[0 1 0 1 0 0; 1 0 0 0 1 0; 0 1 2 1 0 0; 0 0 0 0 0 1]]
    t[(E6, (F4,))] = [[0 0 0 0 0 1; 0 0 1 0 0 0; 0 1 0 1 0 0; 1 0 0 0 1 0]]
    t[(E6, (A2, G2))] = [[1 2 1 0 0 1; 0 0 1 2 1 1; 1 0 1 0 1 1; 0 1 1 1 0 0]]
    t[(E7, (A1,))] = [[34 66 96 75 52 27 49], [26 50 72 57 40 21 37]]
    t[(E7, (A2,))] = [[4 6 11 7 6 0 4; 4 9 11 10 6 6 7]]
    t[(E7, (A1, A1))] = [[8 16 24 18 12 6 12; 2 2 0 3 4 3 1]]
    t[(E7, (A1, G2))] = [[2 4 4 5 4 1 3; 2 2 4 4 1 0 1; 0 1 1 0 1 1 1]]
    t[(E7, (F4, A1))] = [[0 0 0 0 0 0 1; 0 0 1 0 0 0 0; 0 1 0 1 0 0 0; 1 0 0 0 1 0 0; 2 4 6 5 4 3 3]]
    t[(E7, (G2, C3))] = [[1 2 1 1 2 1 0; 0 0 1 1 0 0 1; 0 1 1 1 0 1 0; 1 0 1 1 1 0 0; 0 1 1 0 0 0 1]]
    t[(E8, (A1,))] = [[72 142 210 172 132 90 46 106], [60 118 174 142 108 74 38 88],
                      [92 182 270 220 168 114 58 136]]
    t[(E8, (G2, F4))] = [[1 2 1 1 2 1 1 0; 0 0 1 1 0 0 0 1; 0 0 0 1 1 1 0 0; 0 1 1 0 0 0 0 1;
                          1 0 1 1 1 0 0 0; 0 1 1 1 0 1 1 0]]
    t[(E8, (A1, A2))] = [[8 16 22 16 14 10 6 12; 2 4 8 6 4 4 1 3; 2 4 5 6 4 1 1 3]]
    t[(E8, (B2,))] = [[4 8 16 12 8 8 2 6; 4 8 9 8 7 3 3 6]]
    t[(F4, (A1,))] = [[22 42 30 16]]
    t[(F4, (A1, G2))] = [[4 8 6 4; 1 0 1 0; 0 1 0 0]]
    t[(G2, (A1,))] = [[6 10]]
    return t
end

"""
    special_subalgebras(g::LieAlgebra)

The special maximal subalgebras of the exceptional algebra `g` available in
[`special_embedding`](@ref), with the number of inequivalent embeddings of each.
"""
function special_subalgebras(g::LieAlgebra)
    t = _special_table()
    out = Pair{AbstractLieAlgebra, Int}[]
    for ((h, fs), ms) in t
        h == g || continue
        push!(out, (length(fs) == 1 ? fs[1] : ProductAlgebra(fs...)) => length(ms))
    end
    return sort(out, by = p -> string(p.first))
end

"""
    special_embedding(g::LieAlgebra, h; index = 1)

A special maximal subalgebra `h` of the exceptional algebra `g` (E₆, E₇, E₈, F₄,
G₂), from published projection matrices (Slansky; Yamatsu, arXiv:1511.08771;
Kim et al.; as compiled in LieART).  `h` is a `LieAlgebra` or a `ProductAlgebra`
written in the order listed by [`special_subalgebras`](@ref) (e.g.
`SU(3) × G_series(2)` in E₆).  Where `g` has several inequivalent such subalgebras
(su(2) in E₇ and E₈), `index` selects one.

For the classical algebras use [`embedding_from_rep`](@ref), which builds the
special subalgebras from the representation defining them.
"""
function special_embedding(g::LieAlgebra, h::AbstractLieAlgebra; index::Int = 1)
    fs = h isa ProductAlgebra ? h.factors : (h,)
    ms = get(_special_table(), (g, fs), nothing)
    if ms === nothing
        avail = join((string(p.first) for p in special_subalgebras(g)), ", ")
        error("No special embedding $g ⊃ $h in the table" * (isempty(avail) ? "" : " (available: $avail)"))
    end
    1 <= index <= length(ms) || error("index must lie in 1:$(length(ms))")
    return Embedding(g, h, ms[index]; name = length(ms) > 1 ? "special #$index" : "special")
end
