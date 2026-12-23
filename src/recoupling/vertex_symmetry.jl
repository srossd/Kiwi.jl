# Channels of a vertex adapted to permutations of its equal legs.
#
# If legs of the vertex (a, b, c) carry the same irrep, their permutations act on the
# N-dimensional space of invariants of V_a ⊗ V_b ⊗ V_c.  In the raw gauge this action is rational:
# exchanging the first two legs is a raw R-symbol, exchanging the last two is an exchange move
# (`_exchange_blocks`).  Projecting on each irrep λ of S₂ or S₃ and orthogonalizing without square
# roots gives rational combinations of the raw channels, for any algebra and any irreps.
# E.g. fᵃᵇᶜ is the antisymmetric channel of three adjoints, and dᵃᵇᶜ the symmetric one of su(n).

const _QQ = Rational{BigInt}

# Matrices M of the exchanges, from the channels of (a, b, c) to those of (b, a, c) and (a, c, b):
# channel μ = Σ_ν M[μ, ν] · (channel ν of the reordered vertex).
function _swap12(a::Irrep, b::Irrep, c::Irrep)
    raw = rsymbol(a, b, conjugate(c); T = _QQ, normalized = false)
    return raw.R ./ transpose(raw.norms[2])
end
function _swap23(a::Irrep, b::Irrep, c::Irrep)
    N = nsymbol(a, b, conjugate(c))
    N == 0 && return zeros(_QQ, 0, 0)
    blocks = _exchange_blocks(a, b, c, _unit(a.algebra), _QQ)[conjugate(c).dynkin_labels]
    return _matrix_to(blocks, conjugate(b))[:, 1, :, 1]
end
_vertex_norms(a::Irrep, b::Irrep, c::Irrep) = intertwiner(a, b, conjugate(c); T = _QQ).norms2

_u1_channels(a, b, c) = Int(iszero(a.charge + b.charge + c.charge))
_swap12(a::U1Irrep, b::U1Irrep, c::U1Irrep) = (N = _u1_channels(a, b, c); ones(_QQ, N, N))
_swap23(a::U1Irrep, b::U1Irrep, c::U1Irrep) = _swap12(a, b, c)
_vertex_norms(a::U1Irrep, b::U1Irrep, c::U1Irrep) = ones(_QQ, _u1_channels(a, b, c))

for f in (:_swap12, :_swap23, :_vertex_norms)
    @eval $f(a::ProductIrrep, b::ProductIrrep, c::ProductIrrep) =
        _kron_all([$f(x, y, z) for (x, y, z) in zip(a.factors, b.factors, c.factors)])
end

# Unnormalized Gram–Schmidt of the rows of `X`, in the metric diag(n), skipping dependent rows.
function _orthogonal_rows(X::AbstractMatrix{_QQ}, n::Vector{_QQ})
    rows = Vector{_QQ}[]
    for x in eachrow(X)
        v = collect(x)
        for w in rows
            v -= sum(v .* w .* n) / sum(w .* w .* n) * w
        end
        all(iszero, v) || push!(rows, v)
    end
    return rows
end

# (types, W, norms, n): channel i is Σ_μ W[i, μ] · (raw channel μ), with squared norm norms[i];
# n are the squared norms of the raw channels.
function _adapted_channels(a::AbstractIrrep, b::AbstractIrrep, c::AbstractIrrep)
    return _memo((:adapted_channels, a, b, c)) do
        n = _vertex_norms(a, b, c)
        N = length(n)
        one_ = _QQ[i == j for i in 1:N, j in 1:N]
        types = Union{Nothing, Partition}[]
        rows = Vector{_QQ}[]
        add!(λ, vs) = for v in vs
            push!(types, λ); push!(rows, v)
        end
        if a == b == c
            s, t = _swap12(a, b, c), _swap23(a, b, c)
            three = s * t + t * s                     # the two cyclic permutations
            u = s * t * s
            sym = (one_ + s + t + u + three) / 6
            alt = (one_ - s - t - u + three) / 6
            add!(Partition(3), _orthogonal_rows(sym, n))
            # type [2,1]: Young's seminormal pairs, v even and v (t + 1/2) odd under the
            # exchange of the first two legs
            for v in _orthogonal_rows((one_ - sym - alt) * (one_ + s) / 2, n)
                add!(Partition(2, 1), (v, vec(transpose(v) * t) + v / 2))
            end
            add!(Partition(1, 1, 1), _orthogonal_rows(alt, n))
        elseif a == b || b == c || a == c
            s = a == b ? _swap12(a, b, c) : b == c ? _swap23(a, b, c) :
                _swap12(a, b, c) * _swap23(b, a, c) * _swap12(b, c, a)
            add!(Partition(2), _orthogonal_rows((one_ + s) / 2, n))
            add!(Partition(1, 1), _orthogonal_rows((one_ - s) / 2, n))
        else
            add!(nothing, [one_[i, :] for i in 1:N])
        end
        length(rows) == N || error("the permutations of ($a, $b, $c) do not split its channels")
        W = _QQ[rows[i][μ] for i in 1:N, μ in 1:N]
        return (types = types, W = W, norms = _QQ[sum(W[i, :] .^ 2 .* n) for i in 1:N], n = n)
    end
end

"""
    symmetric_channels(a, b, c; T = Rational{BigInt}) -> (types, U)

Basis of the invariants of `V_a ⊗ V_b ⊗ V_c` adapted to the permutations of the legs that carry
the same irrep.  Channel `i` is the normalized invariant `Σ_μ U[μ, i] · threej(a, b, c)[:, :, :, μ]`,
with `U` an orthogonal matrix, and `types[i]` is its symmetry, a [`Partition`](@ref):

* two equal legs: `[2]` (symmetric) or `[1,1]` (antisymmetric);
* three equal legs: `[3]` (symmetric), `[2,1]` or `[1,1,1]` (antisymmetric).  Channels of type
  `[2,1]` come in consecutive pairs, the first even and the second odd under the exchange of
  the first two legs, on which S₃ acts by Young's orthogonal matrices;
* no equal legs: `nothing`, and `U` is the identity.

Within a type the channels are the Gram–Schmidt orthonormalized projections of the channels
`μ = 1, 2, …` of [`threej`](@ref), which fixes their signs.  The entries of `U` are
[`SqrtRational`](@ref)s for `T = Rational{BigInt}`.

```julia
o = Irrep(SU(3), 1, 1)
symmetric_channels(o, o, o).types          # [3] and [1,1,1]: dᵃᵇᶜ and fᵃᵇᶜ
```

See [`contract_diagram`](@ref) for diagrams in this basis.
"""
function symmetric_channels(a::AbstractIrrep, b::AbstractIrrep, c::AbstractIrrep; T::Type = _QQ)
    _common_algebra((a, b, c))
    _check_normalisable(T)
    ch = _adapted_channels(a, b, c)
    N = length(ch.n)
    S = _isfloat(T) ? T : SqrtRational
    U = S[(x = SqrtRational(sign(ch.W[i, μ]), ch.W[i, μ]^2 * ch.n[μ] / ch.norms[i]);
           _isfloat(T) ? T(x.sign) * sqrt(T(x.square)) : x) for μ in 1:N, i in 1:N]
    return (types = copy(ch.types), U = U)
end

# number of the only channel of the given symmetry
function _channel_of_type(λ::Union{Symbol, Partition}, a, b, c)
    types = _adapted_channels(a, b, c).types
    equal = a == b == c ? 3 : a == b || b == c || a == c ? 2 : 1
    equal == 1 && throw(ArgumentError("the vertex ($a, $b, $c) has no equal legs"))
    want = λ === :symmetric ? Partition(equal) :
           λ === :antisymmetric ? Partition(fill(1, equal)) :
           λ isa Partition ? λ : throw(ArgumentError("unknown channel type :$λ; use :symmetric or :antisymmetric"))
    found = findall(==(want), types)
    length(found) == 1 || throw(ArgumentError(
        "the vertex ($a, $b, $c) has $(length(found)) channels of type $(want.parts), not one" *
        (isempty(found) ? "" : "; use `channels = :symmetric` and a number")))
    return only(found)
end

# change of basis of the index n of an array over the channels
function _along(A::AbstractArray, n::Int, U::AbstractMatrix)
    size(A, n) == 0 && return A
    return [sum(U[I[n], k] * A[CartesianIndex(ntuple(d -> d == n ? k : I[d], ndims(A)))] for k in axes(U, 2))
            for I in CartesianIndices(ntuple(d -> d == n ? size(U, 1) : size(A, d), ndims(A)))]
end
