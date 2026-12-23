# Diagrams with complex-conjugate edges.
#
# A conjugate edge joins a leg in `a` to a leg in ā = conjugate(rf, a) with the matrix
# M = Θ Z_aᵀ of `conjugation_map` in place of the 2j symbol Z_a.  M contains the Cartan involution
# and commutes with K only, so the partial contractions are not invariant vectors of g and the
# fusion trees of diagrams.jl do not apply.  Kiwi contracts the arrays of the vertices instead, in the
# rational gauge: every vertex and every edge is a rational array times the square root of a
# rational, collected in `scale2` as in `_raw_diagram`.

# A dimension of an array: (edge, 1 or 2) for the first or second end of an edge, (−n, 0) for the
# channel of the vertex n.
const _Index = Tuple{Int, Int}

# the coordinates of `threej`(a, b, c) in the module bases, for all channels μ, as (t, scale2[μ])
function _raw_threej(a::Irrep, b::Irrep, c::Irrep, ::Type{T}) where {T}
    X = intertwiner(a, b, conjugate(c); T)
    Z = twoj(c; T, normalized = false)
    C = _fusion_tensor(X)
    t = reshape(permutedims(C, (1, 2, 4, 3)), :, size(C, 3)) * transpose(Z.X)
    t = permutedims(reshape(t, size(C, 1), size(C, 2), size(C, 4), size(Z.X, 1)), (1, 2, 4, 3))
    return t, T[inv(n * Z.norm2) for n in X.norms2]
end
function _raw_threej(a::ProductIrrep, b::ProductIrrep, c::ProductIrrep, ::Type{T}) where {T}
    parts = [_raw_threej(x, y, z, T) for (x, y, z) in zip(a.factors, b.factors, c.factors)]
    return _kron_all(first.(parts)), _kron_all(last.(parts))
end

# the matrix that joins an edge, (index of the first end, index of the second end), and its scale2
function _raw_edge(a::AbstractIrrep, rf, ::Type{T}) where {T}
    if rf === nothing
        X, scale2 = _raw_twoj(a, T)
        return _gram(a, T) * X * _gram(conjugate(a), T), scale2
    end
    M, scale2 = _raw_conjugation(rf, a, T)
    return transpose(M) * _gram(conjugate(rf, a), T), scale2
end

# Sum over the dimensions da of A and db of B, in pairs.  The matrices are sparse, by weight conservation.
function _tensordot(A::Array{T}, ia::Vector{_Index}, da, B::Array{T}, ib::Vector{_Index}, db) where {T}
    fa, fb = setdiff(1:ndims(A), da), setdiff(1:ndims(B), db)
    n = prod(size(A)[da]; init = 1)
    MA = sparse(reshape(permutedims(A, [fa; da]), :, n))
    MB = sparse(reshape(permutedims(B, [db; fb]), n, :))
    return reshape(Array(MA * MB), size(A)[fa]..., size(B)[fb]...), [ia[fa]; ib[fb]]
end

# The diagram D, with the edges in `conjugated` joined by the conjugation map of rf.  Returns
# (value, scale2) with one dimension per vertex, then one for each of the legs `open`.
function _contract_arrays(D::_Diagram, rf::RealForm, conjugated::Vector{Int}, open::Vector{Int}, ::Type{T}) where {T}
    nv = length(D.vertices)
    vertices = [_raw_threej(_leg_irreps(D, n)..., T) for n in 1:nv]
    scale2 = ones(T, (length(s) for (_, s) in vertices)..., (1 for _ in open)...)
    for (n, (_, s)) in enumerate(vertices)
        scale2 .*= _along(s, n, ndims(scale2))
    end
    edges = map(eachindex(D.edges)) do x
        x in open && return zeros(T, 0, 0)
        B, s = _raw_edge(D.irreps[x], x in conjugated ? rf : nothing, T)
        scale2 .*= s
        return Matrix{T}(B)
    end

    A, ia = fill(one(T)), _Index[]
    for n in _vertex_order(D.vertices)
        B, ib = vertices[n][1], _Index[[(x, 1 + second) for (x, second) in D.vertices[n]]; (-n, 0)]
        # edges with both ends on this vertex
        for x in unique(first.(ib))
            d1, d2 = findfirst(==((x, 1)), ib), findfirst(==((x, 2)), ib)
            (d1 === nothing || d2 === nothing) && continue
            B, ib = _tensordot(edges[x], [(x, 1), (x, 2)], [1, 2], B, ib, [d1, d2])
        end
        # edges to the vertices placed before: turn the legs of B into the other ends
        for (x, second) in filter(i -> (i[1], 3 - i[2]) in ia, ib)
            d = findfirst(==((x, second)), ib)
            B, ib = _tensordot(edges[x], [(x, 1), (x, 2)], [second], B, ib, [d])
        end
        shared = filter(in(ia), ib)
        A, ia = _tensordot(A, ia, Int.(indexin(shared, ia)), B, ib, Int.(indexin(shared, ib)))
    end
    dims = [[(-n, 0) for n in 1:nv]; [(x, 1) for x in open]]
    return permutedims(A, Int.(indexin(dims, ia))), scale2
end

function _contract_conjugate(D::_Diagram, rf::RealForm, conjugated::Vector{Int}, open, ::Type{T},
                             normalized::Bool) where {T}
    second_ends = [x for v in D.vertices for (x, second) in v if second]
    outer = setdiff(eachindex(D.edges), second_ends)
    all(μ -> μ isa Union{Integer, Colon, AbstractVector}, D.channels) || throw(ArgumentError(
        "diagrams with conjugate edges are contracted without TensorKit: their vertices must be three-leg invariants"))
    if open !== nothing
        legs = collect(Any, open)
        length(legs) == length(outer) && issetequal(legs, D.edges[outer]) || throw(ArgumentError(
            "`open` must list the open legs $(D.edges[outer])"))
        outer = [findfirst(isequal(x), D.edges)::Int for x in legs]
    end
    if !isempty(outer) || any(μ -> μ isa AbstractVector, D.channels)
        _isfloat(T) && normalized || throw(ArgumentError(
            "open legs and combinations of channels need a floating-point `T` and `normalized = true`"))
    end
    normalized && _check_normalisable(T)

    value, scale2 = _adapt_channels(_contract_arrays(D, rf, conjugated, outer, T)..., D, T)
    legs = map(_ -> Colon(), outer)
    selected = map(enumerate(D.channels)) do (n, μ)
        μ isa AbstractVector || return _check_channel(μ, size(value, n), " of vertex $n")
        length(μ) == size(value, n) || throw(ArgumentError(
            "vertex $n has $(size(value, n)) channels, but $(length(μ)) coefficients are given"))
        return 1
    end
    normalized || return (value = value[selected...], scale2 = scale2[selected...])
    value = _unitary(value, scale2, T)
    for (n, μ) in enumerate(D.channels)
        μ isa AbstractVector && (value = _apply(Matrix{T}(transpose(μ)), value, n))
    end
    value = value[selected..., legs...]
    (isempty(outer) || !(Colon() in selected)) && return value
    # one array per choice of the free channels, which come first
    free = count(==(Colon()), selected)
    return [value[Tuple(I)..., legs...] for I in CartesianIndices(size(value)[1:free])]
end
