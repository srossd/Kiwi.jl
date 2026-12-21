"""
Plethysms of representations of product algebras.

* Outer tensor products use Kronecker coefficients:
  `s_λ[V ⊠ W] = Σ_{μ,ν ⊢ n} g(λ, μ, ν) s_μ[V] ⊠ s_ν[W]`.
* Direct sums use Littlewood–Richardson coefficients:
  `s_λ[V ⊕ W] = Σ_{μ,ν} c^λ_{μν} s_μ[V] ⊗ s_ν[W]`.
* A u(1) factor of charge q is one-dimensional, so `s_λ[V ⊗ L_q] = s_λ[V] ⊗ L_{nq}`.

Both kinds of coefficients are computed from the symmetric-group characters
(Murnaghan–Nakayama) already in Kiwi.  `method = :character` instead expands
`s_λ = Σ_ρ χ^λ(ρ) p_ρ / z_ρ` on flattened weights and decomposes the result with
[`decompose_character`](@ref).
"""

# |C_ρ| in S_n as a BigInt
function _class_size(parts::Vector{Int})
    n = sum(parts; init = 0)
    counts = Dict{Int, Int}()
    for p in parts
        counts[p] = get(counts, p, 0) + 1
    end
    den = big(1)
    for (p, m) in counts
        den *= big(p)^m * factorial(big(m))
    end
    return div(factorial(big(n)), den)
end

_parts(λ::SymmetricIrrep) = λ.partition.parts
_parts(λ::Partition) = λ.parts
_parts(λ::AbstractVector{<:Integer}) = Partition(collect(Int, λ)).parts

const _KRONECKER_CACHE = Dict{NTuple{3, Vector{Int}}, BigInt}()
const _LR_CACHE = Dict{NTuple{3, Vector{Int}}, BigInt}()
const _COEFF_LOCK = ReentrantLock()

"""
    kronecker_coefficient(λ, μ, ν)

The Kronecker coefficient `g(λ, μ, ν)`: the multiplicity of `S^ν` in `S^λ ⊗ S^μ`
for the symmetric group, computed from the character table as
`(1/n!) Σ_ρ |C_ρ| χ^λ(ρ) χ^μ(ρ) χ^ν(ρ)`.  Partitions may be given as
`SymmetricIrrep`s, `Partition`s or vectors.
"""
function kronecker_coefficient(λ, μ, ν)
    a, b, c = _parts(λ), _parts(μ), _parts(ν)
    n = sum(a; init = 0)
    (sum(b; init = 0) == n && sum(c; init = 0) == n) || return big(0)
    key = Tuple(sort([a, b, c]))
    r = lock(() -> get(_KRONECKER_CACHE, key, nothing), _COEFF_LOCK)
    r === nothing || return r
    total = big(0)
    for ρ in all_partitions(n)
        p = ρ.parts
        x = _mn(a, p, 1)
        x == 0 && continue
        y = _mn(b, p, 1)
        y == 0 && continue
        total += _class_size(p) * x * y * _mn(c, p, 1)
    end
    r = div(total, factorial(big(n)))
    lock(() -> (_KRONECKER_CACHE[key] = r), _COEFF_LOCK)
    return r
end

_contains(λ::Vector{Int}, μ::Vector{Int}) = length(μ) <= length(λ) && all(i -> μ[i] <= λ[i], eachindex(μ))

"""
    littlewood_richardson_coefficient(λ, μ, ν)

The Littlewood–Richardson coefficient `c^λ_{μν}` (the multiplicity of `s_λ` in
`s_μ s_ν`), computed from the character table as the multiplicity of
`S^μ ⊠ S^ν` in the restriction of `S^λ` to `S_m × S_n`.
"""
function littlewood_richardson_coefficient(λ, μ, ν)
    a, b, c = _parts(λ), _parts(μ), _parts(ν)
    m, n = sum(b; init = 0), sum(c; init = 0)
    sum(a; init = 0) == m + n || return big(0)
    (_contains(a, b) && _contains(a, c)) || return big(0)
    (m == 0) && return big(a == c)
    (n == 0) && return big(a == b)
    key = (a, b, c)
    r = lock(() -> get(_LR_CACHE, key, nothing), _COEFF_LOCK)
    r === nothing || return r
    total = big(0)
    for α in all_partitions(m)
        x = _mn(b, α.parts, 1)
        x == 0 && continue
        sα = _class_size(α.parts)
        for β in all_partitions(n)
            y = _mn(c, β.parts, 1)
            y == 0 && continue
            ρ = sort(vcat(α.parts, β.parts), rev = true)
            total += sα * _class_size(β.parts) * x * y * _mn(a, ρ, 1)
        end
    end
    r = div(total, factorial(big(m)) * factorial(big(n)))
    lock(() -> (_LR_CACHE[key] = r), _COEFF_LOCK)
    return r
end

# ---------------------------------------------------------------------------
# Plethysm of a product irrep
# ---------------------------------------------------------------------------

# s_λ applied to the outer tensor product of the simple irreps `rs` (Kronecker recursion)
function _pleth_outer(rs::Vector{Irrep}, λ::Vector{Int},
                      memo::Dict{Tuple{Int, Vector{Int}}, Dict{Vector{Irrep}, BigInt}}, start::Int = 1)
    key = (start, λ)
    haskey(memo, key) && return memo[key]
    n = sum(λ; init = 0)
    out = Dict{Vector{Irrep}, BigInt}()
    V = rs[start]
    if n == 0
        out[[Irrep(r.algebra, zeros(Int, lie_rank(r.algebra))) for r in rs[start:end]]] = 1
    elseif start == length(rs)
        for (r, m) in plethysm(V, SymmetricIrrep(λ)).components
            out[[r]] = m
        end
    else
        dV = big(dimension(V))
        dW = prod(big(dimension(r)) for r in rs[(start + 1):end])
        for μ in all_partitions(n)
            length(μ.parts) <= dV || continue
            A = nothing
            for ν in all_partitions(n)
                length(ν.parts) <= dW || continue
                g = kronecker_coefficient(λ, μ.parts, ν.parts)
                g == 0 && continue
                A === nothing && (A = plethysm(V, SymmetricIrrep(μ.parts)).components)
                isempty(A) && break
                B = _pleth_outer(rs, ν.parts, memo, start + 1)
                for (a, ma) in A, (bs, mb) in B
                    k = vcat([a], bs)
                    out[k] = get(out, k, big(0)) + g * ma * mb
                end
            end
        end
    end
    filter!(p -> !iszero(p.second), out)
    memo[key] = out
    return out
end

function _pleth_irrep(R::ProductIrrep, λ::Vector{Int})
    G = R.algebra
    n = sum(λ; init = 0)
    simple = Irrep[r for r in R.factors if r isa Irrep]
    d = Dict{ProductIrrep, BigInt}()
    pieces = if isempty(simple)
        length(λ) <= 1 ? Dict{Vector{Irrep}, BigInt}(Irrep[] => big(1)) : Dict{Vector{Irrep}, BigInt}()
    else
        _pleth_outer(simple, λ, Dict{Tuple{Int, Vector{Int}}, Dict{Vector{Irrep}, BigInt}}())
    end
    for (rs, m) in pieces
        k = 0
        fs = map(R.factors) do r
            r isa U1Irrep && return U1Irrep(r.algebra, n * r.charge)
            k += 1
            return rs[k]
        end
        S = ProductIrrep(G, fs)
        d[S] = get(d, S, big(0)) + m
    end
    return d
end

"""
    plethysm(R::ProductIrrep, ρ::SymmetricIrrep; method = :kronecker)
    plethysm(X::ProductRep, ρ::SymmetricIrrep; method = :kronecker)

The Schur functor `s_ρ` applied to a representation of a product algebra.

With `method = :kronecker` (default), products of simple factors are handled with
Kronecker coefficients and the existing simple-algebra plethysms, u(1) charges
are multiplied by `|ρ|`, and direct sums (for a `ProductRep`) are expanded with
Littlewood–Richardson coefficients.  With `method = :character` the character
`Σ_ν χ^ρ(ν) p_ν / z_ν` is built on flattened weights and decomposed with
[`decompose_character`](@ref) (slow; meant as a check).
"""
function plethysm(R::ProductIrrep, ρ::SymmetricIrrep; method::Symbol = :kronecker)
    method === :character && return _plethysm_character(R, ρ)
    method === :kronecker || error("Unknown method $method (use :kronecker or :character)")
    return _product_rep(R.algebra, _pleth_irrep(R, _parts(ρ)))
end

function plethysm(X::ProductRep, ρ::SymmetricIrrep; method::Symbol = :kronecker)
    method === :character && return _plethysm_character(X, ρ)
    method === :kronecker || error("Unknown method $method (use :kronecker or :character)")
    G = X.algebra
    λ = _parts(ρ)
    trivial = ProductIrrep(G, map(f -> f isa U1 ? U1Irrep(f, 0) : Irrep(f, zeros(Int, lie_rank(f))), G.factors))
    summands = ProductIrrep[]
    for (R, m) in X.components
        m < 0 && error("plethysm needs a genuine (non-virtual) representation")
        for _ in 1:m
            push!(summands, R)
        end
    end
    isempty(summands) && return isempty(λ) ? ProductRep(trivial) : ProductRep(G)
    memo = Dict{Tuple{Int, Vector{Int}}, Dict{ProductIrrep, BigInt}}()
    single = Dict{Tuple{ProductIrrep, Vector{Int}}, Dict{ProductIrrep, BigInt}}()
    s1(R, μ) = get!(() -> isempty(μ) ? Dict{ProductIrrep, BigInt}(trivial => 1) : _pleth_irrep(R, μ), single, (R, μ))
    function sum_from(i, μ)
        key = (i, μ)
        haskey(memo, key) && return memo[key]
        i == length(summands) && return (memo[key] = s1(summands[i], μ))
        out = Dict{ProductIrrep, BigInt}()
        n = sum(μ; init = 0)
        dA = big(dimension(summands[i]))
        for k in 0:n, α in all_partitions(k)
            a = α.parts
            (length(a) <= dA && _contains(μ, a)) || continue
            for β in all_partitions(n - k)
                b = β.parts
                c = littlewood_richardson_coefficient(μ, a, b)
                c == 0 && continue
                A = s1(summands[i], a)
                isempty(A) && break
                B = sum_from(i + 1, b)
                isempty(B) && continue
                AB = tensor_product(_product_rep(G, A), _product_rep(G, B))
                for (S, m) in AB.components
                    out[S] = get(out, S, big(0)) + c * m
                end
            end
        end
        filter!(p -> !iszero(p.second), out)
        return (memo[key] = out)
    end
    return _product_rep(G, sum_from(1, λ))
end

symmetric_power(n::Int, R::Union{ProductIrrep, ProductRep}) = plethysm(R, SymmetricIrrep([n]))
antisymmetric_power(n::Int, R::Union{ProductIrrep, ProductRep}) = plethysm(R, SymmetricIrrep(fill(1, n)))

# s_λ = Σ_ρ χ^λ(ρ) p_ρ / z_ρ on flattened weights, then peel
function _plethysm_character(X, ρ::SymmetricIrrep)
    G = X.algebra
    λ = _parts(ρ)
    n = sum(λ; init = 0)
    χ = _char_dict(X)
    V = keytype(χ)
    S = eltype(V)
    zero_w = zeros(S, _layout(G).n)
    acc = Dict{V, BigInt}()
    for ν in all_partitions(n)
        c = _mn(λ, ν.parts, 1)
        c == 0 && continue
        P = Dict{V, BigInt}(zero_w => big(1))
        for k in ν.parts
            P = _char_product(P, _char_adams(χ, k))
        end
        f = c * _class_size(ν.parts)
        for (w, m) in P
            acc[w] = get(acc, w, big(0)) + f * m
        end
    end
    nf = factorial(big(n))
    for (w, m) in acc
        q, r = divrem(m, nf)
        r == 0 || error("non-integral coefficient in the plethysm character (internal error)")
        acc[w] = q
    end
    filter!(p -> !iszero(p.second), acc)
    return decompose_character(G, acc)
end
