# Branching out of the classical algebras by plethysm.
#
# Every embedding `G ⊃ H` with `G = su(N), so(N)` or `sp(N)` is determined by the
# restriction `R` of the defining representation of `G`, whose `H`-weights are the
# images under the projection matrix of the weights `±eᵢ` (and `0` for so(2n+1)) of
# the defining representation.  An irrep of `G` with highest weight `L` (in the
# orthogonal basis `eᵢ`) then restricts as
#
# * su(N):   `s_λ[R]`                                    (λᵢ = aᵢ + ⋯ + aₙ)
# * sp(2n):  `sp_λ[R]`                                   (λ = L)
# * so(N), tensor:  `o_λ[R]`                             (λ = (L₁, …, |Lₙ|))
# * so(2n+1), spinor:  `Δ ⊗ Σ_{λ/μ horizontal strip} (-1)^{|λ/μ|} o_μ[R]`   (λ = L - ½)
# * so(2n), `Lₙ ≠ 0`:  `(S ± sgn(Lₙ) D) / 2`, where `S` is the formula above for the
#   sum of the two irreps `L` and `L̄` (with `Lₙ → -Lₙ`), and `D = χ_L - χ_L̄` is
#   `∏(x^{wᵢ} - x^{-wᵢ}) · sp_{λ-1ⁿ}[R]` (tensor) or
#   `∏(x^{wᵢ/2} - x^{-wᵢ/2}) · o_λ[R ⊕ 1]` (spinor),
#
# where `s_λ`, `o_λ`, `sp_λ` are Schur and Koike–Terada universal characters,
# `Δ = ∏(x^{wᵢ/2} + x^{-wᵢ/2})` is the restricted Dirac spinor and `wᵢ` is the image of
# `eᵢ`.  The universal characters are expanded as `o_λ = Σ_{γ∈Q₁} (-1)^{|γ|/2} s_{λ/γ}`
# (`Q₋₁` for `sp_λ`), skew Schur functions by Littlewood–Richardson tableaux, and the
# plethysms `s_ν[R]` are computed in the representation ring of `H` (Klimyk's formula
# on flattened weights, so `H` may be any product with u(1) factors).
#
# The cost depends on `H`-characters only, never on the weights of the `G`-irrep,
# which makes this much faster than projecting weights when `G` has large rank
# (e.g. spinors of so(N) for large N).

# ---------------------------------------------------------------------------
# Koike–Terada universal characters
# ---------------------------------------------------------------------------

# Partition with Frobenius symbol (α | β)
function _from_frobenius(α::Vector{Int}, β::Vector{Int})
    r = length(α)
    r == 0 && return Int[]
    rows = [α[i] + i for i in 1:r]
    for i in (r + 1):(β[1] + 1)
        push!(rows, count(j -> β[j] + j >= i, 1:r))
    end
    return filter(>(0), rows)
end

"""
    _kt_terms(λ, t) -> Vector{Tuple{Vector{Int}, Int}}

The partitions `γ ⊆ λ` with Frobenius symbol `(a₁+t, …, a_r+t | a₁, …, a_r)` and the
signs `(-1)^{|γ|/2}`: `o_λ = Σ ± s_{λ/γ}` for `t = 1` and `sp_λ = Σ ± s_{λ/γ}` for
`t = -1`.
"""
function _kt_terms(λ::Vector{Int}, t::Int)
    out = Tuple{Vector{Int}, Int}[(Int[], 1)]
    isempty(λ) && return out
    amax = λ[1] + 1
    function rec(as::Vector{Int}, next::Int)
        for a in next:-1:(t == 1 ? 0 : 1)
            bs = vcat(as, a)
            γ = _from_frobenius(bs .+ t, bs)
            _contains(λ, γ) || continue
            push!(out, (γ, iseven(sum(γ) ÷ 2) ? 1 : -1))
            rec(bs, a - 1)
        end
    end
    rec(Int[], amax)
    return out
end

# ---------------------------------------------------------------------------
# The representation ring of a product algebra, on flattened highest weights
# ---------------------------------------------------------------------------

struct _HRing{S}
    H::ProductAlgebra
    lay::_Layout
    ads::Vector{Any}          # AlgebraData per simple factor (index into lay.ss)
end

function _HRing(H::ProductAlgebra)
    lay = _layout(H)
    S = flat_eltype(H)
    return _HRing{S}(H, lay, Any[algebra_data(lay.factors[i]) for i in lay.ss])
end

const _VRep{S} = Dict{Vector{S}, BigInt}

# Σ_y m_y · (irrep `base - ρ`) ⊗ e^{scale·y}, Racah–Speiser reflected; `base` is ρ-shifted
function _hklimyk!(out::_VRep{S}, ring::_HRing{S}, base::Vector{S}, c::BigInt,
                   W::Vector{Vector{S}}, M::AbstractVector; scale::Int = 1) where {S}
    lay = ring.lay
    n = lay.n
    buf = Vector{S}(undef, n)
    for (k, y) in enumerate(W)
        @inbounds for j in 1:n
            buf[j] = base[j] + scale * y[j]
        end
        s = 1
        for (b, i) in enumerate(lay.ss)
            rg = lay.ranges[i]
            v = Int[_to_int(buf[j]) for j in rg]
            s *= _rs_reflect!(v, ring.ads[b])
            s == 0 && break
            for (t, j) in enumerate(rg)
                buf[j] = v[t] - 1
            end
        end
        s == 0 && continue
        v = s * c * M[k]
        idx = Base.ht_keyindex(out, buf)
        if idx > 0
            out.vals[idx] += v
        else
            out[copy(buf)] = v
        end
    end
    return out
end

function _rho_shift(ring::_HRing{S}, λ::Vector{S}) where {S}
    x = copy(λ)
    for j in ring.lay.ss_slots
        x[j] += 1
    end
    return x
end

# X ⊗ (character W, M), for a virtual representation X (dict of highest weights)
function _vtimes(ring::_HRing{S}, X::_VRep{S}, W, M; scale::Int = 1) where {S}
    out = _VRep{S}()
    for (λ, c) in X
        iszero(c) && continue
        _hklimyk!(out, ring, _rho_shift(ring, λ), c, W, M; scale = scale)
    end
    filter!(p -> !iszero(p.second), out)
    return out
end

function _vadd!(a::_VRep{S}, b::_VRep{S}, c::Integer = 1) where {S}
    for (k, v) in b
        a[k] = get(a, k, big(0)) + c * v
    end
    filter!(p -> !iszero(p.second), a)
    return a
end

_vtrivial(ring::_HRing{S}) where {S} = _VRep{S}(zeros(S, ring.lay.n) => big(1))

"""
    _SchurMemo

`s_ν[R]` for the character `(W, M)` of `R`, memoised over partitions, by the
recursion `n · s_λ[R] = Σ_k ψᵏ(R) ⊗ Σ_{λ/μ = k-rim hook} (-1)^{ht} s_μ[R]`.
"""
struct _SchurMemo{S}
    ring::_HRing{S}
    W::Vector{Vector{S}}
    M::Vector{BigInt}
    memo::Dict{Vector{Int}, _VRep{S}}
end

_SchurMemo(ring::_HRing{S}, W, M) where {S} =
    _SchurMemo{S}(ring, W, BigInt.(M), Dict{Vector{Int}, _VRep{S}}(Int[] => _vtrivial(ring)))

function _schur(sm::_SchurMemo{S}, λ::Vector{Int}) where {S}
    r = get(sm.memo, λ, nothing)
    r === nothing || return r
    n = sum(λ)
    total = _VRep{S}()
    for k in 1:n
        Y = _VRep{S}()
        for (μ, sgn) in _rim_hook_removals(λ, k)
            _vadd!(Y, _schur(sm, μ), sgn)
        end
        isempty(Y) && continue
        for (ν, c) in Y
            _hklimyk!(total, sm.ring, _rho_shift(sm.ring, ν), c, sm.W, sm.M; scale = k)
        end
    end
    result = _VRep{S}()
    for (ν, c) in total
        iszero(c) && continue
        q, rem = divrem(c, n)
        rem == 0 || error("Non-integer multiplicity in plethysm (internal error)")
        result[ν] = q
    end
    sm.memo[copy(λ)] = result
    return result
end

# s_{λ/γ}[R]
function _skew_schur(sm::_SchurMemo{S}, λ::Vector{Int}, γ::Vector{Int}) where {S}
    isempty(γ) && return _schur(sm, λ)
    out = _VRep{S}()
    for (ν, c) in _lr_skew(λ, γ)
        _vadd!(out, _schur(sm, ν), c)
    end
    return out
end

# Universal character Σ_{γ ∈ Q_t} (-1)^{|γ|/2} s_{λ/γ}[R]: t = 1 orthogonal, t = -1 symplectic
function _universal(sm::_SchurMemo{S}, λ::Vector{Int}, t::Int) where {S}
    λ = filter(>(0), λ)
    out = _VRep{S}()
    for (γ, sgn) in _kt_terms(λ, t)
        _vadd!(out, _skew_schur(sm, λ, γ), sgn)
    end
    return out
end

# ∏ᵢ (x^{wᵢ/2} + σ x^{-wᵢ/2}) as a character on flattened weights (σ = ±1)
function _half_product(ring::_HRing{S}, ws::Vector{Vector{S}}, σ::Int) where {S}
    n = ring.lay.n
    d = Dict{Vector{S}, BigInt}(zeros(S, n) => big(1))
    for w in ws
        nd = Dict{Vector{S}, BigInt}()
        for (x, m) in d
            a = x .+ w
            b = x .- w
            nd[a] = get(nd, a, big(0)) + m
            nd[b] = get(nd, b, big(0)) + σ * m
        end
        filter!(p -> !iszero(p.second), nd)
        d = nd
    end
    W = Vector{Vector{S}}()
    M = BigInt[]
    for (x, m) in d
        push!(W, S[_half_val(v) for v in x])
        push!(M, m)
    end
    return W, M
end

# Full character of a virtual representation
function _vchar(ring::_HRing{S}, X::_VRep{S}) where {S}
    d = Dict{Vector{S}, BigInt}()
    for (v, c) in X
        iszero(c) && continue
        W, M = flat_character(_flat_to_irrep(ring.H, ring.lay, v))
        for (w, m) in zip(W, M)
            k = Vector{S}(w)
            d[k] = get(d, k, big(0)) + c * m
        end
    end
    filter!(p -> !iszero(p.second), d)
    return collect(keys(d)), collect(values(d))
end

"""
    _dirac_times(ring, e, ws, W, X)

`Δ ⊗ X` with `Δ = ∏ᵢ (x^{wᵢ/2} + x^{-wᵢ/2})` the restricted Dirac spinor.  For a simple
target with many factors, `Δ` is obtained from [`cosh_product`](@ref) of the
restricted defining representation (character `W`), which never expands the
product weight by weight; otherwise the product is expanded directly.
"""
function _dirac_times(ring::_HRing{S}, e::Embedding, ws::Vector{Vector{S}}, W, X::_VRep{S}) where {S}
    if e.target isa LieAlgebra && length(ws) > 10
        h = e.target
        Rh = decompose_character(h, W, ones(Int, length(W)))
        C = cosh_product(Rh)
        q, r = divrem(big(dimension(C)), big(2)^length(ws))
        r == 0 || error("cosh_product normalisation (internal error)")
        Δ = _VRep{S}()
        for (irr, m) in C.components
            iszero(m) && continue
            a, b = divrem(big(m), q)
            b == 0 || error("cosh_product normalisation (internal error)")
            Δ[Vector{S}(irr.dynkin_labels)] = a
        end
        Wx, Mx = _vchar(ring, X)
        return _vtimes(ring, Δ, Wx, Mx)
    end
    Wd, Md = _half_product(ring, ws, 1)
    return _vtimes(ring, X, Wd, Md)
end

_half_val(x::Integer) = iseven(x) ? x ÷ 2 : error("odd doubled weight (internal error)")
_half_val(x::Rational) = x // 2
_half_val(x) = x * (1 // 2)

# ---------------------------------------------------------------------------
# The fast path
# ---------------------------------------------------------------------------

_is_classical(g) = g isa LieAlgebra && g.series in (:A, :B, :C, :D)

# eᵢ in Dynkin coordinates
function _e_basis(g::LieAlgebra)
    n = g.rank
    ω(i) = (v = zeros(Int, n); 1 <= i <= n && (v[i] = 1); v)
    if g.series === :A
        return [ω(i) .- ω(i - 1) for i in 1:(n + 1)]
    elseif g.series === :C
        return [ω(i) .- ω(i - 1) for i in 1:n]
    elseif g.series === :B
        es = [ω(i) .- ω(i - 1) for i in 1:(n - 1)]
        push!(es, 2 .* ω(n) .- ω(n - 1))
        return es
    else
        es = [ω(i) .- ω(i - 1) for i in 1:(n - 2)]
        push!(es, ω(n - 1) .+ ω(n) .- ω(n - 2))
        push!(es, ω(n) .- ω(n - 1))
        return es
    end
end

# Highest weight in the eᵢ basis (as Rational)
function _e_coords(g::LieAlgebra, a::Vector{Int})
    n = g.rank
    if g.series in (:A, :C)
        return Rational{Int}[sum(a[i:n]) for i in 1:n]
    elseif g.series === :B
        return Rational{Int}[sum(a[i:(n - 1)]; init = 0) + a[n] // 2 for i in 1:n]
    else
        L = Rational{Int}[sum(a[i:(n - 2)]; init = 0) + (a[n - 1] + a[n]) // 2 for i in 1:(n - 1)]
        push!(L, (a[n] - a[n - 1]) // 2)
        return L
    end
end

# Horizontal-strip sum Σ_{λ/μ horizontal strip} (-1)^{|λ/μ|} o_μ[R]
function _hstrip_universal(sm::_SchurMemo{S}, λ::Vector{Int}) where {S}
    out = _VRep{S}()
    ℓ = length(λ)
    function rec(i, μ)
        if i > ℓ
            sgn = isodd(sum(λ) - sum(μ)) ? -1 : 1
            _vadd!(out, _universal(sm, copy(μ), 1), sgn)
            return
        end
        lo = i < ℓ ? λ[i + 1] : 0
        for m in lo:λ[i]
            push!(μ, m)
            rec(i + 1, μ)
            pop!(μ)
        end
    end
    rec(1, Int[])
    return out
end

"""
    _plethysm_branch(irrep::Irrep, e::Embedding) -> _VRep

Restriction of an irrep of a classical algebra through `e`, by plethysm of the
restricted defining representation (see the file header).
"""
function _plethysm_branch(irrep::Irrep, e::Embedding)
    g = e.source
    H = _as_product(e.target)
    ring = _HRing(H)
    S = flat_eltype(H)
    ws = [Vector{S}(project(e, v)) for v in _e_basis(g)]
    L = _e_coords(g, irrep.dynkin_labels)
    n = g.rank
    neg = [S.(-w) for w in ws]
    if g.series === :A
        W = ws
        M = ones(BigInt, length(ws))
        λ = filter(>(0), Int.(L))
        return _schur(_SchurMemo(ring, W, M), λ)
    end
    W = vcat(ws, neg)
    g.series === :B && push!(W, zeros(S, ring.lay.n))
    sm = _SchurMemo(ring, W, ones(BigInt, length(W)))
    if g.series === :C
        return _universal(sm, Int.(L), -1)
    end
    spin = !isinteger(L[1])
    if g.series === :B
        spin || return _universal(sm, Int.(L), 1)
        λ = Int.(L .- 1 // 2)
        return _dirac_times(ring, e, ws, W, _hstrip_universal(sm, λ))
    end
    # D_n
    Ln = L[n]
    λ = Int[Int(x - (spin ? 1 // 2 : 0)) for x in L[1:(n - 1)]]
    push!(λ, Int(abs(Ln) - (spin ? 1 // 2 : 0)))
    if !spin && Ln == 0
        return _universal(sm, λ, 1)
    end
    if spin
        Ssum = _dirac_times(ring, e, ws, W, _hstrip_universal(sm, λ))
        if any(iszero, ws)
            # a zero weight wᵢ makes ∏(x^{wᵢ/2} - x^{-wᵢ/2}) vanish: L and L̄ restrict alike
            Diff = _VRep{S}()
        else
            Wm, Mm = _half_product(ring, ws, -1)
            W1 = vcat(W, [zeros(S, ring.lay.n)])
            sm1 = _SchurMemo(ring, W1, ones(BigInt, length(W1)))
            Diff = _vtimes(ring, _universal(sm1, λ, 1), Wm, Mm)
        end
    else
        Ssum = _universal(sm, λ, 1)
        Diff = if any(iszero, ws)
            _VRep{S}()
        else
            Wm, Mm = _half_product(ring, [2 .* w for w in ws], -1)
            _vtimes(ring, _universal(sm, λ .- 1, -1), Wm, Mm)
        end
    end
    out = copy(Ssum)
    _vadd!(out, Diff, Ln > 0 ? 1 : -1)
    for (k, v) in out
        q, r = divrem(v, 2)
        r == 0 || error("Odd multiplicity in the so(2n) chirality split (internal error)")
        out[k] = q
    end
    return out
end

# Flattened highest weight ⇒ ProductIrrep
function _flat_to_irrep(H::ProductAlgebra, lay::_Layout, v::AbstractVector)
    fs = Any[]
    for (j, f) in enumerate(lay.factors)
        rg = lay.ranges[j]
        if f isa LieAlgebra
            push!(fs, Irrep(f, Int[_to_int(v[k]) for k in rg]))
        else
            push!(fs, U1Irrep(f, v[first(rg)]))
        end
    end
    return ProductIrrep(H, Tuple(fs))
end

function _decompose_plethysm(R::Irrep, e::Embedding)
    _src_check(e, R)
    H = _as_product(e.target)
    lay = _layout(H)
    X = _plethysm_branch(R, e)
    d = Dict{ProductIrrep, BigInt}()
    for (v, m) in X
        iszero(m) && continue
        m < 0 && error("Negative multiplicity in plethysm branching (internal error)")
        P = _flat_to_irrep(H, lay, v)
        d[P] = get(d, P, big(0)) + m
    end
    Y = _product_rep(H, d)
    dimension(Y) == dimension(R) || error("Plethysm branching of $R through $e lost states (internal error)")
    return Y
end

_decompose_plethysm(R::ProductIrrep, e::Embedding) = _decompose_plethysm(R.factors[1], e)

function _decompose_plethysm(R::Rep, e::Embedding)
    H = _as_product(e.target)
    total = ProductRep(H)
    for (r, m) in R.components
        iszero(m) && continue
        m < 0 && error("method = :plethysm needs a genuine (non-virtual) representation")
        total = total + big(m) * _decompose_plethysm(r, e)
    end
    return total
end

_decompose_plethysm(R::ProductRep, e::Embedding) =
    _decompose_plethysm(_to_simple_rep(e.source, R), e)

# :auto — the plethysm route pays off when the subalgebra has much smaller rank (its
# cost depends on characters of H only), or when the irrep is too large to list
# its weights; otherwise projecting the weights is faster.
function _prefer_plethysm(R, e::Embedding)
    _is_classical(e.source) || return false
    R isa Union{Irrep, Rep} || return false
    rG = e.source.rank
    rH = _layout(_as_product(e.target)).n
    return 2 * rH <= rG || big(dimension(R)) > big(10)^7
end
