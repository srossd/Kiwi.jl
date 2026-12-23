# Real forms acting on explicit modules: the Cartan involution, the generators of g_ℝ and
# the complex-conjugation maps.  See src/real_forms.jl for the setup: θ(Eᵢ) = sᵢ E_τ(i).
#
# Conventions
# -----------
# * Θ_λ : V_λ → V_τλ is the map with Θ ρ_λ(X) = ρ_τλ(θX) Θ that sends the highest-weight basis vector
#   to the highest-weight basis vector.  From Θ Fᵢ v = sᵢ F_τ(i) Θ v it is real and unitary, and
#   rational in the exact bases.  Θ_τλ Θ_λ = 1, since θ² = 1.
# * V̄_λ has the basis ēᵢ and the action v̄ ↦ conj(ρ_λ(X) v) of X ∈ g_ℝ.  Extended linearly to g_ℂ
#   it is X ↦ −ρ_λ(θX)ᵀ in an orthonormal basis, the dual composed with θ.  The 2j symbol
#   gives the isomorphism Z_λᵀ : (dual of V_λ) → V_λ*, hence
#
#       M_λ = Θ_λ* Z_λᵀ : V̄_λ → V_τλ*.
#
# Matrices on irreps of a product algebra are Kronecker products over the factors, in order, with
# the index of the last factor running fastest (as LinearAlgebra.kron, and as in TensorKitSectors).

# ---------------------------------------------------------------------------
# Cartan involution
# ---------------------------------------------------------------------------

# Θ : V_λ → V_τλ for a simple algebra, built down from the highest weight
function _theta(r::Irrep, τ::Vector{Int}, painted::Vector{Int}, ::Type{T}) where {T}
    M = irrep_module(r; T)
    ws = M.ws
    n = length(τ)
    if τ == 1:n
        # (−1)^(number of lowerings with painted nodes)
        parity = zeros(Int, length(ws))
        for k in 2:length(ws)
            i = findfirst(!iszero, view(ws.up, :, k))
            parity[k] = parity[ws.up[i, k]] + (i in painted)
        end
        return spdiagm(T[iseven(parity[k]) ? 1 : -1 for k in eachindex(parity) for _ in 1:ws.mult[k]])
    end
    M′ = irrep_module(Irrep(r.algebra, r.dynkin_labels[τ]); T)
    ws′ = M′.ws
    s(i) = i in painted ? -one(T) : one(T)
    blocks = Vector{Matrix{T}}(undef, length(ws))
    blocks[1] = ones(T, 1, 1)
    image = [ws′.index[w[τ]] for w in ws.weights]
    for k in 2:length(ws)
        # Θ [F₁ F₂ …] = [s₁ F_τ(1) Θ, s₂ F_τ(2) Θ, …]
        B = reduce(hcat, [s(i) * (M′.F[τ[i], image[k]] * blocks[ws.up[i, k]]) for i in 1:n if ws.up[i, k] != 0])
        blocks[k] = B * _lower_right_inverse(M, k)
    end
    Is, Js, Vs = Int[], Int[], T[]
    for (k, B) in enumerate(blocks), J in CartesianIndices(B)
        push!(Is, ws′.offset[image[k]] + J[1]); push!(Js, ws.offset[k] + J[2]); push!(Vs, B[J])
    end
    return sparse(Is, Js, Vs, dimension(M′), dimension(M))
end

_factors(R::Irrep) = (R,)
_factors(R::ProductIrrep) = R.factors

# positions of the basis vectors of V₁ ⊗ V₂ ⊗ … in the basis of V_order[1] ⊗ V_order[2] ⊗ …
# (last factor fastest in both)
function _reorder(dims::Vector{Int}, order::Vector{Int})
    n = length(dims)
    A = reshape(collect(1:prod(dims)), reverse(dims)...)               # dimension n+1−i is factor i
    return vec(permutedims(A, [n + 1 - order[n + 1 - j] for j in 1:n]))
end

"""
    cartan_involution(rf::RealForm, R; T = Float64) -> SparseMatrixCSC

The Cartan involution of the real form `rf` on the irrep `R`: the matrix `Θ` with
`Θ ρ(X) = ρ(θX) Θ`, normalized to fix the highest-weight vector.  In an orthonormal basis it is
orthogonal, and `Θ² = 1`.

* If θ is inner, `Θ` is diagonal, with entries ±1.  It is `exp(iπx)`, for the coweight x with
  `θ = exp(iπ ad x)`, up to a phase.
* If θ is outer it exchanges irreps whose Dynkin labels are related by the diagram automorphism τ.
  Then `Θ` maps `V_R` to `V_τR`, and `ρ(θX)` above is taken in `V_τR`.

Because of the normalization, `Θ` on the adjoint irrep is θ itself only up to a sign, −1 if the highest root
vector lies in p.

Bases and scalar types `T` are those of [`irrep_module`](@ref).  For a product algebra the basis is
the Kronecker product of the bases of the factors, the last one running fastest.
"""
function cartan_involution(rf::RealForm, R::AbstractIrrep; T::Type = Float64)
    _check_irrep(rf, R)
    rs = _factors(R)
    maps = map(rf.parts) do (f, idx)
        f.complex || return _theta(rs[idx[1]], f.involution, f.painted, T)
        d1, d2 = (Int(dimension(rs[i])) for i in idx)
        # v₁ ⊗ v₂ ↦ v₂ ⊗ v₁
        return sparse([(j - 1) * d1 + i for i in 1:d1 for j in 1:d2], 1:(d1 * d2), ones(T, d1 * d2))
    end
    Θ = reduce(kron, maps)
    order = reduce(vcat, [idx for (_, idx) in rf.parts])
    issorted(order) && return Θ
    from = _reorder([Int(dimension(r)) for r in rs], order)
    to = _reorder([Int(dimension(r)) for r in _factors(_twist(rf, R))], order)
    return Θ[invperm(to), invperm(from)]
end

# ---------------------------------------------------------------------------
# Generators
# ---------------------------------------------------------------------------

# (i, N) for each positive root β that is not simple: E_β = [Eᵢ, E_{β−αᵢ}]/N, with N = r + 1 and r the largest
# number such that β − αᵢ − rαᵢ is a root.  Then [E_β, E_β†] = H_β.
function _root_recursion(g::LieAlgebra)
    roots = algebra_data(g).pos_roots_simple
    index = Dict(β => k for (k, β) in enumerate(roots))
    e(i) = [Int(i == j) for j in 1:g.rank]
    return map(roots) do β
        sum(β) == 1 && return (findfirst(==(1), β), 0, 0)
        i = findfirst(i -> haskey(index, β - e(i)), 1:g.rank)
        N = 1
        while haskey(index, β - (N + 1) * e(i))
            N += 1
        end
        return (i, index[β - e(i)], N)
    end
end

# E_β for all positive roots, from the matrices of the Eᵢ, permuted by τ
function _raising_operators(E::Vector{S}, recursion, τ = eachindex(E)) where {S}
    out = S[]
    for (i, k, N) in recursion
        A = E[τ[i]]
        push!(out, k == 0 ? A : (A * out[k] - out[k] * A) ./ eltype(S)(N))
    end
    return out
end

# For the diagram automorphism τ: (the index of τβ, the sign ε) with E_β ↦ ε E_τβ, for all positive roots β.
function _twisted_roots(g::LieAlgebra, τ::Vector{Int})
    return _memo((:twisted_roots, g, τ)) do
        roots = algebra_data(g).pos_roots_simple
        index = Dict(β => k for (k, β) in enumerate(roots))
        τ == 1:g.rank && return [(k, 1) for k in eachindex(roots)]
        E = generators(Irrep(g, [Int(i == 1) for i in 1:g.rank]))[1]     # any faithful irrep
        recursion = _root_recursion(g)
        X, Y = _raising_operators(E, recursion), _raising_operators(E, recursion, τ)
        return map(eachindex(roots)) do k
            j = index[roots[k][τ]]
            (j, dot(Y[k], X[j]) > 0 ? 1 : -1)
        end
    end::Vector{Tuple{Int, Int}}
end

# The basis iHⱼ, E_β − F_β, i(E_β + F_β) of the compact form
function _compact_basis(r::Irrep, ::Type{T}) where {T}
    E, F, H = generators(r; T)
    recursion = _root_recursion(r.algebra)
    Es = _raising_operators(E, recursion)
    # [F_β′, Fᵢ] is the transpose of [Eᵢ, E_β′]
    Fs = typeof(F)()
    for (i, k, N) in recursion
        push!(Fs, k == 0 ? F[i] : (Fs[k] * F[i] - F[i] * Fs[k]) ./ T(N))
    end
    im_ = Complex{T}(0, 1)
    return (cartan = [im_ * h for h in H], re = [Complex{T}.(e - f) for (e, f) in zip(Es, Fs)],
            im = [im_ * (e + f) for (e, f) in zip(Es, Fs)])
end

# Bases of g_ℝ ∩ k and g_ℝ ∩ p: the compact generators u with θu = u, and i·u for those with θu = −u
function _split_basis(f::_SimpleForm, r::Irrep, ::Type{T}) where {T}
    u = _compact_basis(r, T)
    im_ = Complex{T}(0, 1)
    k, p = SparseMatrixCSC{Complex{T}, Int}[], SparseMatrixCSC{Complex{T}, Int}[]
    # θ xs[i] = sign · xs[j], for (j, sign) = images[i]
    function split!(xs, images)
        for (i, (j, s)) in enumerate(images)
            j < i && continue
            if j == i
                s == 1 ? push!(k, xs[i]) : push!(p, im_ * xs[i])
            else
                push!(k, xs[i] + s * xs[j]); push!(p, im_ * (xs[i] - s * xs[j]))
            end
        end
    end
    roots = algebra_data(f.algebra).pos_roots_simple
    images = [(j, ε * (iseven(sum(β[f.painted]; init = 0)) ? 1 : -1))
              for ((j, ε), β) in zip(_twisted_roots(f.algebra, f.involution), roots)]
    split!(u.cartan, [(j, 1) for j in f.involution])
    split!(u.re, images)
    split!(u.im, images)
    return k, p
end

"""
    generators(rf::RealForm, R; T = Float64) -> (k, p)

Matrices of a basis of the real Lie algebra `rf` on the irrep `R` of its complexification: `k` spans
the maximal compact subalgebra and `p` its complement.  They are sparse matrices with scalar type
`Complex{T}`, in the basis of [`irrep_module`](@ref) (for a product algebra, the Kronecker product of
these, the last factor running fastest).

* The elements of `k` are anti-Hermitian and those of `p` Hermitian, for the invariant Hermitian form of
  the compact form.  For the exact, not orthonormal bases of `T = Rational{BigInt}` this refers
  to the Gram matrix.
* Real linear combinations of `k` and `p` close under the commutator, with
  `[k, k] ⊂ k`, `[k, p] ⊂ p`, `[p, p] ⊂ k`.
* The basis is the same for every `R`, so the structure constants are too.  Its elements are
  combinations of `iHⱼ`, `E_β − F_β` and `i(E_β + F_β)`, for the positive roots β, with an additional
  factor i in `p`.

```julia
so31 = RealForm(SU(2) × SU(2), :so31)
J, K = generators(so31, (SU(2) × SU(2))([1], [0]))     # rotations iσ and boosts ±σ of a Weyl spinor
```
"""
function generators(rf::RealForm, R::AbstractIrrep; T::Type = Float64)
    _check_irrep(rf, R)
    rs = _factors(R)
    dims = [Int(dimension(r)) for r in rs]
    one_(d) = sparse(Complex{T}(1) * I, d, d)
    on_factor(X, i) = kron(one_(prod(dims[1:(i - 1)])), X, one_(prod(dims[(i + 1):end])))
    k, p = SparseMatrixCSC{Complex{T}, Int}[], SparseMatrixCSC{Complex{T}, Int}[]
    for (f, idx) in rf.parts
        if f.complex
            us, vs = (reduce(vcat, values(_compact_basis(rs[i], T))) for i in idx)
            for (u, v) in zip(us, vs)
                a, b = on_factor(u, idx[1]), on_factor(v, idx[2])
                push!(k, a + b); push!(p, Complex{T}(0, 1) * (a - b))
            end
        else
            kf, pf = _split_basis(f, rs[idx[1]], T)
            append!(k, [on_factor(X, idx[1]) for X in kf]); append!(p, [on_factor(X, idx[1]) for X in pf])
        end
    end
    return (k = k, p = p)
end

# ---------------------------------------------------------------------------
# Conjugation
# ---------------------------------------------------------------------------

# Gram matrix of the basis of V_R, and the raw 2j symbol (X, scale2) with Z = X·√scale2, for simple
# algebras and products
_gram(R::Irrep, ::Type{T}) where {T} = sparse(_full_gram(irrep_module(R; T)))
_gram(R::ProductIrrep, ::Type{T}) where {T} = reduce(kron, [_gram(r, T) for r in R.factors])

function _raw_twoj(R::Irrep, ::Type{T}) where {T}
    z = twoj(R; T, normalized = false)
    return sparse(z.X), T(dimension(R)) / z.norm2
end
function _raw_twoj(R::ProductIrrep, ::Type{T}) where {T}
    zs = [_raw_twoj(r, T) for r in R.factors]
    return reduce(kron, first.(zs)), prod(last.(zs))
end

# M = Θ_λ* Zᵀ = (first)·√(second), as a map between the module bases: v̄ ↦ Σᵢⱼ X[i, j] ⟨v, bᵢ⟩ Θ bⱼ
function _raw_conjugation(rf::RealForm, R::AbstractIrrep, ::Type{T}) where {T}
    X, scale2 = _raw_twoj(R, T)
    return cartan_involution(rf, conjugate(R); T) * transpose(X) * _gram(R, T), scale2
end

# The highest and lowest weight vectors of the module bases have norms that are integers (the basis is
# made of products of Fᵢ), so the normalization of M is rational.
_exact_sqrt(x::AbstractFloat) = sqrt(x)
function _exact_sqrt(x::Rational{BigInt})
    n, d = isqrt(numerator(x)), isqrt(denominator(x))
    n^2 // d^2 == x || error("√($x) is not rational (internal error)")
    return n // d
end
_exact_sqrt(x) = throw(ArgumentError("this function needs a floating-point type or T = Rational{BigInt}, not $(typeof(x))"))

"""
    conjugation_map(rf::RealForm, R; T = Float64) -> SparseMatrixCSC

The isomorphism from the complex conjugate `V̄_R` of the irrep `R` of `rf` to the irrep
[`conjugate`](@ref)`(rf, R)`: the real matrix `M` with

    M · conj(ρ_R(X)) = ρ_{conjugate(rf, R)}(X) · M      for X in the real algebra `rf`

(see [`generators`](@ref)`(rf, R)`).  So `v ↦ M · conj(v)` is an antilinear map commuting with `rf`.

`M = Θ · transpose(twoj(R))`, with `Θ` the [`cartan_involution`](@ref) on `conjugate(R)`.  For the compact form
it is `transpose(twoj(R))`.  `M` is orthogonal for floating-point `T`.  With `T = Rational{BigInt}` it is exact, in the
unnormalized bases of [`irrep_module`](@ref).
"""
function conjugation_map(rf::RealForm, R::AbstractIrrep; T::Type = Float64)
    _check_irrep(rf, R)
    M, scale2 = _raw_conjugation(rf, R, T)
    return _exact_sqrt(scale2) * M
end

"""
    hermitian_form(rf::RealForm, R; T = Float64) -> (form, signature)

The Hermitian form `⟨v, Θw⟩ = v† · form · w` on the irrep `R` that is invariant under the real
form `rf`: `X† · form + form · X = 0` for all `X` in [`generators`](@ref)`(rf, R)`.  Its
`signature` is `(p, q)`, the numbers of positive and negative eigenvalues.

It is unique up to a real factor, fixed here by giving the highest-weight vector norm 1.  It exists only if the
conjugate and the dual of `R` agree, `conjugate(rf, R) == conjugate(R)`, that is if θ maps `R` to itself; otherwise
an `ArgumentError` is thrown.  It is definite if `rf` is compact or `R` trivial.

```julia
hermitian_form(RealForm(SU(4), :su22), Irrep(SU(4), [1, 0, 0])).signature       # (2, 2)
```
"""
function hermitian_form(rf::RealForm, R::AbstractIrrep; T::Type = Float64)
    _check_irrep(rf, R)
    _twist(rf, R) == R || throw(ArgumentError(
        "$R has no invariant Hermitian form for $rf: its conjugate $(conjugate(rf, R)) is not its dual $(conjugate(R))"))
    Θ = cartan_involution(rf, R; T)
    t = _isfloat(T) ? round(Int, tr(Θ)) : Int(tr(Θ))
    d = size(Θ, 1)
    return (form = _gram(R, T) * Θ, signature = (div(d + t, 2), div(d - t, 2)))
end

"""
    real_structure(rf::RealForm, R; T = Float64) -> SparseMatrixCSC

For an irrep `R` with `conjugate(rf, R) == R`, the matrix `J` of the antilinear map `v ↦ J · conj(v)` of `V_R` that
commutes with the real form `rf`.  It satisfies `J · conj(J) = ±1`, the sign being
[`reality_type`](@ref)`(rf, R)`: `+1` for a real structure, whose fixed vectors form a real representation, and `-1` for a quaternionic one.

This is [`conjugation_map`](@ref)`(rf, R)`; for a complex irrep an `ArgumentError` is thrown.
"""
function real_structure(rf::RealForm, R::AbstractIrrep; T::Type = Float64)
    conjugate(rf, R) == R || throw(ArgumentError(
        "$R is a complex irrep of $rf: its conjugate is $(conjugate(rf, R))"))
    return conjugation_map(rf, R; T)
end
