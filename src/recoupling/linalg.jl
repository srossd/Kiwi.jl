# Arithmetic and small dense linear algebra for the recoupling code.
#
# All constructions in `recoupling/` are written once, generically over the scalar
# type `T`.  Three kinds of `T` are used:
#
#   * `Float64` / `BigFloat`  — orthonormal bases, the default numerical path;
#   * `Rational{BigInt}`      — exact arithmetic in an unnormalised basis;
#   * `Fp{P}`                 — arithmetic modulo a prime `P`, used to decide linear
#                               independence exactly and for the multi-modular path.
#
# The routines below dispatch on whether `T` is a floating-point type (use LAPACK,
# tolerances) or an exact field (fraction-free decisions, nonzero pivots).

# ---------------------------------------------------------------------------
# Prime field
# ---------------------------------------------------------------------------

"""
    Fp{P} <: Number

Element of the prime field ℤ/Pℤ, `P < 2^62`, stored as an `Int64` in `0:P-1`.
"""
struct Fp{P} <: Number
    v::Int64
    Fp{P}(v::Int64, ::Val{:raw}) where {P} = new{P}(v)
end

Fp{P}(x::Integer) where {P} = Fp{P}(Int64(mod(x, P)), Val(:raw))
Fp{P}(x::Rational) where {P} = Fp{P}(numerator(x)) / Fp{P}(denominator(x))
Fp{P}(x::Fp{P}) where {P} = x

Base.zero(::Type{Fp{P}}) where {P} = Fp{P}(Int64(0), Val(:raw))
Base.one(::Type{Fp{P}}) where {P} = Fp{P}(Int64(1), Val(:raw))
Base.zero(::Fp{P}) where {P} = zero(Fp{P})
Base.one(::Fp{P}) where {P} = one(Fp{P})
Base.iszero(a::Fp) = a.v == 0
Base.:(==)(a::Fp{P}, b::Fp{P}) where {P} = a.v == b.v
Base.hash(a::Fp{P}, h::UInt) where {P} = hash(a.v, hash(P, h))

function Base.:+(a::Fp{P}, b::Fp{P}) where {P}
    s = a.v + b.v
    return Fp{P}(s >= P ? s - P : s, Val(:raw))
end
function Base.:-(a::Fp{P}, b::Fp{P}) where {P}
    s = a.v - b.v
    return Fp{P}(s < 0 ? s + P : s, Val(:raw))
end
Base.:-(a::Fp{P}) where {P} = Fp{P}(a.v == 0 ? Int64(0) : P - a.v, Val(:raw))
Base.:*(a::Fp{P}, b::Fp{P}) where {P} = Fp{P}(Int64(mod(Int128(a.v) * b.v, P)), Val(:raw))
function Base.inv(a::Fp{P}) where {P}
    iszero(a) && throw(DivideError())
    r = Int128(1); x = Int128(a.v); e = P - 2
    while e > 0
        isodd(e) && (r = mod(r * x, P))
        x = mod(x * x, P)
        e >>= 1
    end
    return Fp{P}(Int64(r), Val(:raw))
end
Base.:/(a::Fp{P}, b::Fp{P}) where {P} = a * inv(b)
Base.promote_rule(::Type{Fp{P}}, ::Type{<:Integer}) where {P} = Fp{P}
Base.convert(::Type{Fp{P}}, x::Integer) where {P} = Fp{P}(x)
Base.show(io::IO, a::Fp{P}) where {P} = print(io, a.v, " mod ", P)

# Deterministic Miller–Rabin for 64-bit integers
function _isprime64(n::Int64)
    n < 2 && return false
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
        n % p == 0 && return n == p
    end
    d = n - 1; s = 0
    while iseven(d); d >>= 1; s += 1; end
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
        x = powermod(Int128(a), d, Int128(n))
        (x == 1 || x == n - 1) && continue
        composite = true
        for _ in 1:(s - 1)
            x = mod(x * x, n)
            if x == n - 1
                composite = false
                break
            end
        end
        composite && return false
    end
    return true
end

"""
    _primes_below(bound, k) -> Vector{Int64}

The `k` largest primes below `bound` (used for the multi-modular path).
"""
function _primes_below(bound::Int64, k::Int)
    out = Int64[]
    n = isodd(bound) ? bound - 2 : bound - 1
    while length(out) < k
        _isprime64(n) && push!(out, n)
        n -= 2
    end
    return out
end

const _P61 = Int64(2)^61 - 1          # Mersenne prime, used for exact selection

# ---------------------------------------------------------------------------
# Field-generic helpers
# ---------------------------------------------------------------------------

_isfloat(::Type{T}) where {T} = T <: AbstractFloat

"""
    _is_negligible(x, ref, T)

Exact types: `x == 0`.  Floating types: `|x| ≤ tol · max(|ref|, 1)`.
"""
@inline _is_negligible(x, ref, ::Type{T}) where {T} =
    _isfloat(T) ? abs(x) <= _tol(T) * max(abs(ref), one(T)) : iszero(x)

_tol(::Type{Float64}) = 1e-9
_tol(::Type{BigFloat}) = BigFloat(10)^(-precision(BigFloat) ÷ 5)
_tol(::Type{T}) where {T} = zero(T)

"""
    _greedy_select(G, T) -> Vector{Int}

Indices of a maximal linearly independent prefix-greedy subset of a family of
vectors with Gram matrix `G`: vector `j` is taken iff it is independent of the
vectors taken before it.  Uses symmetric Gaussian elimination (Schur complements).
"""
function _greedy_select(G::AbstractMatrix{T}) where {T}
    n = size(G, 1)
    W = Matrix{T}(G)
    sel = Int[]
    for j in 1:n
        d = W[j, j]
        if _is_negligible(d, G[j, j], T)
            continue
        end
        push!(sel, j)
        # eliminate column j from the later rows/columns
        for k in (j + 1):n
            f = W[k, j] / d
            iszero(f) && continue
            for l in (j + 1):n
                W[k, l] -= f * W[j, l]
            end
        end
    end
    return sel
end

"""
    _aux_basis(G, m) -> Y

For the Gram matrix `G` (n × n, rank `m`) of a family of vectors, their coordinates
`Y` (m × n, `YᵀY ≈ G`) in a well-conditioned orthonormal basis of their span.

LAPACK floats use the eigenbasis, computed by divide and conquer: Julia's default
symmetric eigensolver (MRRR, `syevr`) can return eigenvectors that are far from
orthogonal for clustered eigenvalues (2e-5 for a degenerate pair in so(9)), which
would corrupt the module.  Other floats (`BigFloat`) use pivoted Cholesky.
"""
function _aux_basis(G::AbstractMatrix{T}, m::Int) where {T <: Union{Float32, Float64}}
    values, vectors = _symeig_divide_and_conquer(G)
    n = size(G, 1)
    idx = n:-1:(n - m + 1)                       # eigenvalues come in ascending order
    λ = values[idx]
    _check_aux_rank(λ[end], λ[1], (n - m >= 1) ? values[n - m] : zero(T), m, T)
    return Diagonal(sqrt.(λ)) * transpose(vectors[:, idx])
end

# (eigenvalues in ascending order, eigenvectors) of a real symmetric matrix by divide
# and conquer (LAPACK syevd); the `alg` keyword of `eigen` needs Julia 1.12
function _symeig_divide_and_conquer(G::AbstractMatrix{T}) where {T <: Union{Float32, Float64}}
    try
        @static if VERSION >= v"1.12.0-"
            E = eigen(Symmetric(G); alg = LinearAlgebra.DivideAndConquer())
            return E.values, E.vectors
        elseif isdefined(LinearAlgebra.LAPACK, :syevd!)
            return LinearAlgebra.LAPACK.syevd!('V', 'U', Matrix{T}(G))
        end
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()   # no convergence: fall through
    end
    return LinearAlgebra.LAPACK.syev!('V', 'U', Matrix{T}(G))   # QR iteration, also accurate
end
function _aux_basis(G::AbstractMatrix{T}, m::Int) where {T <: AbstractFloat}
    n = size(G, 1)
    A = Matrix{T}(G)
    Y = zeros(T, m, n)
    d = [A[j, j] for j in 1:n]
    used = falses(n)
    first_pivot = zero(T)
    for t in 1:m
        j = 0; best = -one(T)
        for l in 1:n
            !used[l] && d[l] > best && (best = d[l]; j = l)
        end
        t == 1 && (first_pivot = best)
        _check_aux_rank(best, first_pivot, zero(T), m, T)
        used[j] = true
        s = sqrt(best)
        for l in 1:n
            Y[t, l] = A[j, l] / s
        end
        for l in 1:n, c in 1:n
            A[l, c] -= Y[t, l] * Y[t, c]
        end
        for l in 1:n
            d[l] = A[l, l]
        end
    end
    return Y
end

struct _AuxRankError <: Exception
    msg::String
end
Base.showerror(io::IO, e::_AuxRankError) = print(io, e.msg)

_check_aux_rank(λm, λ1, λnext, m, ::Type{T}) where {T} =
    λm > _tol(T) * max(λ1, one(T)) ||
        throw(_AuxRankError("candidate Gram matrix has numerical rank below the multiplicity $m " *
                            "(pivot $λm vs largest $λ1)"))

"""
    _confident_greedy_select(Z, m) -> Union{Vector{Int}, Nothing}

Floating-point greedy selection on the columns of `Z` (a column is taken iff it is
independent of the columns taken before it), returned only when the decision is
unambiguous: exactly `m` columns taken, each with a squared relative residual
sin²θ > 1e-6 against the earlier ones, and every skipped column with sin²θ < 1e-12
(or negligible norm).  Otherwise `nothing`, and the caller decides exactly.
"""
function _confident_greedy_select(Z::AbstractMatrix{T}, m::Int) where {T <: AbstractFloat}
    n = size(Z, 2)
    # symmetric Gaussian elimination (Schur complements), keeping the original norms
    W = Matrix{T}(transpose(Z) * Z)
    norms = [W[j, j] for j in 1:n]
    scale = maximum(norms; init = zero(T))
    sel = Int[]
    for j in 1:n
        d = W[j, j]
        if norms[j] <= 1e-20 * scale
            continue                     # (numerically) zero candidate
        end
        r = d / norms[j]
        if r > 1e-6
            push!(sel, j)
        elseif r < 1e-12
            continue
        else
            return nothing               # ambiguous
        end
        for k in (j + 1):n
            f = W[k, j] / d
            iszero(f) && continue
            for l in (j + 1):n
                W[k, l] -= f * W[j, l]
            end
        end
    end
    return length(sel) == m ? sel : nothing
end

"""
    _solve(A, B) -> X

Solve `A X = B` for square nonsingular `A`.
"""
_solve(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T <: AbstractFloat} = A \ B
function _solve(A::AbstractMatrix{T}, B::AbstractMatrix{T}) where {T}
    n = size(A, 1)
    M = hcat(Matrix{T}(A), Matrix{T}(B))
    m = size(M, 2)
    for c in 1:n
        p = findfirst(r -> !iszero(M[r, c]), c:n)
        p === nothing && error("singular matrix in exact solve",
                               T <: Fp ? " (the prime $(T.parameters[1]) divides a Gram determinant; use another prime)" : "")
        p += c - 1
        if p != c
            M[c, :], M[p, :] = M[p, :], M[c, :]
        end
        piv = inv(M[c, c])
        for l in c:m
            M[c, l] *= piv
        end
        for r in 1:n
            r == c && continue
            f = M[r, c]
            iszero(f) && continue
            for l in c:m
                M[r, l] -= f * M[c, l]
            end
        end
    end
    return M[:, (n + 1):m]
end

"""
    _rref!(M) -> pivots

Reduced row echelon form in place (exact fields), returning the pivot columns.
"""
function _rref!(M::AbstractMatrix{T}) where {T}
    nr, nc = size(M)
    pivots = Int[]
    r = 1
    for c in 1:nc
        r > nr && break
        p = findfirst(i -> !iszero(M[i, c]), r:nr)
        p === nothing && continue
        p += r - 1
        if p != r
            for l in 1:nc
                M[r, l], M[p, l] = M[p, l], M[r, l]
            end
        end
        piv = inv(M[r, c])
        for l in c:nc
            M[r, l] *= piv
        end
        for i in 1:nr
            i == r && continue
            f = M[i, c]
            iszero(f) && continue
            for l in c:nc
                M[i, l] -= f * M[r, l]
            end
        end
        push!(pivots, c)
        r += 1
    end
    return pivots
end

"""
    _nullspace(A) -> Matrix

Basis of the right null space of `A` (columns).  Exact fields: the standard basis
attached to the reduced row echelon form.  Floats: orthonormal, from the SVD, or from a
pivoted QR of `Aᵀ` for types without a LAPACK SVD (`BigFloat`).
"""
function _nullspace(A::AbstractMatrix{T}) where {T <: AbstractFloat}
    m, n = size(A)
    (m == 0 || n == 0) && return Matrix{T}(I, n, n)
    F = qr(Matrix{T}(transpose(A)), ColumnNorm())
    d = abs.(diag(F.R))
    tol = _tol(T) * max(1, maximum(d))
    r = count(>(tol), d)
    return (F.Q * Matrix{T}(I, n, n))[:, (r + 1):n]
end
function _nullspace(A::AbstractMatrix{T}) where {T <: Union{Float32, Float64}}
    m, n = size(A)
    (m == 0 || n == 0) && return Matrix{T}(I, n, n)
    F = _svd(Matrix(A); full = true)
    tol = _tol(T) * max(1, maximum(F.S; init = zero(T)))
    r = count(>(tol), F.S)
    return Matrix(F.V[:, (r + 1):n])
end
function _nullspace(A::AbstractMatrix{T}) where {T}
    m, n = size(A)
    m == 0 && return Matrix{T}(I, n, n)
    M = Matrix{T}(A)
    piv = _rref!(M)
    free = setdiff(1:n, piv)
    Z = zeros(T, n, length(free))
    for (k, f) in enumerate(free)
        Z[f, k] = one(T)
        for (r, p) in enumerate(piv)
            Z[p, k] = -M[r, f]
        end
    end
    return Z
end

"""
    _left_inverse(A) -> L

A left inverse (`L * A = I`) of a matrix with full column rank.  On a consistent
system `A X = B` every left inverse gives the same `X = L B`.
"""
function _left_inverse(A::AbstractMatrix{T}) where {T <: AbstractFloat}
    m, n = size(A)
    n == 0 && return zeros(T, 0, m)
    # Thin QR, A = QR: for full column rank pinv(A) = (AᵀA)⁻¹Aᵀ = R⁻¹Qᵀ, the same left
    # inverse, without an iterative SVD (LAPACK's gesdd, used by pinv, occasionally
    # fails to converge: LAPACKException(1) in E₆ and E₇ F-symbols).
    if m >= n
        F = qr(Matrix{T}(A))
        R = UpperTriangular(Matrix{T}(F.R))
        d = abs.(diag(R))
        if minimum(d) > eps(T) * max(m, n) * maximum(d)
            return R \ Matrix{T}(transpose(Matrix{T}(F.Q)))
        end
    end
    # numerically rank-deficient (should not happen for the matrices used here):
    # the pseudo-inverse, with a robust SVD
    S = _svd(Matrix{T}(A))
    tol = eps(T) * max(m, n) * maximum(S.S; init = zero(T))
    Sinv = [s > tol ? inv(s) : zero(T) for s in S.S]
    return S.V * Diagonal(Sinv) * S.U'
end

"""
    _svd(A; full = false)

`svd(A; full)`, retrying with the QR-iteration algorithm (LAPACK gesvd) when the
default divide-and-conquer algorithm (gesdd) fails to converge, which it occasionally
does on matrices that are not otherwise problematic.
"""
function _svd(A::AbstractMatrix{T}; full::Bool = false) where {T <: Union{Float32, Float64}}
    try
        return svd(A; full)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        return svd(A; full, alg = LinearAlgebra.QRIteration())
    end
end
_svd(A::AbstractMatrix; full::Bool = false) = svd(A; full)
function _left_inverse(A::AbstractMatrix{T}) where {T}
    m, n = size(A)
    n == 0 && return zeros(T, 0, m)
    M = Matrix{T}(transpose(A))
    rows = _rref!(M)                      # independent rows of A
    length(rows) == n || error("matrix does not have full column rank")
    L = zeros(T, n, m)
    L[:, rows] = _solve(Matrix{T}(A[rows, :]), Matrix{T}(I, n, n))
    return L
end

"""
    _right_inverse(S) -> R

A right inverse (`S * R = I`) of a matrix with full row rank.
"""
_right_inverse(S::AbstractMatrix{T}) where {T} = Matrix{T}(transpose(_left_inverse(transpose(S))))
