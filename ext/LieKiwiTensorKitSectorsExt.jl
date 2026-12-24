module LieKiwiTensorKitSectorsExt

# LieKiwi irreps as TensorKitSectors.jl sectors.  All topological data are LieKiwi's,
# in the lowering basis with a floating-point scalar type `T`; see
# `recoupling/symbols.jl` for the conventions (which follow TensorKitSectors).

import LieKiwi
using LieKiwi: Irrep, LieAlgebra
using TensorKitSectors: TensorKitSectors, Sector, ProductSector, SectorValues, SectorSet, GenericFusion, UniqueFusion, Bosonic
import TensorKitSectors: Nsymbol, Fsymbol, Rsymbol, Asymbol, Bsymbol, dim, sqrtdim, invsqrtdim,
                         fusiontensor, dual, unit, ⊗, ⊠,
                         FusionStyle, BraidingStyle, sectorscalartype, fusionscalartype,
                         braidingscalartype, frobenius_schur_indicator, frobenius_schur_phase,
                         findindex, type_repr

"""
    LieIrrep{S, R, T} <: Sector

Irrep of the simple Lie algebra `LieAlgebra(S, R)` with Dynkin labels `labels`, whose
topological data have the floating-point scalar type `T`.
"""
struct LieIrrep{S, R, T} <: Sector
    labels::NTuple{R, Int}
end

_irrep(s::LieIrrep{S, R}) where {S, R} = Irrep(LieAlgebra(S, R), collect(s.labels))
_sector(::Type{I}, labels::AbstractVector{Int}) where {I <: LieIrrep} = I(Tuple(labels))

function _check_scalartype(::Type{T}) where {T}
    T <: AbstractFloat && isconcretetype(T) ||
        throw(ArgumentError("TensorKit sectors need a real floating-point scalar type, got $T"))
    return T
end

LieKiwi.tensorkit_sector(g::LieAlgebra; T::Type = Float64) =
    LieIrrep{g.series, g.rank, _check_scalartype(T)}
LieKiwi.tensorkit_sector(r::Irrep; T::Type = Float64) =
    LieKiwi.tensorkit_sector(r.algebra; T)(Tuple(r.dynkin_labels))
LieKiwi.Irrep(s::LieIrrep) = _irrep(s)

# printing that parses back (in any module where `LieKiwi` is bound)
_kwstring(::Type{Float64}) = ""
_kwstring(::Type{T}) where {T} = "; T = $T"
_typestring(::Type{LieIrrep{S, R, T}}) where {S, R, T} =
    "LieKiwi.tensorkit_sector(LieKiwi.LieAlgebra(:$S, $R)$(_kwstring(T)))"
Base.show(io::IO, ::Type{I}) where {S, R, T, I <: LieIrrep{S, R, T}} = print(io, _typestring(I))
type_repr(::Type{I}) where {S, R, T, I <: LieIrrep{S, R, T}} = _typestring(I)
Base.show(io::IO, s::LieIrrep{S, R, T}) where {S, R, T} =
    print(io, "LieKiwi.tensorkit_sector(LieKiwi.Irrep(LieKiwi.LieAlgebra(:$S, $R), ", collect(s.labels), ")",
          _kwstring(T), ")")

# enumeration of all irreps (Manhattan order of Dynkin labels)
Base.IteratorSize(::Type{SectorValues{I}}) where {I <: LieIrrep} = Base.IsInfinite()
Base.iterate(v::SectorValues{I}, i::Int = 1) where {I <: LieIrrep} = (v[i], i + 1)
function Base.getindex(::SectorValues{LieIrrep{S, R, T}}, i::Int) where {S, R, T}
    sz = ntuple(Returns(typemax(Int)), R)
    J = TensorKitSectors.manhattan_to_multidimensional_index(i, sz)
    return LieIrrep{S, R, T}(map(x -> x - 1, Tuple(J)))
end
function findindex(::SectorValues{LieIrrep{S, R, T}}, s::LieIrrep{S, R, T}) where {S, R, T}
    sz = ntuple(Returns(typemax(Int)), R)
    return TensorKitSectors.to_manhattan_index(map(x -> x + 1, s.labels), sz)
end
Base.isless(a::I, b::I) where {I <: LieIrrep} =
    isless(findindex(values(I), a), findindex(values(I), b))

unit(::Type{LieIrrep{S, R, T}}) where {S, R, T} = LieIrrep{S, R, T}(ntuple(Returns(0), R))
dual(s::I) where {I <: LieIrrep} = _sector(I, LieKiwi.conjugate(_irrep(s)).dynkin_labels)
dim(s::LieIrrep) = Int(LieKiwi.dimension(_irrep(s)))
sqrtdim(s::LieIrrep{S, R, T}) where {S, R, T} = sqrt(T(dim(s)))
invsqrtdim(s::LieIrrep{S, R, T}) where {S, R, T} = inv(sqrtdim(s))

FusionStyle(::Type{<:LieIrrep}) = GenericFusion()
BraidingStyle(::Type{<:LieIrrep}) = Bosonic()
sectorscalartype(::Type{LieIrrep{S, R, T}}) where {S, R, T} = T
fusionscalartype(::Type{LieIrrep{S, R, T}}) where {S, R, T} = T
braidingscalartype(::Type{LieIrrep{S, R, T}}) where {S, R, T} = T

function ⊗(a::I, b::I) where {I <: LieIrrep}
    labels = sort!([I(Tuple(l)) for l in keys(LieKiwi._fusion_rules(_irrep(a), _irrep(b)))])
    return SectorSet{I}(labels)
end

Nsymbol(a::I, b::I, c::I) where {I <: LieIrrep} = LieKiwi.nsymbol(_irrep(a), _irrep(b), _irrep(c))::Int
Fsymbol(a::I, b::I, c::I, d::I, e::I, f::I) where {S, R, T, I <: LieIrrep{S, R, T}} =
    LieKiwi.fsymbol(_irrep(a), _irrep(b), _irrep(c), _irrep(d), _irrep(e), _irrep(f); T)::Array{T, 4}
Rsymbol(a::I, b::I, c::I) where {S, R, T, I <: LieIrrep{S, R, T}} =
    LieKiwi.rsymbol(_irrep(a), _irrep(b), _irrep(c); T)::Matrix{T}
fusiontensor(a::I, b::I, c::I) where {S, R, T, I <: LieIrrep{S, R, T}} =
    LieKiwi.fusion_tensor(_irrep(a), _irrep(b), _irrep(c); T)::Array{T, 4}
frobenius_schur_indicator(s::LieIrrep) = LieKiwi.frobenius_schur_indicator(_irrep(s))::Int
frobenius_schur_phase(s::LieIrrep) = LieKiwi.onej(_irrep(s))::Int

# ---------------------------------------------------------------------------
# u(1) factors and products
# ---------------------------------------------------------------------------

"""
    LieU1Irrep <: Sector

Irrep of u(1) with an arbitrary rational charge.  (`TensorKitSectors.U1Irrep` only has
half-integer charges, which excludes e.g. the hypercharge 1/6.)
"""
struct LieU1Irrep <: Sector
    charge::Rational{Int}
end

LieKiwi.tensorkit_sector(::LieKiwi.U1; T::Type = Float64) = (_check_scalartype(T); LieU1Irrep)
function LieKiwi.tensorkit_sector(r::LieKiwi.U1Irrep; T::Type = Float64)
    q = r.charge
    if q isa LieKiwi.AffineCharge
        LieKiwi._is_constant(q) ||
            throw(ArgumentError("the charge $q is symbolic; `substitute` a number before using it as a sector"))
        q = q.offset
    end
    return LieKiwi.tensorkit_sector(r.algebra; T)(Rational{Int}(q))
end

Base.show(io::IO, ::Type{LieU1Irrep}) = print(io, "LieKiwi.tensorkit_sector(LieKiwi.U1())")
type_repr(::Type{LieU1Irrep}) = "LieKiwi.tensorkit_sector(LieKiwi.U1())"
Base.show(io::IO, s::LieU1Irrep) =
    print(io, "LieKiwi.tensorkit_sector(LieKiwi.U1Irrep(LieKiwi.U1(), ", s.charge, "))")

# Enumeration: 0, then ±p/q in lowest terms by increasing n = p + q (φ(n) values of p), then
# by p, the positive charge first.  Indices grow like n², unlike in a Calkin–Wilf enumeration.
const _COPRIME_COUNT = [0, 0]                    # [n] = number of p/q > 0 with p + q < n
const _COPRIME_LOCK = ReentrantLock()
_totient(n::Int) = count(p -> gcd(p, n) == 1, 1:(n - 1))
function _coprime_count(n::Int)
    lock(_COPRIME_LOCK) do
        while length(_COPRIME_COUNT) < n
            push!(_COPRIME_COUNT, last(_COPRIME_COUNT) + _totient(length(_COPRIME_COUNT)))
        end
        return _COPRIME_COUNT[n]
    end
end

Base.IteratorSize(::Type{SectorValues{LieU1Irrep}}) = Base.IsInfinite()
Base.iterate(v::SectorValues{LieU1Irrep}, i::Int = 1) = (v[i], i + 1)
function Base.getindex(v::SectorValues{LieU1Irrep}, i::Int)
    i < 1 && throw(BoundsError(v, i))
    i == 1 && return LieU1Irrep(0)
    k = i ÷ 2                                    # k-th positive charge
    n = 2
    while _coprime_count(n + 1) < k
        n += 1
    end
    k -= _coprime_count(n)
    p = 0
    while k > 0
        p += 1
        k -= gcd(p, n) == 1
    end
    return LieU1Irrep(iseven(i) ? p // (n - p) : -p // (n - p))
end
function findindex(::SectorValues{LieU1Irrep}, s::LieU1Irrep)
    iszero(s.charge) && return 1
    p = abs(numerator(s.charge)); n = p + denominator(s.charge)
    k = _coprime_count(n) + count(x -> gcd(x, n) == 1, 1:p)
    return 2k + (s.charge < 0)
end
_u1key(s::LieU1Irrep) = (p = abs(numerator(s.charge)); (iszero(p) ? 0 : p + denominator(s.charge), p, s.charge < 0))
Base.isless(a::LieU1Irrep, b::LieU1Irrep) = isless(_u1key(a), _u1key(b))
Base.hash(s::LieU1Irrep, h::UInt) = hash(s.charge, hash(:LieU1Irrep, h))

unit(::Type{LieU1Irrep}) = LieU1Irrep(0)
dual(s::LieU1Irrep) = LieU1Irrep(-s.charge)
dim(::LieU1Irrep) = 1
⊗(a::LieU1Irrep, b::LieU1Irrep) = (LieU1Irrep(a.charge + b.charge),)

FusionStyle(::Type{LieU1Irrep}) = UniqueFusion()
BraidingStyle(::Type{LieU1Irrep}) = Bosonic()
sectorscalartype(::Type{LieU1Irrep}) = Int
fusionscalartype(::Type{LieU1Irrep}) = Int
braidingscalartype(::Type{LieU1Irrep}) = Int

Nsymbol(a::LieU1Irrep, b::LieU1Irrep, c::LieU1Irrep) = c.charge == a.charge + b.charge
Fsymbol(a::I, b::I, c::I, d::I, e::I, f::I) where {I <: LieU1Irrep} =
    Int(Nsymbol(a, b, e) * Nsymbol(e, c, d) * Nsymbol(b, c, f) * Nsymbol(a, f, d))
Rsymbol(a::I, b::I, c::I) where {I <: LieU1Irrep} = Int(Nsymbol(a, b, c))
Asymbol(a::I, b::I, c::I) where {I <: LieU1Irrep} = Int(Nsymbol(a, b, c))
Bsymbol(a::I, b::I, c::I) where {I <: LieU1Irrep} = Int(Nsymbol(a, b, c))
fusiontensor(a::I, b::I, c::I) where {I <: LieU1Irrep} = fill(Int(Nsymbol(a, b, c)), (1, 1, 1, 1))
frobenius_schur_phase(::LieU1Irrep) = 1
frobenius_schur_indicator(s::LieU1Irrep) = Int(iszero(s.charge))

LieKiwi.tensorkit_sector(G::LieKiwi.ProductAlgebra; T::Type = Float64) =
    ProductSector{Tuple{map(g -> LieKiwi.tensorkit_sector(g; T), G.factors)...}}
LieKiwi.tensorkit_sector(r::LieKiwi.ProductIrrep; T::Type = Float64) =
    ProductSector(map(f -> LieKiwi.tensorkit_sector(f; T), r.factors))

# ---------------------------------------------------------------------------
# LieKiwi and TensorKit both export `⊗` and `⊠`.  Make either package's operators work on
# representations and on sectors, so that it does not matter which ones are in scope.
# ---------------------------------------------------------------------------

const _LieKiwiRep = Union{LieKiwi.AbstractIrrep, LieKiwi.Rep, LieKiwi.ProductRep}
⊗(a::_LieKiwiRep, b::_LieKiwiRep) = LieKiwi.:⊗(a, b)
⊠(a::LieKiwi.AbstractIrrep, b::LieKiwi.AbstractIrrep) = LieKiwi.:⊠(a, b)
LieKiwi.:⊗(a::Sector, b::Sector) = a ⊗ b
LieKiwi.:⊠(a::Sector, b::Sector) = a ⊠ b
LieKiwi.:⊠(a::Type{<:Sector}, b::Type{<:Sector}) = a ⊠ b

end # module
