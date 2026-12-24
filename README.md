<p align="center">
  <img src="docs/src/assets/logo.svg" alt="LieKiwi.jl logo: a kiwi pressing its foot against the screen, with a birdtrack diagram on its sole" width="260">
</p>

# LieKiwi.jl

[![CI](https://github.com/srossd/LieKiwi.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/srossd/LieKiwi.jl/actions/workflows/CI.yml)
[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://srossd.github.io/LieKiwi.jl/)

A Julia package for the representation theory of Lie algebras.  LieKiwi covers
irreps, characters, tensor products, plethysms and Weyl groups for every simple Lie
algebra.  It also handles products with u(1) factors, branching rules, real forms, and
explicit representation matrices with recoupling coefficients.  All computations are exact.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/srossd/LieKiwi.jl")
```

## Features at a glance

### Representations

```julia
using LieKiwi

a = Irrep(SU(3), [1, 1])                        # also SO(n), Sp(n), A_series(n), …, E_series(8)
dimension(a), quadratic_casimir(a), dynkin_index(a)   # (8, 3, 3)
dimension_label(Irrep(SU(3), [0, 2]))           # "6"
is_real(Irrep(SO(7), [0, 0, 1]))                # true: the spinor of so(7) is real
frobenius_schur_indicator(Irrep(SU(2), [1]))    # -1: pseudo-real
```

### Tensor products and plethysms

```julia
fund = Irrep(SU(3), [1, 0])
fund ⊗ conjugate(fund)                          # [0,0] ⊕ [1,1]
a ⊗ a                                           # [0,0] ⊕ [0,3] ⊕ 2 × [1,1] ⊕ [2,2] ⊕ [3,0]
symmetric_power(2, a)                           # [0,0] ⊕ [1,1] ⊕ [2,2]
plethysm(Irrep(E_series(6), [1, 0, 0, 0, 0, 0]), SymmetricIrrep([2, 1]))
# [0,0,0,0,0,1] ⊕ [1,0,0,0,1,0] ⊕ [1,1,0,0,0,0]
```

### Characters

```julia
χ = character(a)                                # all weights with multiplicities
dimension(χ), length(χ)                         # (8, 7)
big = Irrep(E_series(8), [1, 0, 0, 0, 0, 0, 1, 0])        # dimension 779247
character(big; lazy = true)[Weight(E_series(8), zeros(Int, 8))]   # 1407, computed on demand
```

### Products and u(1) factors

```julia
G = SU(3) × SU(2) × U1(:Y)                      # charges are exact rationals
Q = G([1, 0], [1], 1//6)
dimension(Q), dimension_label(Q)                # (6, "(3, 2)_1/6")
dynkin_index(Q)                                 # (1, 3/2, 1/6): one value per factor
Q ⊗ conjugate(Q)                                # ([0,0], [0], 0) ⊕ ([0,0], [2], 0) ⊕ ([1,1], [0], 0) ⊕ ([1,1], [2], 0)
antisymmetric_power(2, Q)                       # ([2,0], [0], 1/3) ⊕ ([0,1], [2], 1/3)
```

A u(1) stores its normalization, which fixes its Dynkin indices and anomaly
coefficients.  `anomaly_coefficient` covers the u(1)³, u(1)·g², g³ and gravitational
triangles (e.g. `anomaly_coefficient(Q, 1, 1, 1) == 2`, the su(3)³ anomaly of `Q`).
The charge type is a parameter, so a charge can also be a symbolic dilatation such as
`Δ₀ + 1/2` (`AffineCharge`).

### Branching rules

```julia
e  = levi_embedding(SU(5), [3])                           # su(5) ⊃ su(3) × su(2) × u(1)
eY = change_u1_basis(e, fill(-1//6, 1, 1); names = [:Y])  # hypercharge; κ = 3/5 follows
decompose(Irrep(SU(5), [0, 0, 0, 1]), eY)       # 5̄  = ([0,1], [0], 1/3) ⊕ ([0,0], [1], -1/2)
decompose(Irrep(SU(5), [0, 1, 0, 0]), eY)       # 10 = ([1,0], [1], 1/6) ⊕ ([0,1], [0], -2/3) ⊕ ([0,0], [0], 1)

decompose(Irrep(E_series(6), [1, 0, 0, 0, 0, 0]),
          special_embedding(E_series(6), F_series(4)))   # 27 = 1 ⊕ 26
decompose(Irrep(SO(7), [0, 0, 1]),
          embedding_from_rep(Irrep(G_series(2), [1, 0])))  # g₂ ⊂ so(7): 8 = 1 ⊕ 7

# Out of su(N), so(N) and sp(N), irreps are plethysms of the restricted defining rep.
# This 3.6×10¹⁰-dimensional so(27) irrep branches to sp(8) in about 0.1 s:
decompose(Irrep(SO(27), [0,0,0,0,0,0,0,0,0,0,0,1,1]),
          embedding_from_rep(Irrep(Sp(8), [0, 1, 0, 0])))
```

Embeddings come from several sources:
- regular subalgebras, read off the extended Dynkin diagram (`regular_embedding`, `levi_embedding`);
- special maximal subalgebras of the exceptional algebras, from published tables (`special_embedding`);
- the subalgebra defined by a representation (`embedding_from_rep`) and the principal su(2) (`principal_embedding`);
- diagonal embeddings, block-diagonal products and compositions (`e2 ∘ e1`).

### Hilbert series

```julia
hilbert_series([Irrep(SU(2), [6]) => 1]; up_to = 30, method = :torus)   # invariants of the binary sextic
s = hilbert_series([adjoint_irrep(SU(3)) => 1]; up_to = 8)
plethystic_log(s)                               # t^2 + t^3 + O(t^9): the generators
rational_hilbert_series(s)                      # 1 / ((1 - t^2) (1 - t^3))

G = SU(3) × SU(2) × SU(2)                       # SQCD: 3 colours, 2 flavours
Q, Qt = G([1, 0], [1], [0]), G([0, 1], [0], [1])
s = hilbert_series([Q => (1, 1), Qt => (1, -1)]; up_to = 6, over = SU(3))
plethystic_log(s)                               # (([1], [1])) t^2 + O(total degree 7): the mesons
```

`plethystic_exp` gives the whole symmetric (or, for fermions, exterior) algebra of a graded
representation as a truncated series of representations.  `hilbert_series` also takes a
`covariant`.

### Recoupling coefficients

You can get explicit representation matrices, Clebsch–Gordan coefficients and
recoupling symbols for every compact simple Lie algebra, including outer
multiplicities.  The layouts follow
[TensorKitSectors.jl](https://github.com/QuantumKitHub/TensorKitSectors.jl).

```julia
E, F, H = generators(a)                         # Chevalley generators (sparse, orthonormal basis)
C = fusion_tensor(a, a, a)                      # ⟨8 i; 8 j | 8 k; μ⟩, size (8, 8, 8, 2)
fsymbol(a, a, a, a, a, a)                       # F^{888}_8[8, 8], a 2×2×2×2 array
j(x) = Irrep(SU(2), x)                          # spin x/2
fsymbol(j(1), j(1), j(2), j(2), j(0), j(1); T = Rational{BigInt})   # exactly -√(1/3)
```

Symbols are also available in a rational gauge (`normalized = false`), over
`Rational{BigInt}` or a prime field.  F- and R-symbols can be cached on disk across
sessions (`enable_disk_cache!()`).

9j symbols and arbitrary closed networks of invariant tensors can be evaluated too, exactly if
you like:

```julia
ninej(a, a, a, a, a, a, a, a, a)                # {8 8 8; 8 8 8; 8 8 8}, one index per multiplicity
contract_diagram([(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)], Dict(i => a for i in 1:6);
                 T = Rational{BigInt})          # tetrahedron of octets: 11/140, -√(9/3920), …
symmetric_channels(a, a, a)                     # channels by permutation symmetry: dᵃᵇᶜ and fᵃᵇᶜ
```

With [TensorKit.jl](https://github.com/QuantumKitHub/TensorKit.jl) loaded, `f_tensor`,
`generator_tensor`, `fusion_vertex` and others give LieKiwi's invariants as symmetric tensors for
use with `@tensor`, including contractions with open legs.

### Real forms

```julia
rf = RealForm(E_series(7), :E7_7)               # real_forms(g) lists all of them
decompose(Irrep(E_series(7), [0, 0, 0, 0, 0, 1, 0]), k_embedding(rf))   # K-types: 56 = 28 ⊕ 28̄ of su(8)
G = SU(2) × SU(2)
lorentz = RealForm(G, :so31)
conjugate(lorentz, G([1], [0]))                 # ([0], [1]), while the dual is ([1], [0])
J, K = generators(lorentz, G([1], [0]))         # rotations and boosts of a Weyl spinor
reality_type(RealForm(SO(10), :so91), Irrep(SO(10), [0, 0, 0, 0, 1]))   # 1: Majorana–Weyl
```

`conjugation_map`, `hermitian_form` and `real_structure` give the explicit maps, exactly or in floating
point, and `contract_diagram` takes complex-conjugate edges.

### Spinor-type products over weights

```julia
cosh_product(adjoint_irrep(F_series(4)))        # 16 × [1,1,1,1]  (Kostant: 2^rank · V_ρ)
```

`cosh_product(r)` decomposes `∏ (e^{w/2} + e^{-w/2})` over the ± pairs of weights of
a self-conjugate `r`.  For a real `r`, this is the so(dim r) spinor branched through
`embedding_from_rep(r)`, up to a power of 2.  Its dedicated algorithm is
exponentially faster than going through the spinor's weights.

## Performance

All computations run on integer weight vectors with per-algebra data (Cartan
matrix, scaled metric, positive roots, coroots) computed once and cached:

* **Characters** use Freudenthal's formula on *dominant* weights only, with the
  Moody–Patera grouping of roots into orbits of the weight's stabiliser; the full
  weight system is obtained by expanding Weyl orbits.
* **Tensor products** use the Racah–Speiser/Klimyk algorithm with the character of
  the smaller factor.
* **Plethysms** use the recursion
  `n·s_λ[V] = Σ_k ψᵏ(V) ⊗ Σ_{λ/μ k-border strip} (-1)^{ht} s_μ[V]`, which only ever
  multiplies genuine representations by Adams operations (no sums over conjugacy
  classes); any (reducible) `Rep` can be plethysm'd.
* **Branching** projects every weight of the representation, then repeatedly removes
  the highest dominant weight together with the dominant character of its irrep.
  A 147,250-dimensional E₈ irrep branches to e₇ × su(2) in under 0.1 s.
  Out of su(N), so(N) and sp(N), branching can instead expand Schur and Koike–Terada
  universal characters of the restricted defining representation (`method = :plethysm`,
  chosen automatically for small subalgebras).  Its cost does not grow with the
  dimension of the irrep.

Compared with the previous rational-arithmetic implementation, characters are 10²–10³× faster, tensor
products 10²–10⁵× and plethysms 10³–10⁶× (e.g. the E₇ character of dimension 10⁸
in 0.5 s, `56 ⊗ 56`-type E₇ products in milliseconds).

```julia
# 56 ⊗ 56 of E7, characters of large E8 irreps, plethysms of E-type reps: all fast
tensor_product(Irrep(E_series(7), [0,0,0,0,0,1,0]), Irrep(E_series(7), [0,0,0,0,0,1,0]))
character(Irrep(E_series(8), [1,0,0,0,0,0,1,0]))
plethysm(Irrep(E_series(6), [1,0,0,0,0,0]), SymmetricIrrep([3, 2]))
```

As a representative comparison with [LieART](https://lieart.hepforge.org/) 2.1.0
(Mathematica), the full character of the E₆ irrep [1,1,0,0,1,1] (dimension 4.2·10⁶)
takes 284 s in LieART and 0.018 s in LieKiwi (≈16000×), and the E₆ tensor product
[1,1,0,0,0,1] ⊗ [0,1,0,0,1,1] takes 46.6 s in LieART and 0.0039 s in LieKiwi (≈12000×)
(timings from two different machines, so the ratios are indicative).

See the [documentation](https://srossd.github.io/LieKiwi.jl/) for the full guide and API
reference, including the conventions used for recoupling coefficients.
