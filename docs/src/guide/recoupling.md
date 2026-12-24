# Recoupling Coefficients

LieKiwi computes explicit representation matrices, Clebsch–Gordan coefficients and
recoupling symbols (F/6j, R, A, B, 1j, 2j, 3j) for every compact simple Lie
algebra, including tensor products with outer multiplicity.  This page states
the conventions precisely: individual coefficients are only meaningful together
with them.

## Quick tour

```@example rc
using LieKiwi
su3 = SU(3)
a = Irrep(su3, 1, 1)                     # 8
nsymbol(a, a, a)                         # 8 appears twice in 8 ⊗ 8
```

```@example rc
C = fusion_tensor(a, a, a)               # ⟨8 i; 8 j | 8 k; μ⟩, size (8, 8, 8, 2)
size(C)
```

```@example rc
F = fsymbol(a, a, a, a, a, a)            # F^{888}_8[8, 8], size (2, 2, 2, 2)
size(F)
```

```@example rc
E, Fm, H = generators(Irrep(SU(2), 2))  # spin 1: E = J₊, F = J₋, H = 2J_z
Matrix(Fm[1])
```

## Conventions

### Bases of irreducible modules

* Weights of ``V(λ)`` are ordered by depth (the height of ``λ − μ``) and, within a
  depth, by decreasing Dynkin labels.  The highest weight comes first, and
  [`basis_weights`](@ref) lists the weight of every basis vector.
* **Lowering basis** (`basis = :lowering`, the default, all algebras).  The
  candidates spanning ``V(λ)_μ`` are the vectors ``F_i b`` for ``i = 1, …, n`` in
  turn and ``b`` running over the basis of ``V(λ)_{μ+α_i}``.  The basis is the first
  independent subfamily of candidates, chosen greedily in this order, and then
  Gram–Schmidt orthonormalised in the same order with respect to the
  contravariant form (``⟨v_λ, v_λ⟩ = 1``, ``F_i^† = E_i``).  Each basis vector
  therefore has positive overlap with the candidate it came from.  For ``\mathfrak{su}(2)``
  this is the Condon–Shortley basis, with ``F = J_-``, ``E = J_+`` and ``H = 2J_z``.
* **Gelfand–Tsetlin basis** (`basis = :gelfand_tsetlin`, ``\mathfrak{su}(N)`` only): the
  standard GT basis with nonnegative raising-operator matrix elements, the same basis
  as in SUNRepresentations.jl.  Within a weight space, patterns are ordered by
  decreasing rows ``(m_{N-1}, …, m_1)``.
* Generators are the Chevalley generators ``E_i, F_i, H_i``, with
  ``[E_i, F_j] = δ_{ij} H_i`` and ``[H_i, E_j] = ⟨α_j, α_i^∨⟩ E_j``.  In both bases
  ``E_i = F_i^T``.
* With `T = Rational{BigInt}` the module is built in exact arithmetic, in the
  unnormalised lowering basis (with its Gram matrices).  Its Gram–Schmidt
  orthonormalisation is exactly the floating-point lowering basis.

### Clebsch–Gordan coefficients and the multiplicity convention

`fusion_tensor(a, b, c)[i, j, k, μ] = ⟨a i; b j | c k; μ⟩` uses TensorKit's layout.
For each ``μ`` the map ``e_k ↦ \sum_{ij} C[i,j,k,μ]\, e_i ⊗ e_j`` is an isometric
intertwiner ``V_c → V_a ⊗ V_b``.

The intertwiners are fixed by their highest-weight vectors ``X``.  Let ``K`` be the
space of highest-weight vectors of weight ``c`` in ``V_a ⊗ V_b``, and
``f_1, f_2, …`` the basis of ``V_b(c − a)``.  The basis ``X_1, …, X_N`` is the
Gram–Schmidt orthonormalisation of the projections ``Π_K(v_a ⊗ f_j)``, taken for
``j = 1, 2, …`` in order and skipping those that depend on earlier ones.  So
``⟨X_μ, v_a ⊗ f_{j_μ}⟩ > 0``.  In the multiplicity-free case, the first nonzero
coefficient of ``X`` along ``v_a ⊗ V_b(c − a)`` is positive.  For ``\mathfrak{su}(2)`` this is
the Condon–Shortley convention ``⟨j_1 j_1; j_2\, (J − j_1) | J J⟩ > 0``, and LieKiwi
reproduces the Racah formula.

`fusion_tensor(a, b, c; sparse = true)` returns the same coefficients as a sparse
``(\dim a \cdot \dim b) × (\dim c \cdot N)`` matrix.

### F- and R-symbols

Both follow TensorKitSectors.jl:

* ``F^{abc}_d[e, f]`` is an array of size ``(N^{ab}_e, N^{ec}_d, N^{bc}_f, N^{af}_d)``
  relating ``((a ⊗ b → e) ⊗ c → d)`` and ``(a ⊗ (b ⊗ c → f) → d)``:
  ```math
  F[μ,ν,κ,λ] = \sum C^{af}_d[i,n,1,λ]\, C^{bc}_f[j,l,n,κ]\, C^{ab}_e[i,j,m,μ]\, C^{ec}_d[m,l,1,ν].
  ```
* ``R^{ab}_c[μ, ν] = \sum_{ij} C^{ba}_c[j,i,1,ν]\, C^{ab}_c[i,j,1,μ]``.

LieKiwi evaluates these contractions on highest-weight vectors (index 1), without
forming the full Clebsch–Gordan tensors.  For ``\mathfrak{su}(2)``,
```math
F^{j_1 j_2 j_3}_j[j_{12}, j_{23}] = (-1)^{j_1+j_2+j_3+j}\sqrt{(2j_{12}+1)(2j_{23}+1)}
\begin{Bmatrix} j_1 & j_2 & j_{12} \\ j_3 & j & j_{23}\end{Bmatrix},
\qquad R^{j_1 j_2}_J = (-1)^{j_1+j_2-J}.
```

### 1j, 2j and 3j symbols

* **2j symbol.** ``Z_a = \sqrt{\dim a}\; C^{a\bar a}_1[:, :, 1, 1]`` ([`twoj`](@ref))
  is a real orthogonal matrix (rows: basis of ``a``, columns: basis of ``\bar a``).
  The multiplicity convention gives ``Z_a[\mathrm{hw}(a), \mathrm{lw}(\bar a)] > 0``.
  For ``\mathfrak{su}(2)``, ``Z_j[m, m'] = (-1)^{j-m} δ_{m', -m}``.
* **1j symbol.** By Schur's lemma ``Z_{\bar a} = ϰ_a Z_a^T`` with ``ϰ_a = ±1``
  ([`onej`](@ref)).  For self-conjugate ``a``, ``ϰ_a`` is the Frobenius–Schur
  indicator (``+1`` real, ``-1`` pseudoreal).  For ``a ≠ \bar a``, ``ϰ_a = ϰ_{\bar a}``
  depends on the convention.  In all cases ``ϰ_a`` equals TensorKit's
  Frobenius–Schur phase ``\operatorname{sign} F^{a\bar a a}_a[1, 1]``.  This is what
  makes TensorKit's line-bending A- and B-symbols ([`asymbol`](@ref),
  [`bsymbol`](@ref)) agree whether they are computed from F-symbols or from fusion
  tensors.
* **3j symbol.**
  ``(a\,b\,c)[i,j,k,μ] = \sum_m C^{ab}_{\bar c}[i,j,m,μ]\, Z_c[k,m] / \sqrt{\dim c}``
  ([`threej`](@ref)) is an invariant of ``V_a ⊗ V_b ⊗ V_c`` normalised to
  ``\sum |·|^2 = 1``.  For ``\mathfrak{su}(2)`` it is related to Wigner's symbol by
  ``\begin{pmatrix} j_1 & j_2 & j_3 \\ m_1 & m_2 & m_3 \end{pmatrix}_{\text{Wigner}} = (-1)^{j_1-j_2-j_3}\,(j_1\,j_2\,j_3)_{\text{LieKiwi}}``.

## Exact values and the rational gauge

With `T = Rational{BigInt}` everything is computed in exact arithmetic.  Unitary F-,
R-, A- and B-symbols are returned as [`SqrtRational`](@ref) values ``s\sqrt{q}``
(with or without outer multiplicity):

```@example rc
q, qb = Irrep(su3, 1, 0), Irrep(su3, 0, 1)        # 3, 3̄
fsymbol(q, q, qb, q, qb, a; T = Rational{BigInt})  # F^{3 3 3̄}_3[3̄, 8]
```

### Rational gauge

For computations that must stay rational (for example modulo a prime), every
symbol has a raw form, `normalized = false`, that takes no square roots:

* the module bases are the unnormalised lowering bases, with Gram matrices given by
  the Shapovalov form;
* the vertices (intertwiners) ``X_1, …, X_N`` of ``c → a ⊗ b`` are mutually orthogonal
  but unnormalised.  They are the unnormalised Gram–Schmidt vectors of the multiplicity
  convention above, which are canonical rational functions of the labels.  Their
  squared norms ``n_μ = ⟨X_μ, X_μ⟩`` (the theta values) are returned with every raw
  symbol;
* a raw symbol is the same contraction as the unitary one, evaluated on these
  vertices.  The unitary symbol is the raw one divided by the square root of the
  product of the norms² of the vertices involved, with ``\sqrt{\dim}`` factors for the
  bending symbols.

| call (`normalized = false`) | returns | unitary value |
|---|---|---|
| `fsymbol(a,b,c,d,e,f; T)` | `(F, norms = (nᵃᵇₑ, nᵉᶜ_d, nᵇᶜ_f, nᵃᶠ_d))` | ``F[μνκλ]/\sqrt{n_μ n_ν n_κ n_λ}`` |
| `rsymbol(a,b,c; T)` | `(R, norms = (nᵃᵇ_c, nᵇᵃ_c))` | ``R[μν]/\sqrt{n_μ n_ν}`` |
| `twoj(a; T)` | `(X, norm2, gram_a, gram_abar)` (the cup) | ``\sqrt{\dim a}\, R_a X R_{\bar a}^T/\sqrt{n}``, ``G = R^TR`` |
| `asymbol(a,b,c; T)` | `(A, norms, scale2)` | ``\sqrt{\text{scale2}}\,A[μν]/\sqrt{n_{\rm cup} n_{\rm unit} n_μ n_ν}`` |
| `bsymbol(a,b,c; T)` | `(B, norms, scale2)` | ``\sqrt{\text{scale2}}\,B[μν]/\sqrt{n_μ n_ν n_{\rm cup} n_{\rm unit}}`` |
| `fusion_tensor(a,b,c; T)` | `(C, gram_a, gram_b, gram_c, norms2)` | ``(R_a ⊗ R_b)\, C_μ R_c^{-1}/\sqrt{n_μ}`` |
| `ninej(…; T)`, `contract_diagram(…; T)` | `(value, scale2)` | ``\sqrt{\text{scale2}}\,\text{value}``, entry by entry |

The 1j symbol `onej(a)` is a sign computed once, exactly, and cached per irrep.

### Prime fields

The same code runs over `LieKiwi.Fp{P}` (``P < 2^{62}`` prime), returning the residues of
the raw rational data.  Every choice the construction makes (the basis of each weight
space, and the projections that fix each multiplicity basis) is decided modulo the
reference prime ``2^{61} − 1`` and reused for every other prime.  So all primes reduce
the same rational numbers.  A prime that divides one of the Gram determinants
involved raises an error instead of returning residues of a different gauge.

```@example rc
P = LieKiwi.Fp{2305843009213693951}                    # 2⁶¹ − 1
fsymbol(a, a, a, a, a, a; T = P, normalized = false).F[1, 1, 1, 1]
```

## 9j symbols and diagrams

Any closed network of invariant tensors can be evaluated by recoupling: LieKiwi expands it in fusion
trees and only uses the symbols above.  [`ninej`](@ref) returns the unitary 9j recoupling
coefficient, with one index per vertex for the multiplicity labels:

```@example rc
ninej(q, qb, a, qb, q, a, a, a, a; T = Rational{BigInt})[:, 1, 1, 1, 1, :]
```

For ``\mathfrak{su}(2)`` it equals
``\sqrt{(2j_{12}+1)(2j_{34}+1)(2j_{13}+1)(2j_{24}+1)}`` times Wigner's 9j symbol.

[`contract_diagram`](@ref) evaluates any network.  List the vertices by their edge labels, and give
the irrep of each edge.  A tetrahedron of octets, with one multiplicity index per vertex:

```@example rc
tetrahedron = [(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)]
contract_diagram(tetrahedron, Dict(i => a for i in 1:6); T = Rational{BigInt})[:, :, 1, 1]
```

An edge carries its irrep at the end listed first and the conjugate irrep at the other.
The vertices are the normalized 3j symbols [`threej`](@ref), and the edges are joined with the 2j
symbols [`twoj`](@ref).

Every entry is ``±\sqrt{q}`` with ``q`` rational, for any algebra and any multiplicity, and
`T = Rational{BigInt}` returns it exactly.  In the rational gauge the whole computation is
rational; the square roots come only from normalizing the vertices and the edges.  With
`normalized = false` the result is `(value, scale2)`, for `value · √scale2` entry by entry, also over
a prime field.  Sums over multiplicity labels in general mix different square roots.

Edges can also be complex-conjugated with respect to a non-compact real form, see
[Conjugate edges in diagrams](@ref).

### Vertices with equal legs

When legs of a vertex carry the same irrep, its channels can be chosen to be symmetric or antisymmetric
under their permutations (or, for three equal legs, of the mixed type ``[2,1]``).
[`symmetric_channels`](@ref) computes this basis exactly, for any irreps of any algebra:

```@example rc
symmetric_channels(a, a, a)                  # columns: d and f, in terms of the channels of threej
```

`contract_diagram` accepts these symmetries as channels, or uses the adapted basis everywhere with
`channels = :symmetric`.  Structure constants ``f^{abc}`` are the antisymmetric channel of three
adjoints of any simple algebra, and ``d^{abc}`` the symmetric channel for ``\mathfrak{su}(n)``:

```@example rc
contract_diagram([v => :antisymmetric for v in tetrahedron],
                 Dict(i => adjoint_irrep(E_series(6)) for i in 1:6); T = Rational{BigInt})
```

Vertices are normalized to 1, so this is ``ffff / (h^∨ \dim \mathfrak{g})^2 = 1/(2 \dim \mathfrak{g})``.
In this basis the diagrams of f's and d's are single entries, with no sum over channels, and
entries that vanish by symmetry are exactly zero.  The overall sign of each channel is a convention.
F- and R-symbols and fusion tensors keep the channels described under *Conventions*.

### Cost

The cost grows with the number of legs that are open at the same time.  LieKiwi orders the vertices
to keep this small.  Exact arithmetic is slower than `Float64` mostly through the modules
of the intermediate irreps.

## TensorKit

[TensorKit.jl](https://github.com/QuantumKitHub/TensorKit.jl) contracts tensors with a symmetry, using
only N-, F- and R-symbols.  LieKiwi supplies these for any compact simple Lie algebra, u(1) factors
and products, together with constructors for the invariant tensors themselves.  This covers
what the evaluator of the previous section does not: diagrams with open legs, vertices that are
arbitrary invariant tensors, and tensors that are not built from single invariants.  The functions
below become available after `using TensorKit`.

Both packages export the names `Irrep`, `SU`, `U1Irrep`, `Rep`, `⊗`, `⊠`, `⊕`, `×` and a few
others.  Say which ones you want:

```julia
using LieKiwi, TensorKit
using LieKiwi: Irrep, SU
using TensorKit: ⊗, ⊠        # these also work on LieKiwi's irreps
```

### Invariant tensors

These return TensorKit `TensorMap`s, for use with `@tensor`:

| function | tensor | as an array |
|---|---|---|
| [`fusion_vertex`](@ref)`(a, b, c, μ)` | ``V_a ⊗ V_b ← V_c`` | `fusion_tensor(a, b, c)[:, :, :, μ]` |
| [`invariant_vertex`](@ref)`(a, b, c, μ)` | ``V_a ⊗ V_b ⊗ V_c ← 1`` | `threej(a, b, c)[:, :, :, μ]` |
| [`cup_tensor`](@ref)`(a)` | ``V_a ⊗ V_{\bar a} ← 1`` | `twoj(a)` |
| [`generator_tensor`](@ref)`(r)` | ``V_r ← V_{adj} ⊗ V_r`` | the generators ``T^a`` |
| [`f_tensor`](@ref)`(g)`, [`d_tensor`](@ref)`(g)` | ``V_{adj} ← V_{adj} ⊗ V_{adj}`` | ``i f^{abc}``, ``d^{abc}`` |

The generators are normalized as usual, ``T^a T^a = C_2`` and ``\operatorname{tr} T^a T^b = I_2 δ^{ab}``,
in LieKiwi's weight basis of the adjoint:

```julia
t, f = generator_tensor(Irrep(SU(3), 1, 0)), f_tensor(SU(3))
@tensor t[w; a u] * t[u; b v] * conj(f[c; a b]) * conj(t[w; c v])      # 6 = h^∨ I₂ dim(adj)/2
```

TensorKit distinguishes the dual space ``V_a'`` from ``V_{\bar a}``.  To contract a leg in ``a`` with a
leg in ``\bar a``, insert the cup: `s[… i …] * conj(cup_tensor(a)[i j]) * t[… j …]`.
`contract_diagram` does this by itself.

### Open legs and general vertices

With TensorKit loaded, [`contract_diagram`](@ref) also accepts edges that appear once, which are the
open legs of the resulting `TensorMap`, combinations of multiplicity channels, and arbitrary invariant
tensors as vertices, passed as `labels => tensor`:

```julia
q, qb, o = Irrep(SU(3), 1, 0), Irrep(SU(3), 0, 1), Irrep(SU(3), 1, 1)
contract_diagram([(:x, :a, :b) => 1, (:y, :a, :b) => 1], (x = o, y = o, a = q, b = qb))   # self-energy
```

### Scalar types and limits

* Every function takes `T = BigFloat`, which must be the same for all tensors of a contraction:
  a `BigFloat` tensor on a `Float64` sector is recoupled in `Float64`.  `@tensor` contractions
  work, but TensorKit 0.17 cannot convert `BigFloat` tensors with three or more legs on one side
  to plain arrays.
* LieKiwi and TensorKit both cache symbols by type, not by precision.  Call `setprecision` before
  the first `BigFloat` computation, not in between.
* TensorKit's algorithms assume unitary F-symbols, so exact and prime-field scalars are only
  available for closed diagrams, through LieKiwi's own evaluator.
* The first contraction for a given algebra takes tens of seconds to compile.
* In your own `@tensor` expressions the contraction order matters: avoid outer products and keep
  few legs open.  `contract_diagram` chooses a good order.

### Sectors

[`tensorkit_sector`](@ref) and [`tensorkit_space`](@ref) give the sector type, sectors and spaces
underneath, for tensors that are not built from single invariants:

```julia
tensorkit_sector(ProductAlgebra(SU(3), U1(:Y)))        # a ProductSector type
s = tensorkit_sector(Irrep(SU(3), 1, 1))
Fsymbol(s, s, s, s, s, s)
```

These sectors only need TensorKitSectors, and pass its test suite: pentagon, hexagon,
triangle, unitarity, and the fusion-tensor/F-symbol consistency of the A, B and
Frobenius–Schur data.

## Performance and accuracy

### Lazily built modules

A module is built one depth layer at a time, and only as deep as a computation
needs.  A recoupling symbol touches only the weight spaces of its irreps near their
highest weights: for ``F^{a\,b\,c}_d[e, f]`` the contraction is on the highest-weight
vector of ``d``, so with small ``b`` and ``c`` (for example two adjoints) only the top
layers of ``a``, ``d`` and ``e`` are built.  For ``\mathfrak{so}(9)`` with ``a = d =
[0,1,0,2]`` and ``e = [0,2,0,2]`` that is depth 14 of 48, and the F-symbol costs about
a tenth of building the full modules.  A partially built module agrees exactly with the
complete one on every weight space it has; [`irrep_module`](@ref),
[`generators`](@ref) and [`fusion_tensor`](@ref) always use complete modules.

### Floating-point accuracy

The floating-point lowering basis is the Gram–Schmidt orthonormalisation of a fixed,
often badly conditioned family of candidates, and a weight space is computed from the
ones above it.  Running that recursion directly in the canonical basis amplifies
rounding error at every depth.  LieKiwi instead runs it in a well-conditioned auxiliary
orthonormal basis of each weight space (the eigenbasis of the candidates' Gram
matrix) and obtains the canonical basis by one orthogonal rotation per weight space.
The basis is the same; only the rounding differs.  Against 256-bit references, the
Float64 generators of ``G_2`` ``[1,3]`` and ``[0,4]`` agree to ``10^{-11}`` and
``7·10^{-11}``, and those of ``\mathfrak{so}(9)`` ``[0,2,0,2]`` to ``3·10^{-12}``.  For more
digits use `T = BigFloat`; for exact values, `T = Rational{BigInt}`.

Each construction step involves only small dense matrices.  On a busy machine,
multithreaded BLAS can make these much slower than a single thread (20× in one
measurement on an oversubscribed 16-core machine).  If LieKiwi runs alongside other
jobs, set `BLAS.set_num_threads(1)` (or `OPENBLAS_NUM_THREADS=1`).

### On-disk cache

F- and R-symbols, in every scalar type (exact ones included), can be kept across
sessions:

```julia
enable_disk_cache!()            # or enable_disk_cache!(; dir = "...")
fsymbol(a, a, a, a, a, a)       # stored on first computation, read back in later sessions
disk_cache_info()               # (; enabled, dir, files, bytes)
disable_disk_cache!()           # stop using it (files are kept)
clear_disk_cache!()             # delete the cached files
```

The default directory is a scratch space in the Julia depot, overridable with the
`LIEKIWI_CACHE_DIR` environment variable.  Entries are keyed by the algebra, the Dynkin
labels, the basis and the scalar type, together with a format version that is
bumped whenever a convention changes, so stale entries are never mixed with new
ones.  Writes are atomic, so several processes can share a directory.
[`clear_recoupling_cache!`](@ref) empties only the in-memory caches.
