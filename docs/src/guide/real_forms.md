# Real Forms

A real form ``\mathfrak{g}_\mathbb{R}`` of a semisimple Lie algebra has the same
finite-dimensional complex irreps as its complexification ``\mathfrak{g}_\mathbb{C}``.
Characters, tensor products, branching rules and recoupling symbols are those of the other pages
of this guide.  A [`RealForm`](@ref) adds the classification data, the Cartan involution on
representations, and complex conjugation.

## Classification

```@example rf
using LieKiwi
real_forms(SU(4))
```

```@example rf
rf = RealForm(E_series(7), :E7_7)         # or "E7(7)"
maximal_compact(rf), real_rank(rf), is_split(rf)
```

[`k_embedding`](@ref) is the embedding of the maximal compact subalgebra K, so
[`decompose`](@ref) gives the K-types of any representation:

```@example rf
decompose(Irrep(E_series(7), [0, 0, 0, 0, 0, 1, 0]), k_embedding(rf))      # 56 = 28 ⊕ 28̄
```

[`cartan_decomposition`](@ref) is the adjoint restricted to K, split in ``\mathfrak{k}`` and
``\mathfrak{p}``:

```@example rf
cartan_decomposition(RealForm(SO(6), :so42))
```

[`satake_diagram`](@ref) lists the painted nodes and the arrows:

```@example rf
satake_diagram(RealForm(SU(5), :su41))
```

Products of real forms are written with `×`.  A complex simple algebra regarded as a real
algebra has complexification ``\mathfrak{g} ⊕ \mathfrak{g}``, with θ exchanging the factors.
The Lorentz algebra is the smallest example:

```@example rf
G = SU(2) × SU(2)
lorentz = RealForm(G, :so31)              # the same as "sl(2,C)"
```

A `RealForm` is a real Lie algebra, not a group.  Which irreps exist for a given global form,
such as SO(p,q) or Spin(p,q), can be read off from [`congruency_class`](@ref).

## The Cartan involution

The Cartan involution θ is stored as a Vogan diagram: a diagram involution τ and a set of
painted nodes, with ``θ(E_i) = ±E_{τ(i)}``, the sign being −1 for painted nodes.
[`cartan_involution`](@ref) gives its matrix Θ on an irrep, normalized to fix the highest-weight
vector. It is diagonal if τ = 1, and otherwise maps ``V_λ`` to ``V_{τλ}``.

`generators(rf, R)` returns explicit matrices for a basis of the real algebra: `k`, which is
anti-Hermitian, and `p`, which is Hermitian.  For a left-handed Weyl spinor these are the
rotations and the boosts:

```@example rf
s = G([1], [0])
Matrix.(generators(lorentz, s).p)
```

## Conjugation

The complex conjugate of an irrep is its dual composed with θ.  Dual and conjugate agree for the
compact form, and whenever τ = 1. For the Lorentz algebra they do not:

```@example rf
conjugate(s), conjugate(lorentz, s)       # dual, complex conjugate
```

* [`conjugation_map`](@ref)`(rf, R)` is the matrix M of the isomorphism from ``\bar V_R`` to the
  irrep `conjugate(rf, R)`.  For the compact form it is the transpose of [`twoj`](@ref)`(R)`.
* [`hermitian_form`](@ref)`(rf, R)` is the invariant Hermitian form ``⟨v, Θw⟩`` with its
  signature.  It exists if the conjugate and the dual of `R` agree.
* [`reality_type`](@ref)`(rf, R)` is `1`, `-1` or `0` for real, quaternionic and complex irreps,
  and [`real_structure`](@ref)`(rf, R)` the matrix J with ``J \bar J = ±1`` for the first two.

```@example rf
hermitian_form(RealForm(SU(4), :su22), Irrep(SU(4), [1, 0, 0])).signature
```

The spinors of so(9,1) are real (Majorana–Weyl), those of so(5,1) quaternionic:

```@example rf
reality_type(RealForm(SO(10), :so91), Irrep(SO(10), [0, 0, 0, 0, 1])),
reality_type(RealForm(SO(6), :so51), Irrep(SO(6), [0, 0, 1]))
```

All matrices are also available exactly, with `T = Rational{BigInt}`, in the unnormalized bases
of [`irrep_module`](@ref).

## Conjugate edges in diagrams

[`contract_diagram`](@ref) joins the two ends of an edge with the 2j symbol.  With a
`real_form`, the edges listed in `conjugate_edges` are joined with the conjugation map instead,
and their second end carries `conjugate(rf, a)` in place of the dual of `a`.

The invariant of ``(½,0) ⊗ (0,½) ⊗ (½,½)`` is ``σ^μ_{α\dot α}``.  Closing its spinor legs with
one conjugate edge gives ``\operatorname{tr} σ^μ``, a vector along the time direction:

```@example rf
V = G([1], [1])
contract_diagram([(:s, :s, :V) => 1], (s = s, V = V); real_form = lorentz, conjugate_edges = [:s])
```

These two components are the weights ``(½, −½)`` and ``(−½, ½)``, whose combination is the
singlet of the rotation group.

The conjugation map contains θ.  So a diagram is covariant under the whole real form only if its
conjugate edges are those between two groups of vertices, one of which is then the
complex-conjugated one.  Other diagrams, like the one above, are invariant only under K.

For this reason such diagrams are not evaluated with fusion trees, nor with TensorKit, whose
dagger refers to the compact form.  LieKiwi contracts explicit arrays, whose size grows with the
dimensions of the irreps.  Closed diagrams can still be computed exactly:

```@example rf
o = adjoint_irrep(SU(3))
tetrahedron = [(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)]
contract_diagram(tetrahedron .=> :antisymmetric, Dict(i => o for i in 1:6);
                 T = Rational{BigInt}, real_form = RealForm(SU(3), :sl3R), conjugate_edges = [1])
```
