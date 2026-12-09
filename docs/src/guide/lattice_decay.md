# Lattice Decay Rule

Kiwi implements the *lattice decay rule* of Dempsey et al., "Vacuum structure of
gapped QCD₂ theories from the infinite Hamiltonian lattice"
([arXiv:2601.16262](https://arxiv.org/abs/2601.16262)). The rule is a conjectured
way to count the degenerate vacua of a gapped 1+1d gauge theory with Majorana
fermions in a real representation `λ`, using only the strong-coupling limit of
its Hamiltonian lattice model.

## On-site representation

Each lattice site carries the representation `R(λ)`, which is defined by

```math
\prod_{w\in\lambda}\left(e^{w/2}+e^{-w/2}\right) = 2^{n_0(\lambda)}\,\chi[R(\lambda)]^2 ,
```

where `n₀` is the number of zero weights of `λ`. Equivalently,
`R(λ) = cosh_product(λ) / 2^{n₀}`.

```julia
using Kiwi
lattice_site_rep(Irrep(SU(2), [4]))          # (1, [3])        R(5) = 4
lattice_site_rep(Irrep(C_series(4), [0,0,0,1]))  # (2, [1,1,3,0] ⊕ [3,1,1,1] ⊕ [5,1,1,0])
lattice_site_rep([Irrep(SU(2), [1]), Irrep(SU(2), [3])])   # product group SU(2)×SU(2)
```

## Decay rule

A strong-coupling state `{r₁, r₂}` repeats `r₁` on the odd links and `r₂` on the
even links, with `r₂ ⊂ r₁ ⊗ R`. The state can decay to `{r₁', r₂'}` when

- `r₂' ⊂ r₁ ⊗ R`, `r₁' ⊂ r₂ ⊗ R` and `r₂' ⊂ r₁' ⊗ R`, and
- `C₂(r₁') ≤ C₂(r₁)` and `C₂(r₂') ≤ C₂(r₂)`.

The conjecture is that the states that cannot decay any further correspond to
the continuum vacua. Such a state may be a group of equal-energy states that
decay into each other; the paper writes these as `{r₁ ⊕ r₁', r₂}`.

```julia
_, R = lattice_site_rep(Irrep(C_series(4), [0,0,0,1]))   # USp(8) + 42
V = lattice_decay_vacua(R)
length(V)        # 24, matching the coset SO(42)₁/USp(8)₇
V[end]           # {344064⊕524288⊕180224, 1}
```

Each [`LatticeVacuum`](@ref) records:

- its member states;
- the odd-link and even-link irreps;
- the two Casimirs, normalised so that `C₂(adj) = h^∨`;
- the congruency class of the odd-link irrep. This class fixes the flux-tube
  sector: restrict it to the unbroken one-form symmetry `Z_λ(G)`.

The search is exact up to a cutoff on the *smaller* of the two link Casimirs.
Raise `casimir_cutoff` until the list stops changing.
