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

## Independent check: the IR coset

[`coset_vacuum_count`](@ref) counts the vacua independently, from the branching
of the IR coset `SO(dim λ)₁ / G_{I(λ)}` (which is a TQFT when `c_IR = 0`).
The calculation uses the Weyl–Kac formula and needs only finite-dimensional
representation theory:

1. Multiply the numerator character `χ₁ + χ_v` by the non-finite part of the
   affine Weyl denominator.
2. In the resulting series, the coefficient of each integrable weight `μ` is
   its branching function `b_μ(q)`.
3. For a TQFT, every `b_μ(q)` must be a single monomial at `q^{h_μ}`; this is
   checked. The number of vacua is `Σ b_μ²`.

## Results

| Theory | IR coset | coset | decay rule |
|---|---|---|---|
| SU(2) + 5 | SO(5)₁/SU(2)₁₀ | 4 | 4 |
| SU(2)×SU(2) + (3,3) | SO(9)₁/(SU(2)₆×SU(2)₆) | 8 (paper) | 8 |
| SU(2)×SU(2) + (2,4) | SO(8)₁/(SU(2)₂×SU(2)₁₀) | 6 (paper) | 6 |
| SU(4) + 15 | SO(15)₁/SU(4)₄ | 8 | 8 |
| G₂ + 14 | SO(14)₁/(G₂)₄ | 4 | 4 |
| Spin(9) + 16 | SO(16)₁/Spin(9)₂ | 3 | 3 |
| F₄ + 26 | SO(26)₁/(F₄)₃ | 4 | 4 |
| USp(8) + 42 | SO(42)₁/USp(8)₇ | 24 | 24 |
| SU(3) + 8, Sp(6) + 14 | | 4 | 4 |
| SO(5) + 14, Sp(8) + 27 | | 8 | 8 |
| SU(4) + 20′, SO(7) + 27 | | 16 | 16 |
| SO(8) + 35, SO(9) + 44 | | 32 | 32 |
| Sp(10) + 44 | | 16 | 16 |
| SU(6) + 35, Sp(12) + 65 | | 32 | 32 |
| SO(10) + 54, SO(11) + 65 | | 64 | 64 |
| SO(12) + 77 | | 128 | 128 |
| **SU(8) + 70** | **SO(70)₁/SU(8)₁₀** | **144** | **116** |

For **SU(8) + 70** the two counts disagree:

- **Coset count: 144.** Every `b_μ = 1`, with 72 terms in `χ₁` and 72 in
  `χ_v`. This is computed directly through `q¹⁰`, so all integrable weights
  are covered and no symmetry is assumed. The `Z₄` simple currents act
  freely, which puts 36 vacua in each flux-tube sector.
- **Decay rule: 116.** By sector this is 24, 34, 24, 34. The result is the
  same at cutoff 40 and at cutoff 60. The largest smaller-side Casimir among
  the vacua is 511/16 ≈ 32, which is the same fraction (≈0.4) of the
  natural scale `C₂(R) = 315/4` as in every theory where the two counts agree.
- **Single states.** In the sectors `p = 1, 3`, every decay-rule vacuum is a
  single state, and there are 34 against 36. So the shortfall there cannot
  come from how merged equal-energy states are counted.
