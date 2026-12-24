# Hilbert Series

The polynomials in the components of a representation `V` form the symmetric algebra
`⊕ₙ Symⁿ(V)`.  Its generating function is the *plethystic exponential* of `V t`, and the
multiplicities of the singlets in it are the *Hilbert series* of the ring of invariants.

## Plethystic exponential

`plethystic_exp` takes a list of generators `V => degree` and a truncation degree:

```@example hs
using LieKiwi
a = adjoint_irrep(SU(3))
s = plethystic_exp([a => 1]; up_to = 4)
s[2], s[2] == symmetric_power(2, a)
```

The result is a `GradedSeries`: a power series whose coefficients are representations, exact
up to `degree_bound(s)`.  Series can be added, multiplied, scaled and truncated, and
`coefficients(s)` returns a dictionary.

Generators can have different degrees, and fermionic ones generate an exterior algebra:

```@example hs
ψ = Irrep(SU(2), [1])
plethystic_exp([(ψ => 1, :fermion), Irrep(SU(2), [2]) => 2]; up_to = 3)
```

With several grading variables, a degree is a tuple.  The truncation then refers to the total
degree, normally the sum.  Some variables may just count charges, with degrees of either sign.
If the sum is not positive for every generator, the variables with negative degrees do not
count towards the total; `degree_weights` sets it explicitly.

## Invariants

`invariants` keeps the singlets of a series, and `hilbert_series` combines both steps:

```@example hs
hs = hilbert_series([a => 1]; up_to = 8)
```

A covariant is counted instead of the invariants with `covariant`.  The octets that can be built
from one octet are the matrix `X` and the traceless part of `X²`, multiplied by invariants:

```@example hs
hilbert_series([a => 1]; up_to = 8, covariant = a)
```

For a product algebra, `over` selects the factors whose singlets are taken.  The other factors stay
as labels.  In supersymmetric QCD with three colours and two flavours, the su(3) invariants are

```@example hs
G = SU(3) × SU(2) × SU(2)
Q, Qt = G([1, 0], [1], [0]), G([0, 1], [0], [1])
sqcd = hilbert_series([Q => (1, 1), Qt => (1, -1)]; up_to = 4, over = SU(3))
```

Here `t` counts quarks, and `y` is the baryon number.

Gradings are u(1) charges, so they can also be given as u(1) factors:

```@example hs
Gt = SU(3) × U1(:t)
hilbert_series(Gt([1, 1], 1); grading = :t, up_to = 8) == hs
```

To get the invariants of a subgroup, decompose the generators first:

```@example hs
e = levi_embedding(SU(3), [2])                 # su(2) × u(1)
hilbert_series([decompose(a, e) => 1]; up_to = 6)
```

## Plethystic logarithm

The plethystic logarithm undoes the exponential, so it finds the generators of a freely
generated ring:

```@example hs
plethystic_log(hs), plethystic_log(sqcd)
```

In general, the positive terms of lowest degree are the generators, and the first negative terms are
relations.  Three vectors of so(3) have six scalar products and a determinant, whose square
is a polynomial in the scalar products:

```@example hs
v3 = hilbert_series([3 * Rep(Irrep(SU(2), [2])) => 1]; up_to = 12)
plethystic_log(v3)
```

!!! warning
    Terms beyond the first relations mix generators, relations and higher syzygies with
    alternating signs, and cannot be read off one at a time.  Even at low degree, a generator
    and a relation of the same degree cancel.

## Rational functions

`rational_hilbert_series` reconstructs the exact form `N(t) / ∏ᵢ (1 - t^{dᵢ})`:

```@example hs
h = rational_hilbert_series(v3)
```

```@example hs
numerator(h), denominator(h), verified_to(h)
```

The degrees `dᵢ` come from the plethystic logarithm, or from the keyword `denominator`.  The result
reproduces the series up to `verified_to(h)` and is an extrapolation beyond that: a generator
of higher degree would go unnoticed.  The numerator has to vanish over a sufficient range of degrees before
the truncation (at least its own degree).  Otherwise an error is raised, and a larger `up_to` is needed.

A palindromic numerator means that the ring of invariants is Gorenstein:

```@example hs
is_palindromic(numerator(h))
```

## Choosing a method

- `:ring` (the default) is Newton's recursion in the representation ring.  It computes
  the full representations, but handles each irrep only once instead of all its weights.
- `:torus` (only for `hilbert_series`) expands the Molien–Weyl integrand on the weights.  It is
  faster for small rank and high degree, by one to two orders of magnitude for binary forms (su(2)), and several times
  at rank 2.  From rank 3 on, `:ring` is usually faster, unless the degree is high.  It is also the
  independent check of the other two, which both rely on Adams operations.
- `:pieces` multiplies the symmetric and exterior powers of the generators.  It is slower,
  and checks `:ring` against `plethysm`.

## See Also

- [API Reference: Hilbert Series](../api/hilbert_series.md)
