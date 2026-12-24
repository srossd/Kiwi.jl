# Products, u(1) Factors and Branching Rules

## u(1) factors

`U1` is the abelian algebra u(1).  It is a separate type from `LieAlgebra`, so the
Weyl-group and Dynkin-label kernels of the simple algebras are not affected.
Charges are exact and may be negative.  The charge type is a parameter: the default
is `Rational{Int}` (whose arithmetic is overflow-checked), and `Rational{BigInt}` or
`AffineCharge` are also available.

```@example prod
using LieKiwi
Y = U1(:Y; normalization = 3//5)      # GUT-normalized hypercharge
q = U1Irrep(Y, -1//2)
dynkin_index(q)                       # κ q² = 3/20
```

The normalization `κ` fixes the generator: the quadratic Casimir and Dynkin index
of the charge-`q` irrep are `κ q²`, and the charge inner product is `2κ q q′`.
This matches the simple-algebra convention, in which the fundamental of su(n) has
index 1/2.  A generic dilatation `Δ₀ + k/2` is an `AffineCharge`:

```@example prod
Δ₀ = AffineCharge(:Δ₀)
D = U1(:D; charge_type = AffineCharge)
charge(tensor_product(U1Irrep(D, Δ₀ + 1//2), U1Irrep(D, Δ₀)))
```

An `AffineCharge` is a linear form in any number of symbols.  Linear combinations
of charges from different symbolic u(1)s are fine, as in a basis change that mixes
them.  `substitute` then specializes some or all of the symbols.  With `charge_type`,
it also turns the u(1)s into numeric ones, so the result can be compared with a
computation done with numbers from the start:

```@example prod
x, y = AffineCharge(:x), AffineCharge(:y)
A, B = U1(:A; charge_type = AffineCharge), U1(:B; charge_type = AffineCharge)
e = change_u1_basis(identity_embedding(A × B), [1 -1; 1 1])
X = decompose((A × B)(x, y), e)
```

```@example prod
substitute(X, :x => 1//2, :y => -1//2; charge_type = Rational{Int})
```

Products of two non-constant charges stay undefined.  Quadratic quantities (Casimirs,
Dynkin indices, anomalies) need numeric charges.

## Product algebras

`ProductAlgebra` (or `×`) stores its factors as a tuple.  You can create irreps by
calling the algebra, with Dynkin labels for the simple factors and charges for the
u(1)s:

```@example prod
G = SU(3) × SU(2) × Y
Q = G([1, 0], [1], 1//6)
dimension(Q), dimension_label(Q), conjugate(Q)
```

The following are computed factor by factor: dimension, conjugation, congruency
class, Frobenius–Schur indicator, (lazy) characters and tensor products.  Casimirs
and Dynkin indices give one value per factor.  The Dynkin index of factor `a` is
`index(Rₐ) · ∏_{b≠a} dim R_b`:

```@example prod
quadratic_casimir(Q), dynkin_index(Q)
```

```@example prod
Q ⊗ conjugate(Q)
```

`anomaly_coefficient(R, legs...)` gives the triangle anomalies of a product
representation.  The legs are factor indices: u(1)³, u(1)·s², the purely
non-abelian s³, and the mixed gravitational anomaly of a single u(1).  Every other
combination vanishes because simple generators are traceless.  The full Standard
Model generation is anomaly free:

```@example prod
gen = G([1, 0], [1], 1//6) + G([0, 1], [0], -2//3) + G([0, 1], [0], 1//3) +
      G([0, 0], [1], -1//2) + G([0, 0], [0], 1)
anomaly_coefficient(gen, 3, 3, 3), anomaly_coefficient(gen, 3, 2, 2),
anomaly_coefficient(gen, 3, 1, 1), anomaly_coefficient(gen, 1, 1, 1), anomaly_coefficient(gen, 3)
```

For a simple irrep, `anomaly_coefficient(R)` is the cubic anomaly `A(R)`, normalized
to `A(□) = 1`.  It is non-zero only for su(N) with N ≥ 3, and for so(6) ≅ su(4):

```@example prod
anomaly_coefficient(Irrep(SU(5), [0, 1, 0, 0])), anomaly_coefficient(Irrep(SU(5), [0, 0, 0, 1])),
anomaly_coefficient(Irrep(SU(5), [2, 0, 0, 0])), anomaly_coefficient(Irrep(SO(10), [0, 0, 0, 0, 1]))
```

## Flattened weights

A weight of a product is written as one vector: the factor weights are concatenated,
and each u(1) contributes its charge as one extra coordinate.  The product Weyl group
acts block by block (`reflect_to_dominant(G, x)`, `weyl_orbit(G, x)`,
`is_dominant(G, x)`).  `flat_character` lists all weights of a representation, and
`decompose_character` decomposes any Weyl-invariant character into irreps by
repeatedly removing the highest weight.  The decomposition is slow, but it does not
use any of the fast paths, so it serves as an independent check.  For example,
`tensor_product(R1, R2; method = :character)` uses it.

## Plethysms

The plethysms of product irreps use Kronecker coefficients:
`s_λ[V ⊠ W] = Σ g(λ,μ,ν) s_μ[V] ⊠ s_ν[W]`.  The plethysms of reducible representations
use Littlewood–Richardson coefficients.  Both sets of coefficients are computed from
the symmetric-group character tables (`kronecker_coefficient`,
`littlewood_richardson_coefficient`).  `method = :character` instead builds the
result on flattened weights.

```@example prod
symmetric_power(2, (SU(2) × SU(3))([1], [1, 0]))
```

## Branching rules

An `Embedding` stores a projection matrix from flattened weights of the big algebra
to flattened weights of the subalgebra.  `decompose(R, e)` projects the weights of
`R` and then repeatedly removes the highest dominant weight together with the
character of its irrep.

Regular subalgebras are read off the extended Dynkin diagram.  Node `0` is the
extended node, and each deleted node beyond the first contributes a u(1).  The
normalization `κ` of each u(1) is induced from the big algebra.  For su(5), the
standard hypercharge is a rescaling, and the GUT value κ = 3/5 then follows
automatically:

```@example prod
e = levi_embedding(SU(5), [3])                 # = regular_embedding(SU(5), [0, 3])
eY = change_u1_basis(e, fill(-1//6, 1, 1); names = [:Y])
eY.target
```

```@example prod
decompose(Irrep(SU(5), [0, 0, 0, 1]), eY)      # 5̄ = (3̄,1)_{1/3} ⊕ (1,2)_{-1/2}
```

```@example prod
decompose(Irrep(SU(5), [0, 1, 0, 0]), eY)      # 10 = (3,2)_{1/6} ⊕ (3̄,1)_{-2/3} ⊕ (1,1)_1
```

The tables of special maximal subalgebras of the exceptional algebras come from
Slansky, Yamatsu (arXiv:1511.08771) and Kim et al., as compiled in LieART.  LieART
uses the same Dynkin conventions as LieKiwi:

```@example prod
special_subalgebras(E_series(6))
```

```@example prod
decompose(Irrep(E_series(7), [0, 0, 0, 0, 0, 1, 0]), special_embedding(E_series(7), F_series(4) × SU(2)))
```

For the classical algebras, `embedding_from_rep(R)` builds the subalgebra of
`su(N)`, `so(N)` or `sp(N)` defined by an `N`-dimensional representation `R`.
Examples are `g₂ ⊂ so(7)` and `su(2) × su(3) ⊂ su(6)`.  `principal_embedding(g)`
gives the principal su(2).  Embeddings can mix factors, for example
`diagonal_embedding`.  They can also be composed (`e2 ∘ e1`) and combined block by
block (`product_embedding`).

```@example prod
decompose((SU(2) × SU(2))([1], [1]), diagonal_embedding(SU(2) × SU(2)))
```

Projections are exact.  Rows for simple factors are evaluated with checked integer
arithmetic.  Rows for u(1) factors are evaluated in `Rational{Int}`, and fall back
to `Rational{BigInt}` on overflow.  If a projected charge does not fit the charge
type of the target u(1), you get an error that suggests a wider type.

### Branching out of su(N), so(N) and sp(N) by plethysm

When the source algebra is classical, there is a second method,
`decompose(R, e; method = :plethysm)`.  It works for every embedding: regular or
special, and into products with u(1) factors.

1. The projection matrix maps the weights `±eᵢ` of the defining representation to
   weights of the subalgebra.  These give `V`, the restriction of the defining
   representation.
2. An irrep of the classical algebra is a Schur function `s_λ[V]` for su(N), or a
   Koike–Terada universal character `o_λ[V]` or `sp_λ[V]` for so(N) and sp(N).
3. Spinors are the restricted Dirac spinor, obtained from `cosh_product`, times such
   characters.
4. For so(2n), the irreps `L` and `L̄` (with `Lₙ → -Lₙ`) differ by
   `∏(x^{wᵢ} - x^{-wᵢ})` or `∏(x^{wᵢ/2} - x^{-wᵢ/2})` times another universal
   character.

Only characters of the subalgebra enter, so the weights of the large irrep are
never listed.

The default, `method = :auto`, uses the plethysm when the subalgebra has at most half
the rank of the source algebra, or when the irrep is too large to list its weights.
Otherwise it projects.  For example, take `so(26) ⊃ f₄` through the 26 of f₄:

```@example prod
e = embedding_from_rep(Irrep(F_series(4), [0, 0, 0, 1]))
R = Irrep(SO(26), [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1])
dimension(R)
```

```@example prod
X = decompose(R, e)            # milliseconds; the weights of R are never listed
dimension(X) == dimension(R)
```

```@example prod
decompose(Irrep(SO(26), [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]), e)   # the 4096 spinor
```
