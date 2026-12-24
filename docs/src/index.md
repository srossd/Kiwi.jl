# LieKiwi.jl

```@raw html
<p align="center"><img src="assets/logo.svg" alt="LieKiwi.jl logo" width="220"></p>
```

*A Julia package for Lie algebra representation theory*

LieKiwi.jl provides efficient tools for working with Lie algebras and their
representations:
- characters, tensor products, plethysms and Weyl groups;
- products of simple algebras with u(1) factors;
- branching rules to regular and special subalgebras, with a plethysm method for su(N), so(N) and sp(N);
- plethystic exponentials and logarithms, and Hilbert series of invariants and covariants;
- real forms: classification, K-types, reality of representations and complex conjugation;
- explicit representation matrices, Clebsch–Gordan coefficients and recoupling
  symbols (F, R, 1j, 2j, 3j) for every compact simple Lie algebra;
- 9j symbols and general contractions of invariant tensors, exact or in floating point, and an
  interface to [TensorKit.jl](https://github.com/QuantumKitHub/TensorKit.jl).

## Quick Example

```@example
using LieKiwi

# Create SU(3) and fundamental representations
fund = Irrep(SU(3), 1, 0)
anti_fund = conjugate(fund)

# Compute tensor products
println("3 ⊗ 3̄ = ", fund ⊗ anti_fund)

# Check if trivial representation appears
trivial = Irrep(SU(3), 0, 0)
result = fund ⊗ anti_fund
println("Multiplicity of trivial: ", result[trivial])

# Compute characters
char = character(fund)
println("Dimension: ", sum(wm.multiplicity for wm in char))

# Branch su(5) to su(3) × su(2) × u(1)
e = levi_embedding(SU(5), [3])
println("5̄ → ", decompose(Irrep(SU(5), 0, 0, 0, 1), e))
```

## Installation

LieKiwi is not yet registered; install it from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/srossd/LieKiwi.jl")
```

## Contents

```@contents
Pages = [
    "guide/getting_started.md",
    "guide/lie_algebras.md",
    "guide/representations.md",
    "guide/characters.md",
    "guide/tensor_products.md",
    "guide/weyl_groups.md",
    "guide/products_branching.md",
    "guide/hilbert_series.md",
    "guide/recoupling.md",
    "guide/real_forms.md",
]
Depth = 2
```

## Index

```@index
```
