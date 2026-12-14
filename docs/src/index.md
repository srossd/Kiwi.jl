# Kiwi.jl

```@raw html
<p align="center"><img src="assets/logo.svg" alt="Kiwi.jl logo" width="220"></p>
```

*A Julia package for Lie algebra representation theory*

Kiwi.jl provides efficient tools for working with Lie algebras and their
representations: characters, tensor products, plethysms and Weyl groups, and explicit
representation matrices, Clebsch–Gordan coefficients and recoupling symbols (F, R, 1j,
2j, 3j) for every compact simple Lie algebra.

## Quick Example

```@example
using Kiwi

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
```

## Installation

Kiwi is not yet registered; install it from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/srossd/Kiwi.jl")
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
    "guide/recoupling.md",
]
Depth = 2
```

## Index

```@index
```
