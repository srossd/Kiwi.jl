# Representations API

## Creating Representations

```@autodocs
Modules = [LieKiwi]
Pages = ["irreps.jl"]
Order = [:function]
Filter = t -> t == LieKiwi.adjoint_irrep
```

## Finding Representations

```@autodocs
Modules = [LieKiwi]
Pages = ["irreps.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.irreps_up_to_dim, LieKiwi.clear_irreps_cache!]
```

## Representation Properties

```@autodocs
Modules = [LieKiwi]
Pages = ["irreps.jl", "invariants.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.dimension, LieKiwi.quadratic_casimir, LieKiwi.dynkin_index, LieKiwi.conjugate, LieKiwi.is_self_conjugate, LieKiwi.is_trivial, LieKiwi.dynkin_labels, LieKiwi.congruency_class, LieKiwi.dimension_label]
```
## Reality

```@autodocs
Modules = [LieKiwi]
Pages = ["cosh_product.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.frobenius_schur_indicator, LieKiwi.is_real]
```
