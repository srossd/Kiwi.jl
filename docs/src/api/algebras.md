# Lie Algebras API

## Creating Algebras

```@autodocs
Modules = [LieKiwi]
Pages = ["lie_algebras.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.A_series, LieKiwi.B_series, LieKiwi.C_series, LieKiwi.D_series, LieKiwi.E_series, LieKiwi.F_series, LieKiwi.G_series]
```

## Algebra Properties

```@autodocs
Modules = [LieKiwi]
Pages = ["lie_algebras.jl", "cartan.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.lie_rank, LieKiwi.dual_coxeter_number, LieKiwi.cartan_matrix]
```

## Root System

```@autodocs
Modules = [LieKiwi]
Pages = ["weights.jl"]
Order = [:function]
Filter = t -> t == LieKiwi.simple_roots
```
