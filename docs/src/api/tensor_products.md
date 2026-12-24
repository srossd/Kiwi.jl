# Tensor Products API

## Computing Tensor Products

```@autodocs
Modules = [LieKiwi]
Pages = ["reducible.jl"]
Order = [:function]
Filter = t -> t == LieKiwi.tensor_product
```

## Plethysms

```@autodocs
Modules = [LieKiwi]
Pages = ["plethysms.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.plethysm, LieKiwi.symmetric_power, LieKiwi.antisymmetric_power]
```

## Products of `cosh` factors over weights

```@autodocs
Modules = [LieKiwi]
Pages = ["cosh_product.jl"]
Order = [:function]
Filter = t -> t == LieKiwi.cosh_product
```

## Unicode Operator

```julia
rep1 ⊗ rep2  # Same as tensor_product(rep1, rep2)
```

Type `\otimes<TAB>` in Julia REPL to get ⊗.
