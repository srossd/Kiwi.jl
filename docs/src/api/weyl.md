# Weyl Groups API

## Weyl Reflections

```@autodocs
Modules = [LieKiwi]
Pages = ["weyl.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.weyl_reflection, LieKiwi.simple_reflection]
```

## Dominant Weights

```@autodocs
Modules = [LieKiwi]
Pages = ["weyl.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.is_dominant, LieKiwi.reflect_to_dominant]
```

## Weyl Orbits

```@autodocs
Modules = [LieKiwi]
Pages = ["weyl.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.weyl_orbit, LieKiwi.weyl_group_order]
```
