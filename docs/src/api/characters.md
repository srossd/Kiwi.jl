# Characters API

## Computing Characters

```@autodocs
Modules = [LieKiwi]
Pages = ["characters.jl"]
Order = [:function]
Filter = t -> t in [LieKiwi.character, LieKiwi.dimension, LieKiwi.highest_weight, LieKiwi.dominant_weights]
```

## Dominant characters

```@autodocs
Modules = [LieKiwi]
Pages = ["core.jl"]
Order = [:function]
Filter = t -> t == LieKiwi.dominant_character
```
