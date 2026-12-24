# Recoupling API

## Modules and generators

```@docs
irrep_module
generators(::Irrep)
basis_weights
gt_patterns
```

## Clebsch–Gordan coefficients

```@docs
intertwiner
fusion_tensor
```

## Recoupling symbols

```@docs
nsymbol
fsymbol
rsymbol
asymbol
bsymbol
onej
twoj
threej
SqrtRational
```

## 9j symbols and diagrams

```@docs
ninej
contract_diagram
symmetric_channels
```

## Invariant tensors (TensorKit)

```@docs
fusion_vertex
invariant_vertex
cup_tensor
generator_tensor
f_tensor
d_tensor
tensorkit_space
tensorkit_sector
```

## Caches

```@docs
clear_recoupling_cache!
enable_disk_cache!
disable_disk_cache!
clear_disk_cache!
disk_cache_info
```

Modules are built lazily, by depth: a recoupling symbol only builds the weight spaces
it touches (for an F-symbol with small `b`, `c`, the top layers of `a`, `e`, `d`).
`irrep_module` and `generators` always return complete modules.
