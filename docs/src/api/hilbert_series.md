# Hilbert Series API

## Graded series

```@docs
GradedSeries
degree_bound
gradings
coefficients(::GradedSeries)
truncate(::GradedSeries, ::Integer)
substitute(::GradedSeries)
```

## Plethystic exponential and logarithm

```@docs
plethystic_exp
graded_generators
plethystic_log
```

## Invariants and covariants

```@docs
invariants
hilbert_series
```

## Rational functions

```@docs
RationalHilbertSeries
rational_hilbert_series
verified_to
is_palindromic
```
