"""
    dimension(rep::Irrep) -> Union{Int, BigInt}

Compute the dimension of an irreducible representation using Weyl's dimension formula:
dim(λ) = ∏_{α > 0} (λ+ρ, α) / (ρ, α)
where the product is over all positive roots α, and ρ is the Weyl vector.

The formula is evaluated exactly.  The result is an `Int` when it fits, and a `BigInt`
when it exceeds `typemax(Int)` (for example Spin(16) `[0,0,0,0,0,2,4,8]`,
dimension ≈ 9.9·10¹⁸).
"""
function dimension(rep::Irrep)
    d = _dimension(algebra_data(rep.algebra), rep.dynkin_labels)
    return d <= typemax(Int) ? Int(d) : d
end

"""
    quadratic_casimir(rep::Irrep)

Compute the quadratic Casimir invariant C_2(rep).
The eigenvalue is given by (λ, λ + 2ρ) / 2 where ρ is the Weyl vector.
This normalization is standard in physics literature.
"""
function quadratic_casimir(rep::Irrep)
    g = rep.algebra
    λ = highest_weight(rep)
    ρ = weyl_vector(g)
    
    # Compute (λ, λ + 2ρ) / 2
    λ_shifted = λ + 2 * ρ
    
    return inner_product(λ, λ_shifted) / 2
end

"""
    dynkin_index(rep::Irrep)

Compute the Dynkin index (also known as the second index) of the representation.
For the adjoint representation, this equals 2h^∨ (twice the dual Coxeter number).
"""
function dynkin_index(rep::Irrep)
    g = rep.algebra
    
    d = dimension(rep)
    c2 = quadratic_casimir(rep)
    dim_g = dimension(g)
    
    # Dynkin index formula
    return d * c2 / dim_g
end
"""
    anomaly_coefficient(rep::Irrep)
    anomaly_coefficient(rep::Rep)

The cubic (perturbative gauge) anomaly coefficient `A(R)`, defined by
`tr_R(T^a {T^b, T^c}) = A(R) · tr_□(T^a {T^b, T^c})` and normalized so that
`A(□) = 1` for the defining representation of su(N), N ≥ 3.  It is an integer, odd
under conjugation, and additive in direct sums.

Only su(N) with N ≥ 3 has a cubic invariant (`d^{abc}`); for every other simple
algebra the anomaly vanishes identically.  The exception is so(6) ≅ su(4): LieKiwi
identifies the nodes (1, 2, 3) of `D_3` with the nodes (2, 1, 3) of `A_3`, so the
spinor `Irrep(D_3, [0, 1, 0])` is the 4 of su(4), with `A = 1`.

The cubic Casimir of su(N) is proportional to `p₃(λ + ρ) = Σᵢ ℓᵢ³`, where the `ℓᵢ`
are the traceless orthogonal coordinates of `λ + ρ`, so
`A(R) = dim(R) p₃(λ_R + ρ) / (N p₃(ω₁ + ρ))`.

```julia
anomaly_coefficient(Irrep(SU(5), [0, 1, 0, 0]))   # Λ² of su(5): N - 4 = 1
anomaly_coefficient(Irrep(SU(5), [0, 0, 0, 1]))   # 5̄: -1
```
"""
function anomaly_coefficient(rep::Irrep)
    g = rep.algebra
    a = rep.dynkin_labels
    if g.series === :D && g.rank == 3
        return anomaly_coefficient(Irrep(A_series(3), [a[2], a[1], a[3]]))
    end
    (g.series === :A && g.rank >= 2) || return 0
    N = g.rank + 1
    p3(labels) = begin
        ℓ = [big(sum(labels[i:end]; init = 0) + N - i) for i in 1:N]   # λ + ρ, eᵢ basis
        s = sum(ℓ)
        sum(((N * x - s) // N)^3 for x in ℓ)
    end
    ω1 = zeros(Int, N - 1); ω1[1] = 1
    A = big(dimension(rep)) * p3(a) / (N * p3(ω1))
    isinteger(A) || error("Non-integral anomaly coefficient (internal error)")
    return _narrow(numerator(A))
end
