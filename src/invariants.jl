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