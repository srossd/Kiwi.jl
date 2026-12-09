"""
    dimension(rep::Irrep)

Compute the dimension of an irreducible representation using Weyl's dimension formula:
dim(λ) = ∏_{α > 0} (λ+ρ, α) / (ρ, α)
where the product is over all positive roots α, and ρ is the Weyl vector.
"""
function dimension(rep::Irrep)
    return Int(_dimension(algebra_data(rep.algebra), rep.dynkin_labels))
end

"""
    quadratic_casimir(rep::Irrep)

Compute the quadratic Casimir invariant C_2(rep).
The eigenvalue is given by (λ, λ + 2ρ) / 2 where ρ is the Weyl vector and the
invariant form is normalised so that long roots have squared length 2.
With this normalization C_2(adjoint) = h^∨ (the dual Coxeter number) and,
e.g., C_2 = (N²-1)/(2N) for the fundamental of SU(N).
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

Compute the Dynkin index (also known as the second index) of the representation,
I(λ) = C_2(λ) dim(λ) / dim(g).

With the normalization of [`quadratic_casimir`](@ref), the adjoint representation has
index h^∨ (the dual Coxeter number) and the fundamental of SU(N) has index 1/2.
(This is half of the index tabulated by Slansky, where I(fundamental of SU(N)) = 1.)
"""
function dynkin_index(rep::Irrep)
    g = rep.algebra
    
    d = dimension(rep)
    c2 = quadratic_casimir(rep)
    dim_g = dimension(g)
    
    # Dynkin index formula
    return d * c2 / dim_g
end