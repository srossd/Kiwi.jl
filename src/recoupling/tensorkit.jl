# Interface to TensorKit.  The functions are declared here; their methods live in the
# package extensions ext/KiwiTensorKitSectorsExt.jl (sectors) and ext/KiwiTensorKitExt.jl
# (invariant tensors and their contraction).

"""
    tensorkit_sector(g; T = Float64) -> Type
    tensorkit_sector(r; T = Float64) -> sector

The TensorKitSectors.jl sector type of the irreps of the algebra `g`, and the sector of
the irrep `r`.  `g` is a [`LieAlgebra`](@ref), a [`U1`](@ref) or a
[`ProductAlgebra`](@ref), and `r` an irrep of one of these.

For a simple algebra the sector's `Nsymbol`, `Fsymbol`, `Rsymbol`, `fusiontensor`, `dim`,
`dual` and `frobenius_schur_phase` are Kiwi's [`nsymbol`](@ref), [`fsymbol`](@ref),
[`rsymbol`](@ref), [`fusion_tensor`](@ref), `dimension`, `conjugate` and
[`onej`](@ref), in the lowering basis and with floating-point scalar type `T`.
`Irrep(s)` converts back.  A u(1) sector carries any rational charge (the name and
normalization of the `U1` are not part of the sector); a product algebra gives a
`ProductSector` of the sectors of its factors.

Available after `using TensorKitSectors` (or TensorKit), through a package extension.
"""
function tensorkit_sector end

"""
    tensorkit_space(r; T = Float64)

The TensorKit space `V_r` of the representation `r`: an irrep (of a simple algebra, u(1) or a
product), a [`Rep`](@ref) or a [`ProductRep`](@ref), with its multiplicities as degeneracies.

`V_r'` (TensorKit's dual space) and `V_r̄` are isomorphic but different spaces; use
[`cup_tensor`](@ref) to contract a leg in `r` with a leg in `r̄`.  Needs TensorKit.
"""
function tensorkit_space end

"""
    fusion_vertex(a, b, c, [μ]; T = Float64) -> TensorMap

The isometric intertwiner `V_a ⊗ V_b ← V_c` as a TensorKit tensor.  As an array it is
`fusion_tensor(a, b, c)[:, :, :, μ]`.  Needs TensorKit.

`μ` selects the multiplicity channel.  It is one of

* an integer;
* a vector `u` of coefficients, for the combination `Σ_μ u[μ] · (channel μ)`;
* `:`, for all channels at once: the result is `V_a ⊗ V_b ← V_c ⊗ M`, where `M` is `N`
  copies of the trivial irrep and its index is `μ`.

It may be left out when `c` appears exactly once in `a ⊗ b`.
"""
function fusion_vertex end

"""
    invariant_vertex(a, b, c, [μ]; T = Float64) -> TensorMap

The normalized invariant of `V_a ⊗ V_b ⊗ V_c`, as a TensorKit tensor
`V_a ⊗ V_b ⊗ V_c ← 1`.  As an array it is `threej(a, b, c)[:, :, :, μ]`, with `Σ |·|² = 1`.
`μ` is as in [`fusion_vertex`](@ref), for `a ⊗ b → c̄` (`:` gives
`V_a ⊗ V_b ⊗ V_c ← M`).  Needs TensorKit.
"""
function invariant_vertex end

"""
    cup_tensor(a; T = Float64) -> TensorMap

The invariant of `V_a ⊗ V_ā` as a TensorKit tensor `V_a ⊗ V_ā ← 1`; as an array it is the
orthogonal matrix [`twoj`](@ref)`(a)`.  Needs TensorKit.

It is what joins a leg in `a` to a leg in `ā`:

```julia
Z = cup_tensor(a)
@tensor x[…] := s[… i …] * conj(Z[i j]) * t[… j …]     # i in V_a, j in V_ā
```

The order matters for pseudoreal `a`: `cup_tensor(ā)[j i] = onej(a) · cup_tensor(a)[i j]`.
"""
function cup_tensor end

"""
    generator_tensor(r::Irrep; T = Float64) -> TensorMap

The action `V_r ← V_adj ⊗ V_r` of the Lie algebra on the irrep `r`, `x ⊗ v ↦ x·v`.
Needs TensorKit.

The basis of `V_adj` is orthonormal for the invariant form in which long roots have
length² 2 and `C₂` is [`quadratic_casimir`](@ref).  So with `t = generator_tensor(r)`,
`t * t' = C₂(r) · id` and `tr_r(x† y) = dynkin_index(r) ⟨x, y⟩`, as for the usual
hermitian generators `Tᵃ`.  All irreps of an algebra use the same identification of `V_adj`
with the algebra, fixed by asking that the basis vector whose weight is the first simple root be
a positive multiple of `E₁`.  Hence `[x, y]·v = x·(y·v) − y·(x·v)` with `[x, y]` given by
[`f_tensor`](@ref).
"""
function generator_tensor end

"""
    f_tensor(g::LieAlgebra; T = Float64) -> TensorMap

The Lie bracket `V_adj ← V_adj ⊗ V_adj`, `x ⊗ y ↦ [x, y]`; equal to
[`generator_tensor`](@ref) of the adjoint, so `f * f' = h^∨ · id`.  It is `i fᵃᵇᶜ` written in Kiwi's
weight basis of the adjoint, in which its entries are real.  Needs TensorKit.
"""
function f_tensor end

"""
    d_tensor(g::LieAlgebra; T = Float64) -> TensorMap

The symmetric invariant `dᵃᵇᶜ` of su(n), n ≥ 3, as a map `V_adj ← V_adj ⊗ V_adj`:
`d(x, y)` is the traceless part of the anticommutator `{x, y}` in the defining irrep
`[1, 0, …, 0]`, as in `{Tᵃ, Tᵇ} = δᵃᵇ/n + dᵃᵇᶜ Tᶜ`.  So `d * d' = (n² − 4)/n · id`.  Needs TensorKit.
"""
function d_tensor end

"""
    ninej(j₁, j₂, j₁₂, j₃, j₄, j₃₄, j₁₃, j₂₄, J; T = Float64) -> Array{T, 6}

The 9j recoupling coefficient

    ⟨((j₁ j₂)j₁₂ (j₃ j₄)j₃₄) J | ((j₁ j₃)j₁₃ (j₂ j₄)j₂₄) J⟩ ,

read along the rows of the 9j symbol `{j₁ j₂ j₁₂; j₃ j₄ j₃₄; j₁₃ j₂₄ J}`.  Its six indices
are the multiplicity labels of the three rows, `(j₁ j₂ → j₁₂)`, `(j₃ j₄ → j₃₄)`,
`(j₁₂ j₃₄ → J)`, then of the three columns, `(j₁ j₃ → j₁₃)`, `(j₂ j₄ → j₂₄)`,
`(j₁₃ j₂₄ → J)`.  Like [`fsymbol`](@ref) it is a unitary matrix, from the row labels
`(j₁₂, j₃₄, μ…)` to the column labels `(j₁₃, j₂₄, ν…)`.  It is related to Wigner's
symbol for su(2) by

    ninej = √((2j₁₂+1)(2j₃₄+1)(2j₁₃+1)(2j₂₄+1)) · {9j}.

The arguments are irreps of a simple algebra, or of a product algebra.  Needs TensorKit.
"""
function ninej end

"""
    contract_diagram(vertices, irreps; open = nothing, T = Float64)

Contract a network of invariant tensors.  Needs TensorKit.

* `irreps` maps each edge label to its irrep (a `Dict`, a `NamedTuple` or a vector of pairs).
* `vertices` is a vector with one entry per vertex:
    - `(:a, :b, :c)`, the invariant [`invariant_vertex`](@ref) of its three legs, for every
      multiplicity label;
    - `(:a, :b, :c) => μ`, one channel (an integer) or a combination of channels (a vector);
    - `(:a, :b, …) => t`, any invariant tensor `t` in `V_a ⊗ V_b ⊗ … ← 1`, with any number
      of legs.

An edge label that appears twice is contracted.  Its first appearance (in the order of
`vertices`) is a leg in the irrep `irreps[label]`, its second a leg in the conjugate irrep, and
they are joined with [`cup_tensor`](@ref) of the first.  For a pseudoreal irrep, or a
self-conjugate one written as conjugate, exchanging the two ends can change the sign.
A label that appears once is an open leg; `open` lists these labels in the order wanted for the
result (default: order of appearance).

A closed diagram gives a number and an open one a TensorMap `V_open₁ ⊗ … ← 1`.  If some
vertices have no `μ` or tensor, the result is an array of these, with one index per such vertex, in order.

The contraction order is optimized automatically.

```julia
o = Irrep(SU(3), 1, 1)
# tetrahedron: size (2, 2, 2, 2), one multiplicity index per vertex
contract_diagram([(1, 2, 3), (1, 5, 6), (2, 6, 4), (3, 4, 5)], Dict(i => o for i in 1:6))
```
"""
function contract_diagram end

# ---------------------------------------------------------------------------
# The Lie algebra action in the multiplicity basis of adj ⊗ r → r
# ---------------------------------------------------------------------------

# Basis vectors x_i of V_adj whose weight is the simple root α_i, and the numbers s_i for which
# x_i = s_i E_i under the identification of V_adj with the algebra (see `generator_tensor`).
function _simple_root_vectors(g::LieAlgebra, ::Type{T}) where {T}
    adj = adjoint_irrep(g)
    n = lie_rank(g)
    C = cartan_matrix(g)
    weights = basis_weights(adj)
    idx = [findfirst(==(C[i, :]), weights)::Int for i in 1:n]
    # |s_i|: ⟨E_i, E_i⟩ = 4/(α_i, α_i) in the form with C₂ = quadratic_casimir
    len2 = [(w = Weight(g, C[i, :]); inner_product(w, w)) for i in 1:n]
    s = [sqrt(T(len2[i])) / 2 for i in 1:n]
    # signs: F_i x_i = −s_i H_i, and ⟨H_i, H_j⟩ < 0 for neighbours in the Dynkin diagram
    F = generators(adj; T)[2]
    h = [Vector(F[i][:, idx[i]]) for i in 1:n]
    done = [1]
    for i in done, j in 1:n
        (j in done || C[i, j] == 0) && continue
        sign(s[i]) * dot(h[i], h[j]) > 0 && (s[j] = -s[j])
        push!(done, j)
    end
    return idx, s
end

# u with (x·v) = Σ_μ u[μ] φ_μ†(x ⊗ v), φ_μ the intertwiners r → adj ⊗ r
function _generator_coefficients(r::Irrep, ::Type{T}) where {T}
    return _memo((:generator, r.algebra, r.dynkin_labels, T)) do
        X = intertwiner(adjoint_irrep(r.algebra), r, r; T)
        idx, s = _simple_root_vectors(r.algebra, T)
        pos = Dict(a => i for (i, a) in enumerate(idx))
        d = dimension(X.Mb)
        A = [spzeros(T, d, d) for _ in idx, _ in 1:X.N]          # A[i, μ][w, v]
        X.N == 0 || _foreach_coefficient(X) do a, v, w, μ, c
            i = get(pos, a, 0)
            (i == 0 || iszero(c)) || (A[i, μ][w, v] = c)
        end
        E = generators(r; T)[1]
        G = T[sum(dot(A[i, μ], A[i, ν]) for i in eachindex(idx)) for μ in 1:X.N, ν in 1:X.N]
        b = T[sum(s[i] * dot(A[i, μ], E[i]) for i in eachindex(idx)) for μ in 1:X.N]
        u = X.N == 0 ? b : G \ b
        res = maximum(norm(s[i] * E[i] - sum(u[μ] * A[i, μ] for μ in 1:X.N; init = spzeros(T, d, d)))
                      for i in eachindex(idx))
        res < sqrt(_tol(T)) * (1 + norm(u)) || error("the action on $r is not in the span of its intertwiners")
        return u
    end::Vector{T}
end
