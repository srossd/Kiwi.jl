module LieKiwi

using LinearAlgebra
import LinearAlgebra: cross, ×
using SparseArrays
using Serialization: serialize, deserialize
using SHA: sha1
using PrecompileTools: @setup_workload, @compile_workload

# Export main types
export LieAlgebra, Irrep, TensorProduct, WeightMultiplicity, Weight, Rep, Character
export CongruencyClass, WeylWord
export A_series, B_series, C_series, D_series, E_series, F_series, G_series
export SU, SO, Sp

# Export symmetric group types and functions
export Partition, SymmetricIrrep, ConjugacyClass, SymmetricCharacter
export partition_size, conjugacy_class_size, all_partitions, character_table
export hook_length

# Export utility functions
export lie_rank, adjoint_irrep, dual_coxeter_number, cartan_matrix, weyl_vector
export dimension, quadratic_casimir, dynkin_index, dimension_label
export conjugate, is_trivial, is_self_conjugate
export congruency_class
export highest_weight
export tensor_product, plethysm, symmetric_power, antisymmetric_power
export character, dominant_weights, dominant_character
export cosh_product, frobenius_schur_indicator, is_real
export weyl_reflection, simple_reflection, is_dominant, dynkin_labels, inner_product
export reflect_to_dominant, weyl_orbit, weyl_group_order, simple_roots
export longest_weyl_word
export irreps, irreps_up_to_dim, clear_irreps_cache!
export ⊕, ⊗

# Abstract types, u(1) factors, products and branching
export AbstractLieAlgebra, AbstractIrrep
export U1, U1Irrep, AffineCharge, charge, normalization, substitute
export ProductAlgebra, ProductIrrep, ProductRep, ProductCharacter, factors, ×, ⊠
export flat_highest_weight, flat_character, decompose_character
export kronecker_coefficient, littlewood_richardson_coefficient, anomaly_coefficient
export Embedding, decompose, project, projection_matrix, compose
export identity_embedding, product_embedding, diagonal_embedding, change_u1_basis
export regular_embedding, levi_embedding, principal_embedding, embedding_from_rep
export special_embedding, special_subalgebras

# Real forms
export RealForm, real_forms, complexification, maximal_compact, k_embedding
export real_rank, is_compact, is_split, satake_diagram, cartan_decomposition
export cartan_involution, conjugation_map, hermitian_form, reality_type, real_structure

# Graded series, plethystic exponentials and Hilbert series
export GradedSeries, degree_bound, gradings, coefficients
export plethystic_exp, plethystic_log, graded_generators, invariants, hilbert_series
export RationalHilbertSeries, rational_hilbert_series, verified_to, is_palindromic

# Explicit modules and recoupling coefficients
export irrep_module, generators, basis_weights, gt_patterns, clear_recoupling_cache!
export intertwiner, fusion_tensor
export enable_disk_cache!, disable_disk_cache!, clear_disk_cache!, disk_cache_info
export nsymbol, fsymbol, rsymbol, asymbol, bsymbol, onej, twoj, threej, SqrtRational

# Diagrams, and invariant tensors (methods in the TensorKit extensions)
export ninej, contract_diagram, symmetric_channels
export tensorkit_sector, tensorkit_space
export fusion_vertex, invariant_vertex, cup_tensor
export generator_tensor, f_tensor, d_tensor

# Include source files
include("lie_algebras.jl")
include("weights.jl")
include("irreps.jl")
include("core.jl")
include("modular.jl")
include("invariants.jl")
include("characters.jl")
include("weyl.jl")
include("reducible.jl")
include("symmetric.jl")
include("plethysms.jl")
include("cosh_product.jl")
include("u1.jl")
include("products.jl")
include("flat_weights.jl")
include("product_schur.jl")
include("graded_series.jl")
include("hilbert_series.jl")
include("branching.jl")
include("classical_branching.jl")
include("real_forms.jl")
include("recoupling/linalg.jl")
include("recoupling/modules.jl")
include("recoupling/gelfand_tsetlin.jl")
include("recoupling/intertwiners.jl")
include("recoupling/disk_cache.jl")
include("recoupling/symbols.jl")
include("recoupling/diagrams.jl")
include("recoupling/vertex_symmetry.jl")
include("recoupling/real_forms.jl")
include("recoupling/conjugate_diagrams.jl")
include("recoupling/tensorkit.jl")
include("recoupling/precompile.jl")

end # module
