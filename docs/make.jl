using Documenter
using LieKiwi

makedocs(
    sitename = "LieKiwi.jl",
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://srossd.github.io/LieKiwi.jl",
        assets = String[],
        repolink = "https://github.com/srossd/LieKiwi.jl",
    ),
    modules = [LieKiwi],
    checkdocs = :none,  # Don't require all docstrings to be documented
    warnonly = [:cross_references, :missing_docs, :example_block, :autodocs_block],  # Allow warnings
    pages = [
        "Home" => "index.md",
        "User Guide" => [
            "Getting Started" => "guide/getting_started.md",
            "Lie Algebras" => "guide/lie_algebras.md",
            "Representations" => "guide/representations.md",
            "Characters" => "guide/characters.md",
            "Tensor Products" => "guide/tensor_products.md",
            "Weyl Groups" => "guide/weyl_groups.md",
            "Products and Branching" => "guide/products_branching.md",
            "Hilbert Series" => "guide/hilbert_series.md",
            "Recoupling Coefficients" => "guide/recoupling.md",
            "Real Forms" => "guide/real_forms.md",
        ],
        "API Reference" => [
            "Types" => "api/types.md",
            "Lie Algebras" => "api/algebras.md",
            "Representations" => "api/representations.md",
            "Characters" => "api/characters.md",
            "Tensor Products" => "api/tensor_products.md",
            "Weyl Groups" => "api/weyl.md",
            "Products and Branching" => "api/products.md",
            "Hilbert Series" => "api/hilbert_series.md",
            "Recoupling" => "api/recoupling.md",
            "Real Forms" => "api/real_forms.md",
        ],
    ],
)

deploydocs(
    repo = "github.com/srossd/LieKiwi.jl.git",
    devbranch = "main",
    push_preview = true,
)
