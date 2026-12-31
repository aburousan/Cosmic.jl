using Cosmic
using Documenter

DocMeta.setdocmeta!(Cosmic, :DocTestSetup, :(using Cosmic); recursive=true)

makedocs(;
    modules=[Cosmic],
    # docstring coverage and cross-reference completeness are tracked but not
    # build-fatal while the API surface is still growing
    warnonly=[:missing_docs, :cross_references],
    authors="Kazi Abu Rousan",
    repo="https://github.com/aburousan/Cosmic.jl/blob/{commit}{path}#{line}",
    sitename="Cosmic.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://aburousan.github.io/Cosmic.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Background & species" => "background.md",
        "Neutrinos" => "neutrinos.md",
        "Thermal history" => "thermal_history.md",
        "BBN" => "bbn.md",
        "Perturbations" => Any[
            "Overview" => "perturbations.md",
            "Equations & derivations" => "perturbation_equations.md",
        ],
        "CMB, lensing & tensors" => "cmb.md",
        "Matter power spectrum" => "matter_power.md",
        "Primordial & inflation" => "primordial.md",
        "Modified gravity" => "modified_gravity.md",
        "Second order & bispectrum" => "second_order.md",
        "Induced gravitational waves" => "sigw.md",
        "Spectral distortions" => "spectral_distortions.md",
        "Automatic derivatives" => "derivatives.md",
        "Published results" => "reproductions.md",
        "API index" => "api.md",
    ],
)

deploydocs(;
    repo="github.com/aburousan/Cosmic.jl",
    devbranch="main",
)
