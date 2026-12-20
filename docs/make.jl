using Bcube
using BcubeCGNS
using Documenter

makedocs(;
    root = @__DIR__,
    modules = [BcubeCGNS],
    sitename = "BcubeCGNS",
    checkdocs = :none,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        edit_link = :commit,
    ),
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "Reader support" => "reader-coverage.md",
            "Eclipps conventions" => "eclipps-conventions.md",
            "JuliaC" => "juliac.md",
            "WebAssembly" => "wasm.md",
        ],
        "API reference" => "api.md",
    ],
)
