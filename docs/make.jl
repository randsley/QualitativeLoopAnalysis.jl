using QualitativeLoopAnalysis
using Documenter
using DocumenterCitations

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style = :authoryear)

DocMeta.setdocmeta!(QualitativeLoopAnalysis, :DocTestSetup, :(using QualitativeLoopAnalysis);
                    recursive = true)

makedocs(;
    modules = [QualitativeLoopAnalysis],
    authors = "Nigel Randsley",
    sitename = "QualitativeLoopAnalysis.jl",
    repo = Remotes.GitHub("randsley", "QualitativeLoopAnalysis.jl"),
    plugins = [bib],
    format = Documenter.HTML(;
        canonical = "https://randsley.github.io/QualitativeLoopAnalysis.jl",
        edit_link = "main",
    ),
    pages = [
        "Home" => "index.md",
        "API" => "api.md",
        "References" => "references.md",
    ],
)

deploydocs(;
    repo = "github.com/randsley/QualitativeLoopAnalysis.jl",
    devbranch = "main",
)
