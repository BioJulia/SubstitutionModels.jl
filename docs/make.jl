using Documenter
using SubstitutionModels

makedocs(
    sitename = "SubstitutionModels",
    format = Documenter.HTML(),
    modules = [SubstitutionModels],
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "Substitution models" => "man/models.md",
            "Q and P matrices" => "man/pqmatrices.md",
            "Provided models & custom models" => "man/modeltypes.md"
        ],
        "Contributing" => "contributing.md"
    ],
    authors = "Justin Angevaare and the SubstitutionModels.jl contributors"
)

if get(ENV, "GITHUB_ACTIONS", "false") == "true"
    deploydocs(
        repo = "github.com/BioJulia/SubstitutionModels.jl.git",
        push_preview = true
    )
end
