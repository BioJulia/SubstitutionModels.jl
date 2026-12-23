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
    # A pull request preview should leave the shared release links alone.
    preview = get(ENV, "GITHUB_EVENT_NAME", "") == "pull_request"
    options = preview ? (; versions = nothing) : NamedTuple()
    deploydocs(;
        repo = "github.com/BioJulia/SubstitutionModels.jl.git",
        push_preview = true,
        options...
    )
end
