using MinimumVarianceAnalysis
using JuliaSpacePhysicsDocs

build_docs(
    MinimumVarianceAnalysis;
    pages = [
        "Home" => "index.md",
        "Method" => "method.md",
        "Validation" => "validation.md",
        "API" => "api.md",
    ],
)
