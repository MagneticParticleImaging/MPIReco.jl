using Documenter, Literate, MPIReco
# loaded before the pages, which draw with it
using CairoMakie

# Pages are Literate scripts in literate/<section>/, rendered to src/generated/<section>/ and run
# when the documentation is built, so that they also test the package.
const LITERATE = joinpath(@__DIR__, "literate")
const GENERATED = joinpath(@__DIR__, "src", "generated")
for dir in readdir(LITERATE), file in filter(endswith(".jl"), readdir(joinpath(LITERATE, dir)))
  Literate.markdown(joinpath(LITERATE, dir, file), joinpath(GENERATED, dir); documenter=true)
end

DocMeta.setdocmeta!(MPIReco, :DocTestSetup, :(using MPIReco); recursive=true)

makedocs(;
  modules=[MPIReco],
  sitename="MPIReco.jl",
  pagesonly=true,
  warnonly=get(ENV, "DOCS_DRAFT", "") == "1" ? [:cross_references, :missing_docs] : Symbol[],
  checkdocs=:exports,
  authors="Tobias Knopp, Martin Möddel, Niklas Hackelberg, Patryk Szwargulski and contributors",
  repo=Remotes.GitHub("MagneticParticleImaging", "MPIReco.jl"),
  format=Documenter.HTML(;
    prettyurls=get(ENV, "CI", "false") == "true",
    canonical="https://magneticparticleimaging.github.io/MPIReco.jl",
    edit_link="master",
    collapselevel=1,
  ),
  # Diataxis: tutorials to learn, how-to guides for tasks, explanation for understanding,
  # reference for looking things up
  pages=[
    "Home" => "index.md",
    "Getting Started" => "generated/examples/getting_started.md",
    "Tutorials" => [
      "Single-Patch Reconstruction" => "generated/tutorials/single_patch.md",
      "Multi-Patch Reconstruction" => "generated/tutorials/multi_patch.md",
      "Multi-Contrast Reconstruction" => "generated/tutorials/multi_contrast.md",
      "Compressed System Matrices" => "generated/tutorials/compression.md",
      "Periodic Motion" => "generated/tutorials/motion.md",
    ],
    "How-To Guides" => [
      "Data" => [
        "Select Frequency Components" => "generated/howto/frequencies.md",
        "Correct the Background" => "generated/howto/background.md",
        "Average and Group Periods" => "generated/howto/periods.md",
      ],
      "Reconstruction" => [
        "Configure a Reconstruction with Plans" => "generated/howto/plans.md",
        "Choose the Image Grid" => "generated/howto/grid.md",
        "Choose a Solver" => "generated/howto/solver.md",
        "Use Penalties and Constraints" => "generated/howto/penalties.md",
        "Weight the Frequency Components" => "generated/howto/weights.md",
        "Reconstruct Hands-Free" => "generated/howto/handsfree.md",
        "Reconstruct in Two Steps" => "generated/howto/two_step.md",
        "Reconstruct from Arrays" => "generated/howto/arrays.md",
        "Observe a Reconstruction with Callbacks" => "generated/howto/callbacks.md",
        "Cache Intermediate Results" => "generated/howto/caching.md",
        "Run a Reconstruction on the GPU" => "generated/howto/gpu.md",
        "Distribute a Reconstruction" => "generated/howto/distributed.md",
      ],
      "Operators" => [
        "Load System Matrices as Operators" => "generated/howto/operators.md",
        "Simulate a Measurement" => "generated/howto/simulation.md",
      ],
      "Custom Components" => [
        "Add Parameters of Your Own" => "generated/howto/own_parameters.md",
        "Add an Imaging Model" => "generated/howto/own_model.md",
        "Add a Reconstruction Algorithm" => "generated/howto/own_algorithm.md",
        "Provide Plans in a Package" => "generated/howto/own_package.md",
      ],
    ],
    "Explanation" => [
      "Package Architecture" => "explanation/architecture.md",
      "What an MPI Scanner Measures" => "generated/explanation/measurement.md",
      "System Matrices and Calibration" => "generated/explanation/calibration.md",
      "Reconstruction as an Inverse Problem" => "explanation/inverse_problem.md",
      "Imaging Operators" => "generated/explanation/operators.md",
    ],
    "Reference" => [
      "Reconstruction Parameters" => "reference/parameters.md",
      "API" => [
        "Algorithms and Plans" => "reference/plans.md",
        "Preprocessing" => "reference/preprocessing.md",
        "Imaging Models" => "reference/models.md",
        "Solvers and Weights" => "reference/solvers.md",
        "Operators" => "reference/operators.md",
        "Iterative Problem" => "reference/iterative.md",
      ],
    ],
  ],
)

deploydocs(repo="github.com/MagneticParticleImaging/MPIReco.jl.git", push_preview=true)
