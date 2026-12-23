# Package Architecture

MPIReco contains what is specific to the reconstruction of MPI data and builds on general packages
for the rest. This page describes what each package does and how MPIReco itself is organized.

## How the packages fit together

| package | task |
|:--------|:-----|
| [MPIFiles.jl](https://github.com/MagneticParticleImaging/MPIFiles.jl) | reads measurements and calibrations, selects frequency components |
| [Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl) | the image with its grid (`Tomogram`) |
| [RegularizedLeastSquares.jl](https://github.com/JuliaImageRecon/RegularizedLeastSquares.jl) | the solvers, and the computations behind the penalties |
| [LinearOperatorCollection.jl](https://github.com/JuliaImageRecon/LinearOperatorCollection.jl) | general operators, such as weights and transforms |
| [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl) | inverse problems for any modality: an operator, data, penalties and constraints |
| [AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl) | reconstruction algorithms with nested parameters, and plans that store them |
| MPIReco.jl | MPI operators, preprocessing, and the reconstructions as plans |

MRIReco.jl builds on TomographicProblems.jl and AbstractImageReconstruction.jl in the same way, so the
reconstructions of both packages are configured alike.

`using MPIReco` also exports the names of MPIFiles.jl, RegularizedLeastSquares.jl, TomographicProblems.jl and
AbstractImageReconstruction.jl. The functions of Tomograms.jl are loaded with `using Tomograms`.

## How MPIReco is organized

- **`MPIOperators`** contains the operators that map an image to a measurement: system matrices read
  from calibrations ([`getSF`](@ref)), their compression, and the [`MultiPatchOperator`](@ref)
  ([Imaging Operators](@ref)).
- **`Measurements`** contains the processing of measurements beyond the reading of MPIFiles.jl: the
  compensation of a periodic motion, which turns the periods of a measurement into frames of the
  states of the motion ([Periodic Motion](@ref)).
- **`Iterative`** states the reconstruction as a problem of TomographicProblems.jl, from an operator and an
  array ([`ImagingModel`](@ref), [`MPIProblem`](@ref)). It knows neither files nor plans.
- **The algorithms** connect the operators and the problem with the files. Their
  parameters describe the steps, and the plans give them names.

Scripts can use each layer on its own. [Reconstruct from Arrays](@ref) shows how to use the plans
without files.

## How a reconstruction runs

Most plans describe the algorithm [`IterativeReconstruction`](@ref) and differ in its steps:

1. `bgEstimation` prepares the patterns of the background, if it is estimated with the image.
2. `model` selects the frequency components and loads the system matrix.
3. `weighting` computes the weights of the rows.
4. `pre` loads the same frequency components of the measurement, corrects the background and averages.
5. `reco` solves for the image with the penalties and constraints.

The first three steps do not depend on the measurement. They run once, when the algorithm is built,
so that an algorithm can reconstruct many measurements. Multi-patch reconstructions are the
exception. Their operator depends on the positions of the patches, so the operator and the weights
are computed with the first measurement, and again if the positions change.

The plan `"SinglePatchTwoStep"` describes the algorithm [`TwoStepReconstruction`](@ref), which
contains two iterative reconstructions.

## What a plan stores

A plan describes an algorithm whose parameters do not all have values yet. It can be stored as a
TOML file. The plans of MPIReco contain the structure of the reconstructions, the caches of the
steps, and links between parameters: for example, the grid of the image is taken from the
calibration as soon as `sf` is set. The other parameters have defaults or are set when the plan is
used ([Configure a Reconstruction with Plans](@ref)).

Each step is a parameter with an abstract supertype and can be replaced by a custom type
([Add Parameters of Your Own](@ref)). [Add a Reconstruction Algorithm](@ref) shows how to combine
the steps in a new way.
