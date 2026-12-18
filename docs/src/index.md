# MPIReco.jl

*Reconstructs images from magnetic particle imaging (MPI) data.*

Magnetic particle imaging measures the signal of magnetic nanoparticles, the tracer, in changing
magnetic fields. MPIReco computes images of the particle concentration from these measurements. The
reconstruction uses a system matrix, which describes the signal of particles at each position of the
image and is usually measured in a calibration.
[MPIFiles.jl](https://github.com/MagneticParticleImaging/MPIFiles.jl) reads the files of the
measurement and the calibration, and the result is a `Tomogram` of
[Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl), which stores the image together
with its grid.

The reconstructions are stored as plans of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl)
and are called by name:

```julia
using MPIReco

measurement = MPIFile("measurement.mdf")
calibration = MPIFile("calibration.mdf")
x = reconstruct("SinglePatch", measurement; sf=calibration, SNRThresh=2, minFreq=80e3,
                iterations=3, penalties=L2(0.1f0))
```

## Features

- **Single-patch and multi-patch reconstruction**: measurements of one field of view, and
  measurements in which focus fields move the field of view to several positions.
- **Multi-contrast reconstruction**: one image per tracer, from a system matrix for each.
- **Selection of frequency components**: only the components that are used are read into memory.
- **Compressed system matrices**: sparse matrices of the largest coefficients of a transform.
- **Solvers and penalties**: the solvers of
  [RegularizedLeastSquares.jl](https://github.com/JuliaImageRecon/RegularizedLeastSquares.jl), such as
  Kaczmarz, CGNR, FISTA and ADMM, with penalties such as total variation, and a hands-free method
  that chooses the penalty and the iterations.
- **Corrections**: background subtraction, joint estimation of the background, weighting by the
  noise, and periodic motion.
- **CPU and GPU**: the solvers run on the CPU and on GPUs.
- **Custom components**: every step of a reconstruction can be replaced by a custom one.

## Installation

Enter the package mode of Julia with `]` and add the package:

```
add MPIReco
```

## Where to go next

- [Getting Started](@ref) reconstructs a measurement step by step.
- Each tutorial reconstructs one kind of data: a [single patch](@ref "Single-Patch Reconstruction"),
  [several patches](@ref "Multi-Patch Reconstruction"),
  [several tracers](@ref "Multi-Contrast Reconstruction"), data with a
  [compressed system matrix](@ref "Compressed System Matrices") and an object in
  [periodic motion](@ref "Periodic Motion").
- The how-to guides show how to solve single tasks:
  - [select frequency components](@ref "Select Frequency Components"),
    [correct the background](@ref "Correct the Background") and
    [average or group periods](@ref "Average and Group Periods");
  - [configure reconstructions with plans](@ref "Configure a Reconstruction with Plans"), choose the
    [image grid](@ref "Choose the Image Grid"), the [solver](@ref "Choose a Solver"), the
    [penalties and constraints](@ref "Use Penalties and Constraints") and the
    [weights](@ref "Weight the Frequency Components");
  - reconstruct [hands-free](@ref "Reconstruct Hands-Free"),
    [in two steps](@ref "Reconstruct in Two Steps") or
    [from arrays](@ref "Reconstruct from Arrays");
  - use [callbacks](@ref "Observe a Reconstruction with Callbacks"),
    [caches](@ref "Cache Intermediate Results"), a [GPU](@ref "Run a Reconstruction on the GPU") or
    [another computer](@ref "Distribute a Reconstruction");
  - add custom [parameters](@ref "Add Parameters of Your Own"),
    [imaging models](@ref "Add an Imaging Model"),
    [algorithms](@ref "Add a Reconstruction Algorithm") and
    [plans](@ref "Provide Plans in a Package").
- The explanation pages describe the [architecture](@ref "Package Architecture"),
  [what an MPI scanner measures](@ref "What an MPI Scanner Measures"),
  [system matrices](@ref "System Matrices and Calibration"),
  [reconstruction as an inverse problem](@ref "Reconstruction as an Inverse Problem") and the
  [imaging operators](@ref "Imaging Operators").
- The reference lists the [parameters](reference/parameters.md) of all plans and documents the
  [algorithms and plans](reference/plans.md), the [preprocessing](reference/preprocessing.md), the
  [imaging models](reference/models.md), the [solvers and weights](reference/solvers.md), the
  [operators](reference/operators.md) and the [iterative problem](reference/iterative.md).

## Citing MPIReco

T. Knopp, P. Szwargulski, F. Griese, M. Grosser, M. Boberg, M. Möddel, "MPIReco.jl: Julia Package
for Image Reconstruction in MPI", International Journal on Magnetic Particle Imaging 5(1), 2019.

The package is licensed under the MIT license. Questions and problems can be reported in the
[issue tracker](https://github.com/MagneticParticleImaging/MPIReco.jl/issues).
