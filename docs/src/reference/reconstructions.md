# Reconstructions

This page describes the reconstructions of MPIReco with all settings of their forms. The settings are keywords of
`reconstruct`. Most reconstructions only require `sf`, the calibration with the system matrix. The calls on this page use the
files of the tutorials, which are in the folder `datadir`:

```@example reconstructions
using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) # hide
using Logging # hide
Logging.disable_logging(Logging.Info) # hide

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
selection = (; frames=1:10, numAverages=10, minFreq=80e3, recChannels=1:2, SNRThresh=2)
nothing # hide
```

| Name | Use it for |
|:-----|:-----------|
| [`"SinglePatch"`](@ref single-patch) | a measurement of one field of view, also with several tracers |
| [`"SinglePatchSparse"`](@ref single-patch-sparse) | the same with a system matrix that is too large for the memory |
| [`"SinglePatchHandsFree"`](@ref single-patch-hands-free) | the same without choosing a penalty and a number of iterations |
| [`"SinglePatchBGEstimation"`](@ref single-patch-background) | a background that changes during the measurement |
| [`"SinglePatchTwoStep"`](@ref single-patch-two-step) | high and low concentrations in one image |
| [`"MultiPatch"`](@ref multi-patch) | several positions of the focus field |
| [`"MultiPatchMotion"`](@ref multi-patch-motion) | an object in periodic motion |
| [`"LowLevel"`](@ref low-level) | arrays and operators without files |

## Giving values

In the descriptions, the first line of a setting is its key with the value it has if it is not set, followed by its name and
limits. The common kinds of values are given like this:

| Value | Example |
|:------|:--------|
| a number | `iterations=20`, `minFreq=80e3` |
| one number per axis | `gridsize=[40, 40, 1]`, `fov=[0.04, 0.04, 0.001]` in meters |
| a list or a range | `penalties=[L2(0.1)]`, `frames=1:10`, `recChannels=1:2` |
| yes or no | `enforcePositive=false` |
| a choice | the name in quotation marks, `solver="CGNR"`. The settings of the choice are keywords too: `solver="FISTA", restart="gradient"` |

`nothing` means that the value comes from the files or is computed. The following settings take objects, also of your own
types:

| Setting | Values |
|:--------|:-------|
| `sf` | an `MPIFile`, a [`MultiContrastFile`](@ref) with one calibration per tracer, or for several patches a `MultiMPIFile` |
| `emptyMeas`, `whiteningMeas` | an `MPIFile` |
| `penalties` | `L2(λ)`, `L1(λ)`, `TV(λ)` and other penalties of TomographicProblems.jl. The larger `λ`, the stronger the penalty |
| `solver` | the name of a solver, or its options, such as `FISTASpec(; iterations=50)` |
| `arrayType` | the array type of a GPU package, such as `CuArray` ([Run a Reconstruction on the GPU](@ref)) |

A wrong value gives an error that says what the setting takes. A form contains the common settings. Others, such as
`deadPixels`, belong to the plan behind the form, and `reconstruct` takes them as keywords too. A step of the plan can also be
replaced by an object, such as `freqFilter=NoFrequencyFilterParameter()`. The docstrings of the steps describe them: the
[preprocessing](preprocessing.md), the [imaging models](models.md), and the [solvers and weights](solvers.md).
[Configure a Reconstruction](@ref) shows how to use forms and plans. The descriptions below are those of
[`MPIReco.help`](@ref).

## [`"SinglePatch"`](@id single-patch)

The system matrix of a calibration describes the signal of the tracer at every position, and the image is the solution of a
least-squares problem with this matrix. The solver `"Kaczmarz"` needs few iterations. `"CGNR"` suits GPUs, and
`"FISTA"` and `"ADMM"` take penalties such as `TV`:

```@example reconstructions
x = reconstruct("SinglePatch", measurement; sf, selection..., iterations=3, penalties=[L2(0.1)])
x = reconstruct("SinglePatch", measurement; sf, selection..., solver="FISTA", penalties=[TV(0.01; dims=(:x, :y))])
nothing # hide
```

Examples: [Getting Started](@ref), [Single-Patch Reconstruction](@ref), [Multi-Contrast Reconstruction](@ref),
[Choose a Solver](@ref), [Correct the Background](@ref). Theory: [Reconstruction as an Inverse Problem](@ref).

```@example reconstructions
MPIReco.help("SinglePatch")
```

## [`"SinglePatchSparse"`](@id single-patch-sparse)

The system matrix is compressed with a transform, of which only the largest coefficients are kept. The image has the grid of
the calibration. The other settings are those of `"SinglePatch"`:

```@example reconstructions
x = reconstruct("SinglePatchSparse", measurement; sf, selection..., sparseTrafo="DCT-IV", redFactor=0.1, iterations=3,
                penalties=[L2(0.1)])
nothing # hide
```

Example: [Compressed System Matrices](@ref).

```@example reconstructions
for key in (:sparseTrafo, :redFactor, :thresh, :useDFFoV) # hide
  show(stdout, MIME"text/plain"(), MPIReco.help("SinglePatchSparse", key)) # hide
  println("\n") # hide
end # hide
```

## [`"SinglePatchHandsFree"`](@id single-patch-hands-free)

A variant of the Kaczmarz method chooses the penalty and the number of iterations for every frame from the signal-to-noise
ratios of the calibration. It runs on the CPU:

```@example reconstructions
x = reconstruct("SinglePatchHandsFree", measurement; sf, selection..., iterbounds=(2, 15))
nothing # hide
```

Example: [Reconstruct Hands-Free](@ref). These settings replace the solver and the penalties of `"SinglePatch"`:

```@example reconstructions
for key in (:iterbounds, :startλ, :SNRbounds, :stoppingParas, :equalizeIters, :flattenIters) # hide
  show(stdout, MIME"text/plain"(), MPIReco.help("SinglePatchHandsFree", key)) # hide
  println("\n") # hide
end # hide
```

## [`"SinglePatchBGEstimation"`](@id single-patch-background)

The background is estimated together with the image, as a combination of patterns from background measurements. It needs an
`L2` penalty and uses the solver Kaczmarz:

```@example reconstructions
x = reconstruct("SinglePatchBGEstimation", measurement; sf, selection..., iterations=10, penalties=[L2(0.1)],
                loader=[SystemMatrixBGDictLoader(; file=sf)], dictSize=3, β=0.01)
nothing # hide
```

Example: [Correct the Background](@ref). These settings are added to those of `"SinglePatch"`:

```@example reconstructions
for key in (:loader, :dictSize, :β) # hide
  show(stdout, MIME"text/plain"(), MPIReco.help("SinglePatchBGEstimation", key)) # hide
  println("\n") # hide
end # hide
```

## [`"SinglePatchTwoStep"`](@id single-patch-two-step)

The first step, `high`, reconstructs the high concentrations. Their signal is subtracted, and the second step, `low`,
reconstructs the rest. The iterations and penalties are set for each step, and the other settings for both:

```@example reconstructions
x = reconstruct("SinglePatchTwoStep", measurement; sf, selection..., threshold=0.3, highIterations=20,
                highPenalties=[L2(0.01)], lowIterations=3, lowPenalties=[L2(0.1)])
nothing # hide
```

Example: [Reconstruct in Two Steps](@ref).

```@example reconstructions
MPIReco.help("SinglePatchTwoStep")
```

## [`"MultiPatch"`](@id multi-patch)

One image is reconstructed from the measurements at several positions of the focus field. `sf` contains one or more system
matrices, of which each patch uses the nearest one:

```@example reconstructions
files = [joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "$k.mdf") for k in 1:4]
center = MultiMPIFile([MPIFile(joinpath(datadir, "calibrations", "12.mdf"))])
x = reconstruct("MultiPatch", MultiMPIFile(files); sf=center, SNRThresh=5, minFreq=80e3, recChannels=1:2, tfCorrection=false,
                iterations=3, penalties=[L2(0.1)])
nothing # hide
```

Example: [Multi-Patch Reconstruction](@ref).

```@example reconstructions
MPIReco.help("MultiPatch")
```

## [`"MultiPatchMotion"`](@id multi-patch-motion)

The frequency of a periodic motion is found in the measurement, whose periods are sorted into the states of the motion. The
result has one frame per state. `sf` contains the system matrix of every patch:

```@example reconstructions
rotation = MPIFile(joinpath(datadir, "measurements", "20211226_204336_Rotation", "1.mdf"))
patches = MultiMPIFile([joinpath(datadir, "calibrations", "$k.mdf") for k in 3:6])
x = reconstruct("MultiPatchMotion", rotation; sf=patches, SNRThresh=10, minFreq=80e3, recChannels=1:3, iterations=1,
                frames=1:2, choosePeak=4, higherHarmonic=4, alpha=1.2, windowType="Hann")
nothing # hide
```

Example: [Periodic Motion](@ref). These settings are added to those of `"MultiPatch"`:

```@example reconstructions
for key in (:choosePeak, :higherHarmonic, :alpha, :windowType, :samplingPrecision) # hide
  show(stdout, MIME"text/plain"(), MPIReco.help("MultiPatchMotion", key)) # hide
  println("\n") # hide
end # hide
```

## [`"LowLevel"`](@id low-level)

`S` is a matrix or another operator, and the measurement an array whose last dimension is the frame:

```@example reconstructions
S = randn(ComplexF32, 200, 100)
u = S * rand(Float32, 100, 3)
x = reconstruct("LowLevel", u; S, solver="CGNR", iterations=50)
nothing # hide
```

Examples: [Reconstruct from Arrays](@ref), [Simulate a Measurement](@ref). The solver and the penalties are those of
`"SinglePatch"`.

```@example reconstructions
for key in (:S, :grid, :space, :op, :weights, :arrayType) # hide
  show(stdout, MIME"text/plain"(), MPIReco.help("LowLevel", key)) # hide
  println("\n") # hide
end # hide
```
