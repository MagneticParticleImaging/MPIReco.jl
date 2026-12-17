# Reconstruction Parameters

This page lists the parameters of the plans of MPIReco for each step. Every parameter can be set by
its name, in `reconstruct(name, data; kwargs...)` and in [`MPIRecoPlan`](@ref), regardless of the
step it belongs to. [Configure a Reconstruction with Plans](@ref) shows how. Parameters without a
default must be set.

## Which steps a plan has

| plan | `pre` | `model` | `solverParams` |
|:-----|:------|:--------|:---------------|
| `"SinglePatch"` | [`CommonPreProcessingParameters`](@ref) | [`DenseSystemMatrixParameters`](@ref) | [`LeastSquaresSolverParameter`](@ref) |
| `"SinglePatchSparse"` | the same | [`SparseSystemMatrixParameters`](@ref) | the same |
| `"SinglePatchHandsFree"` | the same | [`DenseSystemMatrixParameters`](@ref) | [`HandsFreeSolverParameters`](@ref) |
| `"SinglePatchBGEstimation"` | the same | the same | [`LeastSquaresSolverParameter`](@ref) |
| `"SinglePatchTwoStep"` | the same, twice | the same, twice | the same, twice |
| `"MultiPatch"` | [`PatchPreProcessingParameters`](@ref) | [`MultiPatchParameters`](@ref) | [`LeastSquaresSolverParameter`](@ref) |
| `"MultiPatchMotion"` | [`PeriodicMotionPreProcessing`](@ref) | [`MultiPatchParameters`](@ref) | the same |
| `"LowLevel"` | [`CommonPreProcessingParameters`](@ref) | [`CustomSystemMatrixParameters`](@ref) | the same |

The steps `weighting` and `bgEstimation`, and the parameter `arrayType`, belong to
[`IterativeParameters`](@ref) and exist in all plans. `"SinglePatchHandsFree"` runs on the CPU only.

## The measurement: `pre`

These are the parameters of [`CommonPreProcessingParameters`](@ref), which is also part of the plan
`"MultiPatch"`. See [Correct the Background](@ref) and [Average and Group Periods](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `frames` | all | the frames to load |
| `numAverages` | `1` | the number of frames that are averaged |
| `neglectBGFrames` | `true` | count only the frames with the object in `frames` |
| `numPeriodAverages` | `1` | the number of neighboring periods that are averaged |
| `numPeriodGrouping` | `1` | the number of periods that form one long period |
| `measBGCorrection` | `NoBackgroundCorrectionParameters()` | the correction of the background |
| `tfCorrection` | if the file has a transfer function | the correction of the transfer function |
| `spectralLeakageCorrection` | `false` | the correction of spectral leakage |
| `loadasreal` | `false` | load the real and imaginary parts as real numbers |

The plan `"MultiPatchMotion"` has the parameters of [`PeriodicMotionPreProcessing`](@ref):

| name | default | meaning |
|:-----|:--------|:--------|
| `sf` | | the system matrices |
| `frames` | all | the frames to load |
| `choosePeak` | `1` | the peak of the spectrum that belongs to the motion |
| `higherHarmonic` | `1` | the multiple of the frequency of the motion at which this peak lies |
| `alpha` | `3.0` | the width of the window around a state |
| `windowType` | `1` | the window: 1 is Hann, 2 is FT1A05, 3 is a rectangle |
| `samplingPrecision` | `true` | round to samples, not to periods |
| `measBGCorrection` | `NoBackgroundCorrectionParameters()` | the correction of the background |

## The system matrix: `model`

These are the parameters of [`DenseSystemMatrixParameters`](@ref) and
[`SparseSystemMatrixParameters`](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `sf` | | the calibration, an `MPIFile` or a [`MultiContrastFile`](@ref) |
| `freqFilter` | `SNRThresholdFrequencyFilterParameter()` | the selection of frequency components |
| `gridding` | the grid of the calibration | the grid of the image, not for `"SinglePatchSparse"` |
| `calibBGCorrection` | `false` | subtract the background measurements of the calibration |
| `tfCorrection` | if the file has a transfer function | the correction of the transfer function |
| `loadasreal` | `false` | load the real and imaginary parts as real numbers |
| `sparseTrafo` | | the transform, such as `"FFT"` or `"DCT-IV"`, only for `"SinglePatchSparse"` |
| `redFactor` | `0.1` | the fraction of coefficients of a row to keep, only for `"SinglePatchSparse"` |
| `thresh` | `0.0` | keep the coefficients above this fraction of the largest one instead, only for `"SinglePatchSparse"` |
| `useDFFoV` | `false` | use the field of view of the drive field, only for `"SinglePatchSparse"` |

The step `freqFilter` is by default [`SNRThresholdFrequencyFilterParameter`](@ref)
([Select Frequency Components](@ref)):

| name | default | meaning |
|:-----|:--------|:--------|
| `minFreq` | `0` | the lowest frequency in Hz |
| `maxFreq` | the bandwidth | the highest frequency in Hz |
| `recChannels` | all | the receive channels |
| `SNRThresh` | `-1` (none) | the smallest signal-to-noise ratio in the calibration |
| `maxMixingOrder` | `-1` (none) | the largest mixing order |
| `numPeriodAverages` | `1` | as in `pre` |
| `numPeriodGrouping` | `1` | as in `pre` |
| `numSidebandFreqs` | `-1` (none) | the largest distance to a component of a single period |

The step `gridding` is [`SystemMatrixGriddingParameter`](@ref) ([Choose the Image Grid](@ref)):

| name | default | meaning |
|:-----|:--------|:--------|
| `gridsize` | that of the calibration | the number of voxels along each axis |
| `fov` | that of the calibration | the field of view in meters |
| `center` | that of the calibration | the center in meters |
| `deadPixels` | `nothing` | positions of the calibration to interpolate from their neighbors |

## Several patches: `model`

These are the parameters of [`MultiPatchParameters`](@ref)
([Multi-Patch Reconstruction](@ref)). `freqFilter` is the same as above.

| name | default | meaning |
|:-----|:--------|:--------|
| `sf` | | the system matrices, a `MultiMPIFile` |
| `opParams` | `RegularMultiPatchOperatorParameter()` | the assignment of system matrices to patches, also [`ExplicitMultiPatchParameter`](@ref) |
| `ffPos` | `DefaultFocusFieldPositions()` | the focus field positions of the patches |
| `ffPosSF` | `DefaultFocusFieldPositions()` | the focus field positions of the system matrices |

The step `opParams` is by default [`RegularMultiPatchOperatorParameter`](@ref):

| name | default | meaning |
|:-----|:--------|:--------|
| `calibBGCorrection` | `false` | subtract the background measurements of the calibrations |
| `roundPatches` | `false` | move the patches to the nearest voxel |
| `tfCorrection` | `true` | the correction of the transfer function |

`"MultiPatchMotion"` uses `ExplicitMultiPatchParameter(; tfCorrection=false)` for `opParams` and
`PatchFocusFieldPositions()` for `ffPosSF`.

## Weights and background: `weighting`, `bgEstimation`

| name | default | meaning |
|:-----|:--------|:--------|
| `weighting` | `NoWeightingParameters()` | the weights of the rows ([Weight the Frequency Components](@ref)) |
| `bgEstimation` | `NoBackgroundEstimationParameters()` | the estimation of a background, in `"SinglePatchBGEstimation"` [`BackgroundEstimationParameters`](@ref) |
| `loader` | | the sources of the background patterns, only for `"SinglePatchBGEstimation"` |
| `dictSize` | `2` | the number of patterns, only for `"SinglePatchBGEstimation"` |
| `β` | | the weight of the penalty on the background, only for `"SinglePatchBGEstimation"` |

## The solver: `solverParams`

These are the parameters of [`LeastSquaresSolverParameter`](@ref) and, inside of it,
[`RegularizationParameters`](@ref). See [Choose a Solver](@ref) and
[Use Penalties and Constraints](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `solver` | `Kaczmarz` | the solver type of RegularizedLeastSquares.jl |
| `iterations` | `10` | the number of iterations |
| `penalties` | `[]` | penalties of Tomograph.jl, such as `L2(λ)`, `L1(λ)`, `TV(λ)` |
| `constraints` | `ConstraintParameters()` | the constraints |
| `enforcePositive` | `true` | real values that are not negative |
| `enforceReal` | `true` | real values, has an effect only with `enforcePositive=false` |
| `normalizeReg` | `SystemMatrixBasedNormalization()` | the scaling of the weights of the penalties |
| `callbacks` | `nothing` | functions that are called in every iteration ([Observe a Reconstruction with Callbacks](@ref)) |
| `shuffleRows` | `false` | a random order of the rows in `Kaczmarz` |
| `randomized`, `greedy_randomized`, `subMatrixFraction`, `seed` | `nothing` | random selection of rows in `Kaczmarz` |
| `rho` | `nothing` | the penalty parameter of ADMM and Split Bregman, the step size of FISTA, POGM and OptISTA |
| `vary_rho` | `nothing` | the adaptation of `rho` in ADMM |
| `theta` | `nothing` | the momentum parameter of FISTA and POGM |
| `restart` | `nothing` | the restart of FISTA and POGM |
| `iterationsCG` | `nothing` | the iterations of the conjugate gradient method in ADMM and Split Bregman |
| `iterationsInner` | `nothing` | the inner iterations of Split Bregman |
| `absTol`, `relTol`, `tolInner` | `nothing` | tolerances |

Options that are `nothing` take the default of the solver.

The plan `"SinglePatchHandsFree"` has the parameters of [`HandsFreeSolverParameters`](@ref)
([Reconstruct Hands-Free](@ref)):

| name | default | meaning |
|:-----|:--------|:--------|
| `iterbounds` | `(1, 25)` | the smallest and largest number of iterations |
| `startλ` | `5.0` | the weight of the `L2` penalty in the first iteration |
| `SNRbounds` | `(0, 1)` | the threshold of the signal-to-noise ratio in the first iteration and its lower limit, with the default always 1 |
| `stoppingParas` | `(0.25, 2.0)` | the parameters of the stopping criterion |
| `equalizeIters` | `false` | smooth the numbers of iterations over the frames |
| `flattenIters` | `false` | smooth the numbers of iterations over the frames |
| `enforceReal` | `true` | real values |
| `enforcePositive` | `true` | values that are not negative, has an effect only with `enforceReal=true` |
| `normalizeReg` | `SystemMatrixBasedNormalization()` | the scaling of the weight of the penalty |

## Two steps: `high`, `low`

The plan `"SinglePatchTwoStep"` has the steps above twice, in `high` and in `low`, and the parameter
`threshold` ([Reconstruct in Two Steps](@ref)). A keyword sets a parameter in both.

## Arrays

The plan `"LowLevel"` has the parameters of [`CustomSystemMatrixParameters`](@ref)
([Reconstruct from Arrays](@ref)) and `weights`:

| name | default | meaning |
|:-----|:--------|:--------|
| `S` | | the operator |
| `grid` | `nothing` | the grid of the image |
| `space` | `nothing` | the space of the grid |
| `op` | `nothing` | the basis in which `S` is given |
| `freqs` | `nothing` | the frequency components of the rows, to load a measurement from a file |
| `weights` | `nothing` | a weight per row |
