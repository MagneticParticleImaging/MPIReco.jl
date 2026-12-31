# Changelog

## Unreleased

### Breaking changes
- the reconstructions return a `Tomogram` of Tomograms.jl instead of an `ImageMeta` with an `AxisArray`; `parent(x)` is the array with the dimensions contrast, x, y, z and time, positions are in meters
- removed `reconstruction`, `reconstructionMultiPatch` and `reconstructionPeriodicMotion`; use `reconstruct(name, data; ...)`
- removed the extension for Dagger
- all algorithms are plans of `IterativeReconstruction`, `TwoStepReconstruction` or your own algorithm on AbstractImageReconstruction 0.7, plan files of earlier versions cannot be loaded
- `penalties` replaces `reg` and takes a list of penalties of TomographicProblems.jl, such as `[L2(0.1)]`; the constraints are `enforceReal` and `enforcePositive`, or a list for `constraints`
- `solver` takes the name of a solver, such as `"CGNR"`, or a solver spec, such as `CGNRSpec(iterations = 20)`; the options of the other solvers are no longer accepted silently
- a penalty weight means the same for every solver, `L2(λ)` is `λ/2 ‖x‖²` and `L1(λ)` is `λ ‖x‖₁`: use twice the previous weight of `L2` for FISTA, OptISTA, POGM and SplitBregman, and half the previous weight of the other penalties for ADMM
- the folder `config` is now `reconstructions`

### New features
- forms with the most common settings of each reconstruction: `MPIRecoForms()`, `MPIRecoForm(name)`, and `MPIReco.help(name)` to describe them
- errors name the setting and the values it takes
- iterative reconstructions with several penalties, such as `TV` along chosen dimensions, and with solvers and penalties of your own
- `"SinglePatchTwoStep"` and `"SinglePatchBGEstimation"` for high and low concentrations and for a background that is estimated with the image
- repeated calls by name reuse the system matrix and the measurement; `emptycaches!(MPI())` frees the memory
- new documentation with tutorials, how-to guides, explanations and a reference of all settings

### Fixes
- system matrices loaded as real numbers, and the selection of frequency components for all receive channels
- the two-step reconstruction, the joint estimation of the background and the reconstruction of periodic motion
