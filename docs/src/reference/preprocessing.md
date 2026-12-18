# Preprocessing

The step `pre` loads a measurement and prepares it for the solver. See
[Correct the Background](@ref) and [Average and Group Periods](@ref).

```@autodocs
Modules = [MPIReco]
Pages = ["PreProcessing/PreProcessing.jl", "PreProcessing/Common.jl", "PreProcessing/Patches.jl", "PreProcessing/PeriodicMotion.jl"]
Private = false
```

## Background correction

```@autodocs
Modules = [MPIReco]
Pages = ["PreProcessing/BackgroundCorrection.jl"]
Private = false
```

## Periodic motion

These functions are the steps of [`PeriodicMotionPreProcessing`](@ref), for use in scripts.

```@autodocs
Modules = [MPIReco]
Pages = ["MotionCompensation/SubFrames.jl", "MotionCompensation/FrequencyAnalysis.jl"]
```
