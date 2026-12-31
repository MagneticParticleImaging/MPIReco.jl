# Algorithms and Plans

The reconstructions are algorithms of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl),
which have nested parameters. The plans of MPIReco are TOML files that describe these algorithms, so
that they can be called by name, for example `reconstruct("SinglePatch", measurement; sf)`.

| plan | reconstructs | page |
|:-----|:-------------|:-----|
| `"SinglePatch"` | a measurement of one field of view, also with several contrasts | [Single-Patch Reconstruction](@ref) |
| `"SinglePatchSparse"` | the same with a compressed system matrix | [Compressed System Matrices](@ref) |
| `"SinglePatchHandsFree"` | the same, with a penalty and iterations chosen from the data | [Reconstruct Hands-Free](@ref) |
| `"SinglePatchTwoStep"` | high and low concentrations one after the other | [Reconstruct in Two Steps](@ref) |
| `"SinglePatchBGEstimation"` | the image and the background together | [Correct the Background](@ref) |
| `"MultiPatch"` | several positions of the focus field | [Multi-Patch Reconstruction](@ref) |
| `"MultiPatchMotion"` | the states of a periodic motion | [Periodic Motion](@ref) |
| `"LowLevel"` | an array, with an operator | [Reconstruct from Arrays](@ref) |

Each plan file also contains a form with the most common settings, see [`MPIRecoForm`](@ref). [Reconstructions](@ref)
describes the settings of all forms.

```@docs
MPIReco
```

## Plans

```@autodocs
Modules = [MPIReco]
Pages = ["Algorithms/Plans.jl"]
Private = false
```

## Algorithms

```@autodocs
Modules = [MPIReco]
Pages = ["Algorithms/Algorithms.jl", "Algorithms/Iterative.jl", "Algorithms/TwoStep.jl"]
Private = false
```

```@docs
MPIReco.needsmeasurement
```

## Callbacks

```@autodocs
Modules = [MPIReco]
Pages = ["Callbacks.jl"]
Private = false
```
