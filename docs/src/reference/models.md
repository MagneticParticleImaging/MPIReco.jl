# Imaging Models

The step `model` builds the operator and the grid of the image. See
[System Matrices and Calibration](@ref) and [Add an Imaging Model](@ref).

```@autodocs
Modules = [MPIReco]
Pages = ["Model/Model.jl", "Model/SystemMatrix.jl", "Model/Dense.jl", "Model/Sparse.jl", "Model/Custom.jl"]
Private = false
```

```@docs
MPIReco.calibration
```

## Frequency components

See [Select Frequency Components](@ref).

```@autodocs
Modules = [MPIReco]
Pages = ["Model/FrequencyFilter.jl"]
Private = false
```

## Several patches

See [Multi-Patch Reconstruction](@ref).

```@autodocs
Modules = [MPIReco]
Pages = ["Model/MultiPatch.jl"]
Private = false
```
