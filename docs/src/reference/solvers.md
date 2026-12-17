# Solvers and Weights

## Solvers

The step `solverParams` solves for the images. See [Choose a Solver](@ref) and
[Use Penalties and Constraints](@ref).

```@autodocs
Modules = [MPIReco]
Pages = ["Solver/Solver.jl", "Solver/LeastSquares.jl", "Solver/Regularization.jl", "Solver/HandsFree.jl"]
Private = false
```

## Weights

See [Weight the Frequency Components](@ref).

```@autodocs
Modules = [MPIReco]
Pages = ["Algorithms/Weighting.jl"]
Private = false
```

## Background estimation

See [Correct the Background](@ref).

```@autodocs
Modules = [MPIReco]
Pages = ["Algorithms/BackgroundEstimation.jl"]
Private = false
```
