# Reconstruction as an Inverse Problem

The system matrix describes which signal a distribution of particles gives. A reconstruction asks
the opposite question: which distribution gave the measured signal? This page states the problem
that the plans solve and explains its parts.

## Stating the problem

The system matrix `S` has a row for every frequency component and a column for every voxel ([System
Matrices and Calibration](@ref)). The particle concentration `c` gives the measurement `u ≈ S c`, up
to noise and the errors of the calibration. The plans solve

```math
\min_{c \in C} \; \lVert W (S c - u) \rVert_2^2 + \sum_k R_k(c),
```

The first term measures how well the image fits the measurement, and the diagonal matrix `W` contains
the weights of the frequency components. The penalties ``R_k`` favor images with certain properties,
and the constraint set ``C`` contains the images that are allowed. Every frame is a problem of its
own, and all frames share the system matrix.

The problem is ill-posed. The rows of the system matrix are similar to each other, and high spatial
frequencies have little influence on the signal. Many images fit the data almost equally well, and
without penalties and constraints the noise would be amplified without limit.

## How plans set up the problem

- **The system matrix** `S` is built by the step `model`. `freqFilter` selects its rows
  ([Select Frequency Components](@ref)) and `gridding` its columns ([Choose the Image Grid](@ref)).
- **The measurement** `u` is loaded by the step `pre`, with the background correction and the
  averages ([Correct the Background](@ref)).
- **The weights** `W` come from the step `weighting` ([Weight the Frequency Components](@ref)).
- **The penalties** ``R_k`` are the parameter `penalties`, for example `L2(λ)`, which is
  ``λ \lVert c \rVert_2^2``. By default, their weights are scaled with the mean
  squared norm of the columns of the system matrix ([Choose a Solver](@ref)).
- **The constraints** ``C`` are by default the real images without negative values
  ([Use Penalties and Constraints](@ref)).

[`MPIProblem`](@ref) creates this problem from an operator and an array as a `TomographicProblem` of
TomographicProblems.jl.

## Estimating a background

With the plan `"SinglePatchBGEstimation"`, the measurement is modeled as `u ≈ S c + B b`. The columns
of `B` are patterns of the background, and `b` contains their unknown amplitudes. The plan solves for
`c` and `b` together, with the penalty ``β \lVert b \rVert_2^2``
([Correct the Background](@ref)).

## How the solvers differ

- **Kaczmarz** updates the image with one row of the system matrix at a time. It needs a few passes
  over all rows for a useful image, and the first passes recover the coarse structures. With an `L2`
  penalty and without constraints, it converges to the solution of the problem
  above. Constraints are applied after every pass.
- **CGNR** is the conjugate gradient method on the normal equations ``(S^H S + λ I) c = S^H u``,
  here written without weights. It supports an `L2` penalty. Constraints are applied once, after the
  last iteration.
- **FISTA**, **POGM** and **OptISTA** alternate a gradient step for the first term with the proximal
  map of the penalty, a step that moves the image toward smaller values of the penalty. They support
  penalties such as `L1(λ)` and `TV(λ)`. Their problem has a factor of ½ before the first term
  ([Choose a Solver](@ref)).
- **ADMM** and **Split Bregman** split the problem into a least-squares part, which is solved with the
  conjugate gradient method, and a part for the penalties. They support several penalties at once.

Stopping a solver early has an effect similar to a penalty, because details and noise appear in the
later iterations. Both the weight `λ` and the number of iterations depend on the noise of the
measurement, and are usually found by comparing several values.
[Reconstruct Hands-Free](@ref) describes a method that chooses them from the data.
