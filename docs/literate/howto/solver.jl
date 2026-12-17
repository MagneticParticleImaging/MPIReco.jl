# # Choose a Solver
#
# The solvers come from
# [RegularizedLeastSquares.jl](https://github.com/JuliaImageRecon/RegularizedLeastSquares.jl). The
# parameter `solver` selects one by its type. This guide shows how to change it and its options.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10);

# ## Changing the solver
#
# The default is `Kaczmarz`, which updates the image with one frequency component at a time. `CGNR`
# is the conjugate gradient method, and `FISTA` and `ADMM` support further penalties. The titles in
# the figure give the solver and the number of iterations:

solvers = [(Kaczmarz, 3), (CGNR, 20), (ADMM, 20)]
images = map(solvers) do (solver, iterations)
  ("$solver, $iterations", reconstruct("SinglePatch", measurement; params..., solver, iterations, penalties=L2(0.1f0)))
end
fig = images_figure(images) #hide
save("solver.png", fig) #hide
nothing #hide
# ![Reconstructions with Kaczmarz, CGNR and ADMM](solver.png)

# All three show the dots of the phantom. An iteration means something different for each solver, so
# the number of iterations has to be chosen again for a new solver.
#
# | solver | penalties | works with |
# |:-------|:----------|:------|
# | `Kaczmarz` | `L2`, and one further penalty | single rows of the system matrix |
# | `CGNR` | `L2` | matrix-vector products |
# | `FISTA`, `POGM`, `OptISTA` | one penalty of any kind | matrix-vector products |
# | `ADMM`, `SplitBregman` | several penalties | matrix-vector products |
# | `PseudoInverse` | `L2` | the whole matrix |
#
# [Imaging Operators](@ref) explains the last column.
#
# ## Setting options
#
# The options of the solvers are parameters too, and are described in
# [`LeastSquaresSolverParameter`](@ref). For example, `Kaczmarz` can go through the rows in a random
# order, where the probability of a row depends on its squared norm:

x = reconstruct("SinglePatch", measurement; params..., iterations=3, penalties=L2(0.1f0), randomized=true, seed=1);

# Options that a solver does not have are ignored, so the solver can be changed without removing
# them.
#
# ## Scaling the penalties
#
# `normalizeReg` sets how the weights of the penalties are scaled. The default
# `SystemMatrixBasedNormalization()` scales them with the mean squared norm of the columns of the
# system matrix, so that similar weights work for different calibrations. `NoNormalization()` uses
# the weights as they are. The default, written out, is:

x = reconstruct("SinglePatch", measurement; params..., iterations=3, penalties=L2(0.1f0),
                normalizeReg=SystemMatrixBasedNormalization());

# The same weight `λ` does not give the same image with every solver: `Kaczmarz`, `CGNR` and `ADMM`
# minimize `||S c - u||² + λ ||c||²`, and `FISTA`, `POGM` and `OptISTA` the same with a factor of ½
# before the first term. To get the same image with the latter, use half the weight.
