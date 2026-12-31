# # Choose a Solver
#
# The solvers come from
# [RegularizedLeastSquares.jl](https://github.com/JuliaImageRecon/RegularizedLeastSquares.jl). The
# setting `solver` selects one by its name. This guide shows how to change it and its options.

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

solvers = [("Kaczmarz", 3), ("CGNR", 20), ("ADMM", 20)]
images = map(solvers) do (solver, iterations)
  ("$solver, $iterations", reconstruct("SinglePatch", measurement; params..., solver, iterations, penalties=[L2(0.1f0)]))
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
# The options of the solvers are keywords too. `MPIReco.help("SinglePatch", :solver)` and the page
# [Reconstructions](@ref single-patch) describe them. For example, `Kaczmarz` can go through the rows in a random
# order, where the probability of a row depends on its squared norm:

x = reconstruct("SinglePatch", measurement; params..., iterations=3, penalties=[L2(0.1f0)], randomized=true, seed=1);

# An option of another solver is skipped with a warning. The solver and its options can also be given as an object, a
# solver spec of [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl), or as a spec of a
# solver of your own. The keywords then set the options of this spec:

x = reconstruct("SinglePatch", measurement; params..., penalties=[L2(0.1f0)], iterations=20,
                solver=CGNRSpec(; normalizeReg=SystemMatrixBasedNormalization()));

#
#
# ## Scaling the penalties
#
# `normalizeReg` sets how the weights of the penalties are scaled. The default
# `"matrix"`, `SystemMatrixBasedNormalization()`, scales them with the mean squared norm of the columns of the
# system matrix, so that similar weights work for different calibrations. `"none"` uses
# the weights as they are, which is also the default of a spec given as an object. The default, written out, is:

x = reconstruct("SinglePatch", measurement; params..., iterations=3, penalties=[L2(0.1f0)],
                normalizeReg="matrix");

# A weight `λ` means the same for every solver: they minimize `½||S c - u||² + R(c)`, where `L2(λ)` is
# `λ/2 ||c||²`. The exception is a further penalty of `Kaczmarz`, which is applied once after each iteration.
# Its weight cannot be compared to that of other solvers.
