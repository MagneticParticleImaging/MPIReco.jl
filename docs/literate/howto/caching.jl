# # Cache Intermediate Results
#
# Reading and interpolating a system matrix can take much longer than solving for the image. If
# reconstructions are repeated with other parameters, the results of the steps that did not change
# can be reused.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10);

# ## Reusing the system matrix of a plan
#
# The steps that read files are cached: loading the measurement, reading the system matrix
# in the layout for the solver, and its copy on a device. A cached step stores its latest results
# together with its parameters and inputs, and computes again only if they change. The results belong
# to the plan, so keep the plan and build it again after a change:

plan = MPIRecoPlan("SinglePatch"; params..., iterations=3, penalties=[L2(0.1f0)])
algo = build(plan)
x1 = reconstruct(algo, measurement)

setAll!(plan; iterations=10)
algo_new = build(plan)
x2 = reconstruct(algo_new, measurement)
algo.imaging.operator === algo_new.imaging.operator

# Both algorithms use the same system matrix in memory. `cacheinfo` lists the caches of the plan,
# with how often a result was found and how many results each keeps:

cacheinfo(plan)

# The steps of the system matrix keep two results each, enough for the two system matrices of a
# reconstruction in two steps. Switching between more system matrices needs a larger number, and a
# number of 1 needs less memory. `Kaczmarz` uses another layout than the other solvers, so switching
# to or from it reads the file again:

cachesize!(plan, :systemmatrix, 6);

# ## Calling a plan by name repeatedly
#
# `reconstruct(name, ...)` keeps the plan with its caches for the next call with the same name, so the
# second call here does not read the system matrix again:

x1 = reconstruct("SinglePatch", measurement; params..., iterations=3, penalties=[L2(0.1f0)])
x2 = reconstruct("SinglePatch", measurement; params..., iterations=10, penalties=[L2(0.1f0)]);

# Each call sets its keywords on a copy of the kept plan, so the keywords of one call do not carry over
# to the next. The plan is loaded again if its file changed. With `cache=false`, a call neither uses nor
# keeps a plan.
#
# ## Freeing the memory
#
# The kept plans and their caches use memory, on a GPU also its memory. MPIReco keeps the 3 plans that were used
# last. `cachesize!` changes this number, and `emptycaches!` releases the memory:

cachesize!(MPI(), 1)  # keep one plan
emptycaches!(MPI())   # all kept plans
emptycaches!(plan)    # the caches of one plan
cachesize!(MPI(), 3)
nothing #hide
