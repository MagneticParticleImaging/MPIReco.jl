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
# In the plans of MPIReco except `"LowLevel"`, the steps `pre`, `model` and `weighting` are wrapped
# in a `ProcessResultCache`. It stores the latest results of the step together with its parameters,
# and computes the step again only if the parameters or the input change. The cache belongs to the
# plan, so keep the plan and build it again after a change:

plan = MPIRecoPlan("SinglePatch"; params..., iterations=3, penalties=L2(0.1f0))
algo = build(plan)
x1 = reconstruct(algo, measurement)

setAll!(plan; iterations=10)
algo_new = build(plan)
x2 = reconstruct(algo_new, measurement)
algo.model.operator === algo_new.model.operator

# Both algorithms use the same system matrix in memory. The number of results that a cache keeps is
# its `maxsize`. The step `model` stores up to three results per system matrix, so a larger number
# is needed to switch between several system matrices. The algorithms built from a plan share its
# caches, so this affects all of them, as the warning says:

plan.parameter.model.maxsize = 6;

# ## Calling a plan by name repeatedly
#
# `reconstruct(name, ...)` loads the plan again in every call, and its caches are empty. With `true`
# as the third argument, MPIReco keeps the plan for the next call with the same name:

x1 = reconstruct("SinglePatch", measurement, true; params..., iterations=3, penalties=L2(0.1f0))
x2 = reconstruct("SinglePatch", measurement, true; params..., iterations=10, penalties=L2(0.1f0));

# A kept plan also keeps the parameters of the previous call, so set every parameter in each call. If a
# keyword replaces a step, for example `weighting`, the plan is loaded again. It is also loaded again
# if its file changed.
#
# ## Freeing the memory
#
# The kept plans and their caches use memory until they are released:

emptyRecoCache!()       # all kept plans
emptyRecoCache!(plan)   # the caches of one plan

# The environment variable `MPIRECO_CACHE_SIZE` sets the number of plans that are kept, by default 3.
# It is read when MPIReco is loaded.
