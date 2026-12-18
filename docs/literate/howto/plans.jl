# # Configure a Reconstruction with Plans
#
# A reconstruction of MPIReco is an algorithm of
# [AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl)
# whose parameters are grouped into steps. A plan describes such an algorithm, but some of its
# parameters have no value yet. This guide shows how to set the parameters of a plan, reuse an
# algorithm, replace a step and store a new plan.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10);

# ## Finding a plan
#
# [`getRecoPlanList`](@ref) lists the plans. They are TOML files, and their names are used without
# the ending:

getRecoPlanList()

# [Algorithms and Plans](@ref) describes them.
#
# ## Setting parameters by name
#
# `reconstruct(name, data; kwargs...)` loads the plan, sets the parameters, builds the algorithm and
# runs the reconstruction. Each parameter is set by its name, regardless of the step it belongs to.
# If several steps have a parameter with this name, such as `numPeriodAverages`, it is set in all of
# them:

x = reconstruct("SinglePatch", measurement; params..., iterations=3, penalties=L2(0.1f0));

# [`MPIRecoPlan`](@ref) returns the plan itself. Displaying it lists the steps and their parameters.
# Parameters without a value take their default or must be set
# ([Reconstruction Parameters](@ref)):

plan = MPIRecoPlan("SinglePatch")

# `setAll!` sets parameters of a plan by name. To set a parameter in one step only, use the fields
# of the plan:

setAll!(plan; params..., iterations=3, penalties=L2(0.1f0))
plan.parameter.solverParams.iterations = 5
plan.parameter.model.param.freqFilter.SNRThresh

# The steps `pre`, `model` and `weighting` are inside a cache, except in the plan `"LowLevel"`, so
# their parameters are reached with `param` ([Cache Intermediate Results](@ref)).
#
# ## Reusing an algorithm
#
# `build` turns the plan into the algorithm. Building it reads the system matrix. The algorithm then
# reconstructs any number of measurements with the same parameters:

algo = build(plan)
x = reconstruct(algo, measurement);

# ## Replacing a step
#
# A step is a set of parameters, and it can be replaced by another one of the same kind. The steps
# of [`IterativeReconstruction`](@ref) are `pre`, `model`, `weighting`, `bgEstimation` and
# `solverParams`, some of which contain further steps. This reconstruction replaces the weighting and
# the constraints:

x = reconstruct("SinglePatch", measurement; params..., weighting=RowNormWeightingParameters(),
                constraints=CustomConstraintParameters(; terms=[RealProjection()]));

# The parameters of the new step can be set by name too, for example `channelWeights` with
# `weighting=ChannelWeightingParameters()`.
#
# ## Storing a plan
#
# `savePlan` writes a plan and the parameters that have values to a TOML file. Here we store the
# parameters that do not depend on the files:

plan = MPIRecoPlan("SinglePatch"; minFreq=80e3, recChannels=1:2, SNRThresh=2, iterations=3)
dir = mktempdir()
savePlan(joinpath(dir, "Dice.toml"), plan)

# [`addRecoPlanPath`](@ref) adds a folder to those in which plans are looked up. The new folder is
# searched first, so a plan with the same name as a plan of MPIReco replaces it:

addRecoPlanPath(dir)
x = reconstruct("Dice", measurement; sf, frames=1:10, numAverages=10, penalties=L2(0.1f0));

# A plan can also be given by the path of its file. The environment variable `MPIRECO_PLAN_DIRS`
# adds folders when MPIReco is loaded, separated by commas. [Provide Plans in a Package](@ref) shows
# how a package adds its plans.
