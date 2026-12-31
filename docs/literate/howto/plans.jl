# # Configure a Reconstruction
#
# A reconstruction of MPIReco has a name, such as `"SinglePatch"`, and settings. A form lists the
# settings that matter for most measurements. Behind it is a plan of
# [AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl),
# which describes all steps of the algorithm with all their parameters. This guide shows how to use
# the form and the plan, reuse an algorithm, replace a step and store a reconstruction of your own.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10);

# ## Finding a reconstruction
#
# [`MPIRecoForms`](@ref) lists the reconstructions with a short description:

MPIRecoForms()

# [`MPIRecoForm`](@ref) shows the settings of one of them, with their values, limits and choices:

form = MPIRecoForm("SinglePatch")

# [`MPIReco.help`](@ref) describes a setting, for example what its choices do, or without a key all
# settings. The page [Reconstructions](@ref) has this description of all reconstructions:

MPIReco.help("SinglePatch", :weighting)

# ## Setting values by name
#
# `reconstruct(name, data; kwargs...)` takes the settings as keywords. A choice is given by its name:

x = reconstruct("SinglePatch", measurement; params..., iterations=3, penalties=[L2(0.1)], weighting="rows");

# The form can also be filled in first. The REPL completes the settings after `form.` and the tab key.
# The settings of the image grid follow the calibration as soon as `sf` is set:

form.sf = sf
form.gridsize

# A setting such as `numPeriodAverages` belongs to several steps of the reconstruction, which have to agree. The form
# sets it in all of them. Some choices replace a step and bring settings of their own. With another solver, the form has its
# options:

form.solver = "FISTA"
form.restart = "gradient"
form

# A wrong value gives an error that names the setting:

try
  form.iterations = 0
catch err
  showerror(stdout, err)
end

# ## Setting all parameters
#
# The plan has more parameters than the form. They are set by their names as keywords as well, here
# positions of the calibration that are interpolated from their neighbors:

x = reconstruct("SinglePatch", measurement; params..., iterations=3, penalties=[L2(0.1)], deadPixels=[100, 101]);

# `RecoPlan(form)` is the plan of a form, and [`MPIRecoPlan`](@ref) returns the plan of a name. Displaying it
# lists the steps and their parameters, including those that are not set:

plan = MPIRecoPlan("SinglePatch"; params..., penalties=[L2(0.1)])

# Parameters can also be set directly in a step of the plan:

plan.reco.solver.iterations = 5
plan.model.freqFilter.SNRThresh

# ## Reusing an algorithm
#
# `build` turns the plan into the algorithm. Building it reads the system matrix. The algorithm then
# reconstructs any number of measurements with the same parameters:

algo = build(plan)
x = reconstruct(algo, measurement);

# ## Replacing a step
#
# A step is a set of parameters, and it can be replaced by another object of the right type. The steps
# of [`IterativeReconstruction`](@ref) are `pre`, `model`, `weighting`, `bgEstimation` and
# `reco`, some of which contain further steps. This reconstruction replaces the weighting and
# the constraints:

x = reconstruct("SinglePatch", measurement; params..., weighting=RowNormWeightingParameters(),
                constraints=[RealProjection()]);

# ## Storing your own reconstruction
#
# A reconstruction with other values can be stored under a name of its own. `saveForm` writes the form
# together with its plan. Here we store the settings that do not depend on the files:

form = MPIRecoForm("SinglePatch"; minFreq=80e3, recChannels=1:2, SNRThresh=2, iterations=3)
dir = mktempdir()
saveForm(joinpath(dir, "Dice.toml"), form, MPI())

# `addplans!` adds the folder to those in which reconstructions are looked up. It is searched first, so a
# file with the name of a reconstruction of MPIReco replaces it:

addplans!(MPI(), dir)
x = reconstruct("Dice", measurement; sf, frames=1:10, numAverages=10, penalties=[L2(0.1)]);
filter!(!=(normpath(abspath(dir))), MPIReco.PLANS.paths) #hide
nothing #hide

# A plan can also be stored without a form, with `savePlan`. It works in `reconstruct` as well, but has no
# choices by name and is listed by [`MPIRecoPlans`](@ref) only. A file can also be given by its path instead of a
# name. The environment variable `MPIRECO_PLAN_DIRS` adds folders when MPIReco is loaded, separated by commas.
# [Provide Plans in a Package](@ref) shows how a package adds its plans.
