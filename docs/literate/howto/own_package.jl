# # Provide Plans in a Package
#
# A package can define new parameters and algorithms and provide plans that use them. After
# `using` the package, its plans are called by name like those of MPIReco. This guide shows what the
# package needs.
#
# ## Laying out the package
#
# The plans are TOML files in a folder of the package:
#
# ```
# MyReconstructions.jl/
#   plans/
#     SinglePatchSNR.toml
#   src/
#     MyReconstructions.jl
#   Project.toml
# ```
#
# ## Registering plans and modules
#
# When the package is loaded, it registers the folder with `addplans!` and its module with
# `addmodule!` of AbstractImageReconstruction.jl, for the modality [`MPI`](@ref). Plan files
# refer to types by their module and name, and only the types of registered modules are loaded. Both calls belong in `__init__`, because they change the state of MPIReco
# when the program runs:
#
# ```julia
# module MyReconstructions
#
# using MPIReco
# export SNRWeightingParameters
#
# @parameter struct SNRWeightingParameters <: AbstractWeightingParameters
#   exponent::Float64 = 0.5
# end
# # ... and its method, see "Add Parameters of Your Own"
#
# function __init__()
#   addplans!(MPI(), joinpath(pkgdir(MyReconstructions), "plans"))
#   addmodule!(MPI(), MyReconstructions)
# end
#
# end
# ```
#
# ## Writing the plan files
#
# The easiest way to write a plan file is to change a plan of MPIReco and to store it. This
# example stores a plan with row norm weights:

using MPIReco

plan = MPIRecoPlan("SinglePatch")
plan.weighting = RecoPlan(RowNormWeightingParameters)
dir = mktempdir()
savePlan(joinpath(dir, "SinglePatchRowNorm.toml"), plan)
addplans!(MPI(), dir)
MPIRecoPlan("SinglePatchRowNorm").weighting

# In the file, `_type` names the type of each step with its module, and the steps of the plan are
# nested tables. These are the lines of the weighting:

text = read(joinpath(dir, "SinglePatchRowNorm.toml"), String)
print(match(r"\[plan\.weighting\](.|\n)*?(?=\n *\[plan\.(?!weighting)|\z)", text).match)

filter!(!=(normpath(abspath(dir))), MPIReco.PLANS.paths) #hide
nothing #hide

# Plans should contain the structure of the reconstruction, and values only where they belong to the
# method. Parameters that depend on the scanner or the measurement are set by the user
# ([Configure a Reconstruction with Plans](@ref)).
#
# A plan with the name of a plan of MPIReco replaces it, because the folders that were added last are
# searched first. Choose a new name to avoid this.
