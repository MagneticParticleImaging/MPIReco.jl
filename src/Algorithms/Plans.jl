# The registry of the modality MPI, plans and reconstruction by name

const DEFAULT_PLANS_PATH = @path joinpath(@__DIR__, "..", "..", "reconstructions")
const PLANS = PlanRegistry(modules = [MPIReco, MPIFiles, RegularizedLeastSquares, TomographicProblems])
AbstractImageReconstruction.registry(::MPI) = PLANS

export MPIRecoPlan, MPIRecoPlans, MPIRecoForm, MPIRecoForms
"""
    MPIRecoPlan(name; kwargs...) -> RecoPlan

The plan `name` of the modality [`MPI`](@ref) with the parameters `kwargs` set: `RecoPlan(MPI(),
name; kwargs...)` of AbstractImageReconstruction.jl. `name` is the name of a plan of MPIReco such as `"SinglePatch"`,
of a plan in a folder added with `addplans!(MPI(), folder)` or listed in the environment variable
`MPIRECO_PLAN_DIRS`, or the path of a plan file. `build(plan)` gives the algorithm.
"""
MPIRecoPlan(name::AbstractString; kwargs...) = RecoPlan(MPI(), name; kwargs...)

"""
    MPIRecoPlans() -> Vector{String}

The names of the plans of the modality [`MPI`](@ref) for [`MPIRecoPlan`](@ref) and `reconstruct`: `RecoPlans(MPI())` of
AbstractImageReconstruction.jl.
"""
MPIRecoPlans() = RecoPlans(MPI())

"""
    MPIRecoForm(name; kwargs...) -> RecoForm

The form `name` of the modality [`MPI`](@ref) with the settings `kwargs`: `RecoForm(MPI(), name; kwargs...)` of
AbstractImageReconstruction.jl. `name` is one of the names in [`MPIRecoForms`](@ref) or the path of a file with a form.
"""
MPIRecoForm(name::AbstractString; kwargs...) = RecoForm(MPI(), name; kwargs...)

"""
    MPIRecoForms()

The forms of the modality [`MPI`](@ref) with their names, labels and help texts: `RecoForms(MPI())` of
AbstractImageReconstruction.jl.
"""
MPIRecoForms() = RecoForms(MPI())

# not exported: a common name, called as `MPIReco.help`
@compat public help
"""
    MPIReco.help(name)
    MPIReco.help(name, setting)
    MPIReco.help(form, setting)

A description of all settings of the form `name` with their values, limits and choices, or of one `setting`:
`help(MPI(), name, setting)` of AbstractImageReconstruction.jl. The names are those in [`MPIRecoForms`](@ref). A `form` can
stand for its name.

# Example

```julia
MPIReco.help("SinglePatch", :solver)
```
"""
help(name::AbstractString, setting...) = AbstractImageReconstruction.help(MPI(), name, setting...)
help(form::RecoForm, setting...) = AbstractImageReconstruction.help(form, setting...)

"""
    reconstruct(name::AbstractString, data::MPIFile; cache = true, kwargs...)

Reconstruct `data` with the plan `name` of the modality [`MPI`](@ref), with the parameters `kwargs`:
`reconstruct(MPI(), name, data; cache, kwargs...)` of AbstractImageReconstruction.jl. `name` is the name of a
plan, such as `"SinglePatch"`, or the path of a plan file, see [`MPIRecoPlan`](@ref).

Later calls with the same name reuse cached results, such as the system matrix, as long as what they depend on is the same.
The results stay in memory: `cache = false` turns this off for a call, `emptycaches!(MPI())` frees the memory, and
`cachesize!(MPI(), n)` sets how many plans keep their results, 3 by default.

# Examples
```julia
julia> mdf = MPIFile("data.mdf");

julia> reconstruct("SinglePatch", mdf; sf, solver = "Kaczmarz", penalties = [L2(0.3f0)], iterations = 10, frames = 1:10)
```
"""
AbstractImageReconstruction.reconstruct(name::AbstractString, data::Union{MPIFile, AbstractArray}; kwargs...) =
  reconstruct(MPI(), name, data; kwargs...)
"""
    reconstruct(f, name::AbstractString, data; kwargs...)

Attach a callback `f(solver, frame, iteration)` to the reconstruction, passed as the `callbacks` keyword argument to
the solver, which takes a callback or a vector of callbacks. For more information on solver callbacks, see the
RegularizedLeastSquares documentation.
"""
AbstractImageReconstruction.reconstruct(f, name::AbstractString, data; kwargs...) =
  reconstruct(name, data; kwargs..., callbacks = f)

# The folders of the environment variable are searched before the plans of MPIReco
function addplandirs()
  addplans!(MPI(), DEFAULT_PLANS_PATH)
  for dir in filter(!isempty, split(get(ENV, "MPIRECO_PLAN_DIRS", ""), ","))
    @debug "Adding the plan folder $dir"
    addplans!(MPI(), dir)
  end
end
