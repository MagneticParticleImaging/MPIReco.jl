export AbstractSystemMatrixParameters
"""
    AbstractSystemMatrixParameters <: AbstractImagingModelParameters

Supertype of the models with one system matrix of a calibration file `sf`. A subtype implements

    (params)(algoT, frequencies) -> system matrix, grid

and, for a system matrix in a basis, [`MPIReco.systembasis`](@ref). The model with the system matrix in the layout for
the solver and its copy on a device are cached, each with the last two results, so that the two system matrices of a
[`TwoStepReconstruction`](@ref) stay in the caches. A subtype does not cache the matrix it reads, which would keep
another copy in memory.
"""
abstract type AbstractSystemMatrixParameters <: AbstractImagingModelParameters end

frequencies(params::AbstractSystemMatrixParameters, algoT) = params.freqFilter(algoT, params.sf)

# The key has the layout and not the solver: solvers with the same layout share the system matrix
@cached :shared maxsize=2 name=:systemmatrix key=(params, algoT, freqs, lazytranspose(solver)) function (
    params::AbstractSystemMatrixParameters)(algoT::Type{<:AbstractMPIRecoAlgorithm}, freqs::AbstractVector,
                                            solver::Type{<:AbstractLinearSolverSpec})
  (; sf) = params
  S, grid = prepareSF(solver, params(algoT, freqs)...)
  basis = systembasis(params, eltype(S), Array, Tuple(shape(grid)))
  return ImagingModel(S; grid, space = MPICalibration(uuid(sf)), basis, frequencies = freqs)
end
@cached :shared maxsize=2 name=:systemmatrixdevice key=(params, byidentity(model.operator), arrayType) function (
    params::AbstractSystemMatrixParameters)(::Type{<:AbstractMPIRecoAlgorithm}, model::ImagingModel,
                                            arrayType::Type{<:AbstractArray})
  @debug "Moving the system matrix to $arrayType"
  basis = systembasis(params, eltype(model.operator), arrayType, size(model.geometry))
  return ImagingModel(adaptSF(arrayType, model.operator), model.geometry, basis, model.frequencies)
end

"""
    MPIReco.systembasis(params::AbstractSystemMatrixParameters, T, arrayType, shape)

The basis in which the system matrix of `params` is given, an operator from its coefficients to images of size `shape`
with element type `T` in the memory of `arrayType`, or `nothing` for a system matrix of voxels.
"""
systembasis(params::AbstractSystemMatrixParameters, T, arrayType, shape) = nothing

# the keywords of getSF, without those that are `nothing`: `getSF` takes their defaults from the file
function loadingkwargs(params::AbstractSystemMatrixParameters)
  tfCorrection = something(params.tfCorrection, rxHasTransferFunction(params.sf))
  kwargs = toKwargs(params; ignore = [:sf, :calibBGCorrection, :tfCorrection])
  filter!(kw -> !isnothing(last(kw)), kwargs)
  return (; kwargs..., bgCorrection = params.calibBGCorrection, tfCorrection)
end
