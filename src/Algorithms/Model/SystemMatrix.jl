export AbstractSystemMatrixParameters
"""
    AbstractSystemMatrixParameters <: AbstractImagingModelParameters

Supertype of the models with one system matrix of a calibration file `sf`. A subtype implements

    (params)(algoT, frequencies) -> system matrix, grid

and, for a system matrix in a basis, `MPIReco.systembasis(params, T, arrayType, shape)`. Reading, the layout for the solver
and the move to a device are steps of their own: a `ProcessResultCache` with `maxsize = 3` keeps each of them, so that a
change of the solver does not read the file again.
"""
abstract type AbstractSystemMatrixParameters <: AbstractImagingModelParameters end

frequencies(params::AbstractSystemMatrixParameters, algoT) = params.freqFilter(algoT, params.sf)

function (params::Union{P, ProcessResultCache{P}})(algoT::Type{<:AbstractMPIRecoAlgorithm}, freqs::AbstractVector,
                                                   solver::Type{<:AbstractLinearSolver}) where {P <: AbstractSystemMatrixParameters}
  (; sf) = unwrap(params)
  S, grid = params(algoT, freqs)
  S = params(algoT, S, solver)
  basis = systembasis(unwrap(params), eltype(S), Array, Tuple(shape(grid)))
  return ImagingModel(S; grid, space = MPICalibration(uuid(sf)), basis, frequencies = freqs)
end
function (params::AbstractSystemMatrixParameters)(::Type{<:AbstractMPIRecoAlgorithm}, S::AbstractMatrix,
                                                  solver::Type{<:AbstractLinearSolver})
  @debug "Preparing the system matrix for $solver"
  return first(prepareSF(solver, S, nothing))
end
function (params::AbstractSystemMatrixParameters)(::Type{<:AbstractMPIRecoAlgorithm}, model::ImagingModel,
                                                  arrayType::Type{<:AbstractArray})
  @debug "Moving the system matrix to $arrayType"
  basis = systembasis(params, eltype(model.operator), arrayType, size(model.geometry))
  return ImagingModel(adaptSF(arrayType, model.operator), model.geometry, basis, model.frequencies)
end

# the basis in which a system matrix is given, an operator from coefficients to images of size `shape`
systembasis(params::AbstractSystemMatrixParameters, T, arrayType, shape) = nothing

# the keywords of getSF
function loadingkwargs(params::AbstractSystemMatrixParameters)
  tfCorrection = something(params.tfCorrection, rxHasTransferFunction(params.sf))
  kwargs = toKwargs(params; ignore = [:sf, :calibBGCorrection, :tfCorrection])
  return (; kwargs..., bgCorrection = params.calibBGCorrection, tfCorrection)
end
