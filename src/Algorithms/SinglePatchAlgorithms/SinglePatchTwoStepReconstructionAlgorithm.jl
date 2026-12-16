export SinglePatchTwoStepReconstructionParameters, SinglePatchTwoStepReconstructionAlgorithm
"""
    SinglePatchTwoStepReconstructionParameters(; Γ, sf, sfLoadHigh, sfLoadLow, solverParams_high, solverParams_low,
                                                 penalties_high, penalties_low, constraints_high, constraints_low,
                                                 weightingParams, arrayType)

Reconstructs high and low concentrations in two steps. The first reconstruction, with the parameters `high`, gives the
high concentrations: the voxels whose magnitude is at least the fraction `Γ` of the maximum. Their signal is subtracted
from the measurement, and the second reconstruction, with the parameters `low`, gives the rest. The result is the sum of
both. Both system matrices must lie on the same grid.
"""
@parameter struct SinglePatchTwoStepReconstructionParameters{L_H<:AbstractSystemMatrixLoadingParameter, L_L<:AbstractSystemMatrixLoadingParameter,
  arrT<:AbstractArray, SP_H<:AbstractSolverParameters, SP_L<:AbstractSolverParameters, P_H<:AbstractVector, P_L<:AbstractVector,
  C_H<:AbstractVector, C_L<:AbstractVector, W<:AbstractWeightingParameters} <: AbstractSinglePatchReconstructionParameters
  # Threshhold
  Γ::Float64
  # File
  sf::MPIFile
  sfLoadHigh::Union{L_H, AbstractUtilityReconstructionParameters{L_H}}
  sfLoadLow::Union{L_L, AbstractUtilityReconstructionParameters{L_L}}
  arrayType::Type{arrT} = Array
  # Solver
  solverParams_high::SP_H
  solverParams_low::SP_L
  penalties_high::P_H = []
  penalties_low::P_L = []
  constraints_high::C_H = [PositiveProjection()]
  constraints_low::C_L = [PositiveProjection()]
  weightingParams::Union{W, AbstractUtilityReconstructionParameters{W}} = NoWeightingParameters()
end
@reconstruction constructor = false mutable struct SinglePatchTwoStepReconstructionAlgorithm{P<:AbstractSinglePatchAlgorithmParameters} <: AbstractSinglePatchReconstructionAlgorithm
  @parameter params::P
  # Could also do reconstruction progress meter here
  algoHigh::SinglePatchReconstructionAlgorithm
  algoLow::SinglePatchReconstructionAlgorithm
end

function SinglePatchReconstruction(params::SinglePatchParameters{<:AbstractMPIPreProcessingParameters, <:SinglePatchTwoStepReconstructionParameters, PT}) where {PT <:AbstractMPIPostProcessingParameters}
  return SinglePatchTwoStepReconstructionAlgorithm(params)
end
function SinglePatchTwoStepReconstructionAlgorithm(params::SinglePatchParameters{<:AbstractMPIPreProcessingParameters, <:SinglePatchTwoStepReconstructionParameters, PT}) where {PT <:AbstractMPIPostProcessingParameters}
  reco = params.reco
  recoHigh = SinglePatchReconstructionParameter(; reco.sf, sfLoad = reco.sfLoadHigh, reco.arrayType, solverParams = reco.solverParams_high,
                                                penalties = reco.penalties_high, constraints = reco.constraints_high, reco.weightingParams)
  recoLow = SinglePatchReconstructionParameter(; reco.sf, sfLoad = reco.sfLoadLow, reco.arrayType, solverParams = reco.solverParams_low,
                                               penalties = reco.penalties_low, constraints = reco.constraints_low, reco.weightingParams)
  algoHigh = SinglePatchReconstruction(SinglePatchParameters(; params.pre, reco = recoHigh))
  algoLow = SinglePatchReconstruction(SinglePatchParameters(; params.pre, reco = recoLow))
  if shape(algoHigh.grid) != shape(algoLow.grid)
    throw(ArgumentError("the system matrices of the two steps have the grids $(shape(algoHigh.grid)) and $(shape(algoLow.grid)); they must be the same"))
  end
  return SinglePatchTwoStepReconstructionAlgorithm{typeof(params)}(params, algoHigh, algoLow, @reconstruction_internals SinglePatchTwoStepReconstructionAlgorithm)
end
recoAlgorithmTypes(::Type{SinglePatchTwoStepReconstructionAlgorithm}) = SystemMatrixBasedAlgorithm()

function (params::SinglePatchParameters)(algo::SinglePatchTwoStepReconstructionAlgorithm, data::MPIFile)
  (; algoHigh, algoLow) = algo

  # First reconstruction
  uHigh = params.pre(algoHigh, data, algoHigh.freqs)
  cHigh = algoHigh.params.reco(algoHigh, uHigh)

  # Thresholding
  thresh = maximum(abs, cHigh) * params.reco.Γ
  cThresh = map(x -> abs(x) < thresh ? zero(x) : x, cHigh)

  # Second reconstruction without the signal of the first, the preprocessed measurement may be cached and is not changed
  uLow = params.pre(algoLow, data, algoLow.freqs)
  cLow = algoLow.params.reco(algoLow, uLow .- reshape(projectframes(algoLow, cThresh), size(uLow)))

  result = params.post(algo, cLow + cThresh)
  return finalizeResult(algoLow, result, data)
end

# the signal of the concentrations c, with the dimensions (contrast, x, y, z, frame), in the rows of the system matrix
function projectframes(algo::SinglePatchReconstructionAlgorithm, c::AbstractArray{T, 5}) where T
  x = reshape(permutedims(c, (2, 3, 4, 1, 5)), :, size(c, 5))
  x = adapt(algo.arrayType, map(eltype(algo.S), x))
  B = getLinearOperator(algo, algo.params.reco)
  coefficients(frame) = isnothing(B) ? x[:, frame] : adjoint(B) * x[:, frame]
  return reduce(hcat, [algo.S * coefficients(frame) for frame in axes(x, 2)])
end
