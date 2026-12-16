export SinglePatchReconstructionAlgorithm, SinglePatchReconstructionParameter, SinglePatchParameters

abstract type AbstractSinglePatchReconstructionAlgorithm <: AbstractMPIRecoAlgorithm end
abstract type AbstractSinglePatchReconstructionParameters <: AbstractMPIReconstructionParameters end
abstract type AbstractSinglePatchAlgorithmParameters <: AbstractMPIRecoParameters end

@parameter mutable struct SinglePatchParameters{PR<:AbstractMPIPreProcessingParameters,
     R<:AbstractSinglePatchReconstructionParameters, PT<:AbstractMPIPostProcessingParameters} <: AbstractSinglePatchAlgorithmParameters
  pre::Union{PR, AbstractUtilityReconstructionParameters{PR}}
  reco::R
  post::PT = NoPostProcessing() 
end
  
function (params::SinglePatchParameters)(algo::T, data::MPIFile, frequencies::Union{Vector{CartesianIndex{2}}, Nothing} = nothing) where {T<:AbstractSinglePatchReconstructionAlgorithm}
  result = params.pre(algo, data, frequencies)
  result = params.reco(algo, result)
  result = params.post(algo, result)
  result = finalizeResult(algo, result, data)
  return result
end
function (params::SinglePatchParameters)(algo::T, data::AbstractArray, args...) where {T<:AbstractSinglePatchReconstructionAlgorithm}
  throw(ArgumentError("SinglePatchAlgorithms are not defined for the given arguments, expected <: MPIFile, found $(typeof(data))"))
end

function finalizeResult(algo::AbstractSinglePatchReconstructionAlgorithm, result, data::MPIFile)
  dt = acqNumAverages(data)*dfCycle(data)*numAverages(algo.params.pre)*1u"s"
  return recoImage(result, algo.grid, dt, MDFRecoMetadata(data); space=MPICalibration(uuid(algo.sf)))
end

### Raw Data
#consistenceCheck(algo.sf::MPIFile, u::AbstractArray{ComplexF})


include("SinglePatchAlgorithm.jl")
include("SinglePatchTwoStepReconstructionAlgorithm.jl")
include("SinglePatchBGEstimationAlgorithm.jl")
#include("SinglePatchTemporalRegularizationAlgorithm.jl")
