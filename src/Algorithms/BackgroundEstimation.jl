export AbstractBGDictLoader
"""
    AbstractBGDictLoader <: AbstractMPIRecoParameters

Supertype of the parameters that load background measurements for a [`BGDictParameter`](@ref). A subtype implements

    (params)(algoT, frequencies) -> matrix

with a row per background measurement and a column per frequency component.
"""
abstract type AbstractBGDictLoader <: AbstractMPIRecoParameters end
export MeasurementBGDictLoader
"""
    MeasurementBGDictLoader(; file, bgFrames = measBGFrameIdx(file), numPeriodGrouping = acqNumPeriodsPerFrame(file),
                            numPeriodAverages = 1, bgAverages = 1)

Loads the frames `bgFrames` of the measurement `file`, with `bgAverages` frames averaged.
"""
@parameter struct MeasurementBGDictLoader{T} <: AbstractBGDictLoader where {T<:MPIFile}
  file::T
  bgFrames::Union{UnitRange{Int64}, Vector{Int64}} = measBGFrameIdx(file)
  numPeriodGrouping::Int64 = acqNumPeriodsPerFrame(file)
  numPeriodAverages::Int64 = 1
  bgAverages::Int64 = 1
end
function (params::MeasurementBGDictLoader)(algoT::Type{<:AbstractMPIRecoAlgorithm}, freqs::Vector{CartesianIndex{2}})
  uEmpty = getMeasurementsFD(params.file, false, frequencies=freqs, frames=params.bgFrames, numAverages=params.bgAverages, spectralLeakageCorrection=false, bgCorrection=false, numPeriodGrouping = params.numPeriodGrouping, numPeriodAverages = params.numPeriodAverages)
  return transpose(reshape(uEmpty, :, div(length(params.bgFrames),params.bgAverages)))
end
export SystemMatrixBGDictLoader
"""
    SystemMatrixBGDictLoader(; file)

Loads the background measurements of the calibration `file`.
"""
@parameter struct SystemMatrixBGDictLoader{T} <: AbstractBGDictLoader where {T<:MPIFile}
  file::T
end
function (params::SystemMatrixBGDictLoader)(algoT::Type{<:AbstractMPIRecoAlgorithm}, freqs::Vector{CartesianIndex{2}})
  idxBGFrames = measBGFrameIdx(params.file)
  D = measData(params.file, idxBGFrames)
  D_ = reshape(D, size(D,1), size(D,2), size(D,3), size(D,4))
  return reshape(D_[:,freqs,:],length(idxBGFrames),:)
end

export BGDictParameter
"""
    BGDictParameter(; loader, dictSize = 2)

The dictionary of a background signal: the first `dictSize` left singular vectors of the background measurements that the
vector `loader` of [`AbstractBGDictLoader`](@ref) loads.
"""
@parameter struct BGDictParameter <: AbstractMPIRecoParameters
  "Sources of the background patterns, a list such as `[SystemMatrixBGDictLoader(file = sf)]`."
  loader::Vector{AbstractBGDictLoader}
  "Number of patterns of the background."
  dictSize::Int64 = 2
end

function (params::BGDictParameter)(algoT::Type{<:AbstractMPIRecoAlgorithm}, freqs)
  U,S,V = params.loader(algoT, freqs)
  for l=1:params.dictSize
    U[:,l] *= (S[l] / S[1])^(1/2)
  end
  return U[:,1:params.dictSize]
end

function (loader::Vector{T})(algoT::Type{<:AbstractMPIRecoAlgorithm}, freqs) where {T<:AbstractBGDictLoader}
  tempBGs = []
  for load in loader
    push!(tempBGs, load(algoT, freqs))
  end
  return svd(transpose(cat(tempBGs..., dims=1)))
end

export AbstractBackgroundEstimationParameters
"""
    AbstractBackgroundEstimationParameters <: AbstractMPIRecoParameters

Supertype of the parameters for a background that is estimated with the image. A subtype implements

    (params)(algoT, frequencies) -> BackgroundModel or nothing
"""
abstract type AbstractBackgroundEstimationParameters <: AbstractMPIRecoParameters end

export NoBackgroundEstimationParameters
"""
    NoBackgroundEstimationParameters()

Estimates no background.
"""
struct NoBackgroundEstimationParameters <: AbstractBackgroundEstimationParameters end
(params::NoBackgroundEstimationParameters)(::Type{<:AbstractMPIRecoAlgorithm}, freqs) = nothing

export BackgroundEstimationParameters
"""
    BackgroundEstimationParameters(; bgDict, β)

Estimates a background signal together with the particle concentration: a combination of the vectors of the dictionary
`bgDict`, a [`BGDictParameter`](@ref). `β` is the weight of the squared norm of their coefficients, which is not normalized
and must be positive. The penalties and constraints of the reconstruction apply to the concentration. It needs the solver
`Kaczmarz`, an `L2` penalty with a positive weight and a system matrix without a basis.
"""
@parameter struct BackgroundEstimationParameters <: AbstractBackgroundEstimationParameters
  "Patterns of the background."
  bgDict::BGDictParameter
  "Weight of the penalty on the background. Smaller values allow a stronger background."
  β::Float32

  @validate begin
    @assert β > 0 "β must be positive"
  end
end
function (params::BackgroundEstimationParameters)(algoT::Type{<:AbstractMPIRecoAlgorithm}, freqs)
  @debug "Building the dictionary of the background" vectors = params.bgDict.dictSize
  return BackgroundModel(params.bgDict(algoT, freqs), params.β)
end
