export AbstractFrequencyFilterParameter
abstract type AbstractFrequencyFilterParameter <: AbstractMPIRecoParameters end

export NoFrequencyFilterParameter
# TODO This requires numPeriodAverages and numPeriodGrouping and should use a freq. loading function from MPIFiles
struct NoFrequencyFilterParameter <: AbstractFrequencyFilterParameter end

function (params::NoFrequencyFilterParameter)(::Type{<:AbstractMPIRecoAlgorithm}, file::MPIFile)
  return collect(vec(CartesianIndices((rxNumFrequencies(file), rxNumChannels(file)))))
end

export DirectSelectionFrequencyFilterParameters
"""
    DirectSelectionFrequencyFilterParameters(; freqIndices)

The given frequency components: a vector of `CartesianIndex(component, channel)`, or of integers for the same components of
all receive channels.
"""
struct DirectSelectionFrequencyFilterParameters{T <: Union{Integer, CartesianIndex{2}}, FIT <: AbstractVector{T}} <: AbstractFrequencyFilterParameter
  freqIndices::Union{Nothing, FIT}
  function DirectSelectionFrequencyFilterParameters(;freqIndices::FIT = nothing) where FIT
    if isnothing(freqIndices)
      el = CartesianIndex{2}
      v = Vector{el}
    else
      el = eltype(freqIndices)
      v = typeof(freqIndices)
    end
    new{el, v}(freqIndices)
  end
end
function (params::DirectSelectionFrequencyFilterParameters)(::Type{<:AbstractMPIRecoAlgorithm}, file::MPIFile)
  return vec([CartesianIndex{2}(i, j) for i in params.freqIndices, j in 1:rxNumChannels(file)])
end
function (params::DirectSelectionFrequencyFilterParameters{<:CartesianIndex{2}})(::Type{<:AbstractMPIRecoAlgorithm}, file::MPIFile)
  return params.freqIndices
end

# Could possible also be nested
export SNRThresholdFrequencyFilterParameter
@parameter struct SNRThresholdFrequencyFilterParameter <: AbstractFrequencyFilterParameter
  minFreq::Float64 = 0.0
  maxFreq::Union{Float64, Nothing} = nothing
  recChannels::Union{Vector{Int64}, UnitRange{Int64}, Nothing} = nothing
  SNRThresh::Float64=-1.0
  #sortBySNR::Bool = false
  numPeriodAverages::Int64 = 1
  numPeriodGrouping::Int64 = 1
  maxMixingOrder::Int64 = -1
  numSidebandFreqs::Int64 = -1
end
export defaultParameterMaxFreq, defaultParameterMinFreq, defaultParameterRecChannels
defaultParameterMaxFreq(new::MPIFile) = rxBandwidth(new)
defaultParameterMaxFreq(new::Missing) = missing
defaultParameterMinFreq(new::MPIFile) = first(rxFrequencies(new))
defaultParameterMinFreq(new::Missing) = missing
defaultParameterRecChannels(new::MPIFile) = 1:rxNumChannels(new)
defaultParameterRecChannels(new::Missing) = missing
export FreqNumThresholdFrequencyFilterParameter
@parameter struct FreqNumThresholdFrequencyFilterParameter <: AbstractFrequencyFilterParameter
  minFreq::Float64 = 0.0
  maxFreq::Union{Float64, Nothing} = nothing
  recChannels::Union{UnitRange{Int64}, Nothing} = nothing
  numUsedFreqs::Int64=1
  #sortBySNR::Bool = false
  numPeriodAverages::Int64 = 1
  numPeriodGrouping::Int64 = 1
  maxMixingOrder::Int64 = -1
  numSidebandFreqs::Int64 = -1
end

function (params::AbstractFrequencyFilterParameter)(::Type{<:AbstractMPIRecoAlgorithm}, file::MPIFile)
  kwargs = toKwargs(params, default = Dict{Symbol, Any}(:maxFreq => rxBandwidth(file), :recChannels => 1:rxNumChannels(file))) 
  filterFrequencies(file; kwargs...)
end

export CompositeFrequencyFilterParameters
@parameter struct CompositeFrequencyFilterParameters <: AbstractFrequencyFilterParameter
  filters::Vector{AbstractFrequencyFilterParameter}
end
function (params::CompositeFrequencyFilterParameters)(algoT::Type{<:AbstractMPIRecoAlgorithm}, file::MPIFile)
  return reduce(intersect, filter(!isnothing, map(p -> p(algoT, file), params.filters)))
end
