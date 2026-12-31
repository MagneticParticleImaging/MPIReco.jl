export AbstractFrequencyFilterParameter
"""
    AbstractFrequencyFilterParameter <: AbstractMPIRecoParameters

Supertype of the parameters that choose the frequency components of a reconstruction. A subtype implements

    (params)(algoT, file::MPIFile) -> Vector{CartesianIndex{2}}

for the calibration `file`. A component is `CartesianIndex(component, channel)`.
"""
abstract type AbstractFrequencyFilterParameter <: AbstractMPIRecoParameters end

export NoFrequencyFilterParameter
# TODO This requires numPeriodAverages and numPeriodGrouping and should use a freq. loading function from MPIFiles
"""
    NoFrequencyFilterParameter()

Uses all frequency components of all receive channels.
"""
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
"""
    SNRThresholdFrequencyFilterParameter(; minFreq = 0.0, maxFreq = nothing, recChannels = nothing, SNRThresh = -1.0,
                                         numPeriodAverages = 1, numPeriodGrouping = 1, maxMixingOrder = -1,
                                         numSidebandFreqs = -1)

Chooses the frequency components that meet all conditions.

* `minFreq`, `maxFreq`: the range of the frequencies in Hz, by default up to the bandwidth of the receiver
* `recChannels`: the receive channels, by default all
* `SNRThresh`: the smallest signal-to-noise ratio in the calibration, with a value of 0 or less no threshold
* `maxMixingOrder`: the largest mixing order, with a value of 0 or less no limit. It needs `numPeriodGrouping = 1`.
* `numSidebandFreqs`: for grouped periods, the largest distance to a component of a single period, with a value of 0 or
  less no limit
* `numPeriodAverages`, `numPeriodGrouping`: the same values as in the preprocessing, see
  [`CommonPreProcessingParameters`](@ref)
"""
@parameter struct SNRThresholdFrequencyFilterParameter <: AbstractFrequencyFilterParameter
  "Lowest frequency. The drive field disturbs low frequencies."
  minFreq::Float64 = 0.0
  "Highest frequency. The bandwidth of the receiver if not given."
  maxFreq::Union{Float64, Nothing} = nothing
  "Receive channels, such as `1:2`. All if not given."
  recChannels::Union{Vector{Int64}, UnitRange{Int64}, Nothing} = nothing
  "Smallest signal-to-noise ratio in the calibration. Larger values use fewer components with less noise."
  SNRThresh::Float64=-1.0
  #sortBySNR::Bool = false
  "Number of neighboring periods to average."
  numPeriodAverages::Int64 = 1
  "Number of periods that form one long period."
  numPeriodGrouping::Int64 = 1
  "Largest mixing order of the drive field frequencies. No limit for 0 or less."
  maxMixingOrder::Int64 = -1
  "For grouped periods, the largest distance to a component of a single period. No limit for 0 or less."
  numSidebandFreqs::Int64 = -1
end
export defaultParameterMaxFreq, defaultParameterMinFreq, defaultParameterRecChannels
defaultParameterMaxFreq(new::MPIFile) = rxBandwidth(new)
defaultParameterMinFreq(new::MPIFile) = first(rxFrequencies(new))
defaultParameterRecChannels(new::MPIFile) = 1:rxNumChannels(new)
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
"""
    CompositeFrequencyFilterParameters(; filters)

Chooses the frequency components that all `filters` choose.
"""
@parameter struct CompositeFrequencyFilterParameters <: AbstractFrequencyFilterParameter
  filters::Vector{AbstractFrequencyFilterParameter}
end
function (params::CompositeFrequencyFilterParameters)(algoT::Type{<:AbstractMPIRecoAlgorithm}, file::MPIFile)
  return reduce(intersect, filter(!isnothing, map(p -> p(algoT, file), params.filters)))
end
