export AbstractWeightingParameters
"""
    AbstractWeightingParameters <: AbstractMPIRecoParameters

Supertype of the parameters for the weights of the rows of the operator and the measurement. A subtype implements

    (params)(algoT, frequencies, operator, sf) -> weights or nothing

`frequencies` are the components of the rows of one patch, `operator` the operator in host memory and `sf` the calibration
file, or `nothing`. The weights have one value per row of the operator. If they depend on the measurement, the subtype
implements `MPIReco.needsmeasurement(params) = true` and takes the [`MPIMeasurement`](@ref), with its data in the memory of
the reconstruction, as a last argument.
"""
abstract type AbstractWeightingParameters <: AbstractMPIRecoParameters end

# weights per frequency component for all patches, which are the rows of the operator. A real operator has two rows per
# component, one after the other: the real and the imaginary part.
function weightrows(weights, operator)
  if eltype(operator) <: Real && iseven(div(size(operator, 1), length(weights)))
    weights = repeat(weights, inner = 2)
  end
  return repeat(weights, div(size(operator, 1), length(weights)))
end

export NoWeightingParameters
"""
    NoWeightingParameters()

Uses no weights.
"""
struct NoWeightingParameters <: AbstractWeightingParameters end
(params::NoWeightingParameters)(::Type{<:AbstractMPIRecoAlgorithm}, args...) = nothing

export ChannelWeightingParameters
"""
    ChannelWeightingParameters(; channelWeights = [1.0, 1.0, 1.0])

A weight per receive channel.
"""
@parameter struct ChannelWeightingParameters <: AbstractWeightingParameters
  "Weight of each receive channel."
  channelWeights::Vector{Float64} = [1.0, 1.0, 1.0]
end
(params::ChannelWeightingParameters)(::Type{<:AbstractMPIRecoAlgorithm}, freqs::Vector{CartesianIndex{2}}, operator, args...) =
  weightrows(map(x-> params.channelWeights[x[2]], freqs), operator)

export WhiteningWeightingParameters
"""
    WhiteningWeightingParameters(; whiteningMeas, tfCorrection = nothing)

Weights with the inverse standard deviation of the background frames of `whiteningMeas`.
"""
@parameter struct WhiteningWeightingParameters{SF <: MPIFile} <: AbstractWeightingParameters
  "File with the background frames that give the noise."
  whiteningMeas::SF
  "Correct the transfer function of the receiver. By default if the file has one."
  tfCorrection::Union{Bool, Nothing} = nothing
end
# Cached without the operator, of which only the size and element type enter
@cached :shared key=(params, freqs, size(operator), eltype(operator)) function (params::WhiteningWeightingParameters)(
    ::Type{<:AbstractMPIRecoAlgorithm}, freqs::Vector{CartesianIndex{2}}, operator, args...)
  u_bg = getMeasurementsFD(params.whiteningMeas, false, tfCorrection = something(params.tfCorrection, rxHasTransferFunction(params.whiteningMeas)),
                           frequencies=freqs, frames=measBGFrameIdx(params.whiteningMeas), bgCorrection = false)
  return weightrows(inverseweights(std(u_bg, dims=3)), operator)
end
"""
    MPIReco.inverseweights(noise)

The weights of the frequency components from their `noise`: the inverse, 1 for the component with the least noise.
"""
inverseweights(noise) = minimum(abs.(vec(noise))) ./ abs.(vec(noise))

export SystemMatrixWhiteningWeightingParameters
"""
    SystemMatrixWhiteningWeightingParameters(; tfCorrection = nothing)

Weights with the inverse noise of the calibration, the standard deviation of its background measurements. It needs one
calibration file.
"""
@parameter struct SystemMatrixWhiteningWeightingParameters <: AbstractWeightingParameters
  "Correct the transfer function of the receiver. By default if the file has one."
  tfCorrection::Union{Bool, Nothing} = nothing
end
@cached :shared key=(params, freqs, size(operator), eltype(operator), sf) function (
    params::SystemMatrixWhiteningWeightingParameters)(::Type{<:AbstractMPIRecoAlgorithm},
                                                      freqs::Vector{CartesianIndex{2}}, operator, sf)
  if isnothing(sf) || (sf isa MultiMPIFile && length(sf) != 1)
    throw(ArgumentError("whitening with the noise of the calibration needs one calibration file, got " *
                        (isnothing(sf) ? "none" : string(length(sf)))))
  end
  # Of several contrasts, the first one gives the noise
  file = sf isa Union{MultiContrastFile, MultiMPIFile} ? sf[1] : sf
  noise = noiseEstimate(file; frequencies = freqs, tfCorrection = something(params.tfCorrection, rxHasTransferFunction(file)))
  return weightrows(inverseweights(noise), operator)
end
export RowNormWeightingParameters
"""
    RowNormWeightingParameters()

Weights with the inverse norm of the rows of the operator.
"""
struct RowNormWeightingParameters <: AbstractWeightingParameters end
(params::RowNormWeightingParameters)(::Type{<:AbstractMPIRecoAlgorithm}, freqs, operator, args...) =
  map(r -> 1/sqrt(rownorm²(operator, r)), 1:size(operator, 1))

export CustomWeightingParameters
"""
    CustomWeightingParameters(; weights = nothing)

The given weights, one per row of the operator.
"""
@parameter struct CustomWeightingParameters{W <: Union{Nothing, AbstractVector}} <: AbstractWeightingParameters
  "Weight of each row of the operator."
  weights::W = nothing
end
(params::CustomWeightingParameters)(::Type{<:AbstractMPIRecoAlgorithm}, args...) = params.weights

export CompositeWeightingParameters
"""
    CompositeWeightingParameters(weightingParameters)

The product of the weights of several parameters.
"""
@parameter struct CompositeWeightingParameters{C <: AbstractWeightingParameters} <: AbstractWeightingParameters
  weightingParameters::Vector{C}
end
needsmeasurement(params::CompositeWeightingParameters) = any(needsmeasurement, params.weightingParameters)
function (params::CompositeWeightingParameters)(algoT::Type{<:AbstractMPIRecoAlgorithm}, args...)
  weights = filter(!isnothing, map(p -> p(algoT, args...), params.weightingParameters))
  return isempty(weights) ? nothing : reduce(.*, weights)
end
