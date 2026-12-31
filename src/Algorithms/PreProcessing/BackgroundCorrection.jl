export NoBackgroundCorrectionParameters
"""
    NoBackgroundCorrectionParameters()

Subtracts no background.
"""
struct NoBackgroundCorrectionParameters <: AbstractMPIBackgroundCorrectionParameters end

export InternalBackgroundCorrectionParameters
"""
    InternalBackgroundCorrectionParameters(; interpolateBG = false)

Subtracts the background frames of the measurement itself, with `interpolateBG` interpolated in time.
"""
@parameter struct InternalBackgroundCorrectionParameters <: AbstractMPIBackgroundCorrectionParameters
  "Interpolate the background between the background frames in time."
  interpolateBG::Bool = false
end

export ExternalBackgroundCorrection
"""
    ExternalBackgroundCorrection <: AbstractMPIBackgroundCorrectionParameters

Supertype of the corrections with a background measurement of its own. A subtype implements

    (params)(algoT, u, frequencies, frames; kwargs...) -> corrected u

for `u` with the dimensions frequency component, period and frame. `frames` are the numbers of the frames of `u` in the
measurement, as means for averaged frames. `kwargs` are the keywords of `getMeasurementsFD` with which `u` was loaded.
"""
abstract type ExternalBackgroundCorrection <: AbstractMPIBackgroundCorrectionParameters end

export SimpleExternalBackgroundCorrectionParameters
"""
    SimpleExternalBackgroundCorrectionParameters(; emptyMeas, bgFrames = [1])

Subtracts the mean of the frames `bgFrames` of the measurement `emptyMeas`.
"""
@parameter struct SimpleExternalBackgroundCorrectionParameters{E <: MPIFile} <: ExternalBackgroundCorrection
  "Measurement without an object."
  emptyMeas::E
  "Frames of the empty measurement to average."
  bgFrames::Union{Vector{Int64}, UnitRange{Int64}} = [1]
end
(params::SimpleExternalBackgroundCorrectionParameters)(::Type{<:AbstractMPIRecoAlgorithm}, u::AbstractArray, freqs, frames; kwargs...) =
  u .- getMeasurementsFD(params.emptyMeas, false; kwargs..., bgCorrection = false, frames = params.bgFrames,
                         numAverages = length(params.bgFrames), frequencies = freqs)

export LinearInterpolatedExternalBackgroundCorrectionParameters
"""
    LinearInterpolatedExternalBackgroundCorrectionParameters(; emptyMeas, bgFrames = 1:1, bgFramesPost = 1:1)

Subtracts a background that changes linearly from the mean of the frames `bgFrames` of the measurement `emptyMeas` to that
of `bgFramesPost`. The frame numbers are the times, the frames of the measurement lie between them.
"""
@parameter struct LinearInterpolatedExternalBackgroundCorrectionParameters{E <: MPIFile} <: ExternalBackgroundCorrection
  "Measurement without an object."
  emptyMeas::E
  "Frames of the empty measurement before the object."
  bgFrames::UnitRange{Int64} = 1:1
  "Frames of the empty measurement after the object."
  bgFramesPost::UnitRange{Int64} = 1:1
end
function (params::LinearInterpolatedExternalBackgroundCorrectionParameters)(::Type{<:AbstractMPIRecoAlgorithm}, u::AbstractArray, freqs, frames; kwargs...)
  start, stop = mean(params.bgFrames), mean(params.bgFramesPost)
  start == stop && throw(ArgumentError("bgFrames and bgFramesPost have the same mean, the background can't be interpolated"))
  (; emptyMeas, bgFrames, bgFramesPost) = params
  before = getMeasurementsFD(emptyMeas, false; kwargs..., bgCorrection = false, frames = bgFrames,
                             numAverages = length(bgFrames), frequencies = freqs)
  after = getMeasurementsFD(emptyMeas, false; kwargs..., bgCorrection = false, frames = bgFramesPost,
                            numAverages = length(bgFramesPost), frequencies = freqs)
  alpha = real(eltype(u)).(reshape((frames .- start) ./ (stop - start), 1, 1, :))
  return u .- (1 .- alpha) .* before .- alpha .* after
end
