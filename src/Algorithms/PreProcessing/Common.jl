export CommonPreProcessingParameters
# TODO Averaging:
# numAveraging always
# numPeriodAverages | averagePeriodsPerPatch, potentially as small structs?
"""
    CommonPreProcessingParameters(; measBGCorrection = NoBackgroundCorrectionParameters(), frames = nothing,
                                  tfCorrection = nothing, neglectBGFrames = true, numAverages = 1, numPeriodAverages = 1,
                                  numPeriodGrouping = 1, spectralLeakageCorrection = false, loadasreal = false)

Loads the frequency components of a measurement. By default, all frames without the background frames.
"""
@parameter struct CommonPreProcessingParameters{T<:AbstractMPIBackgroundCorrectionParameters} <: AbstractMPIPreProcessingParameters{T}
  "Correction of the background of the measurement."
  measBGCorrection::T = NoBackgroundCorrectionParameters()
  "Frames to load, such as `1:10`. All if not given."
  frames::Union{Nothing, UnitRange{Int64}, Vector{Int64}} = nothing
  "Correct the transfer function of the receiver. By default if the file has one."
  tfCorrection::Union{Bool, Nothing} = nothing
  "Count only the frames with the object, not the background frames."
  neglectBGFrames::Bool = true
  "Number of frames to average. More frames give less noise."
  numAverages::Int64 = 1
  "Number of neighboring periods to average."
  numPeriodAverages::Int64 = 1
  "Number of periods that form one long period."
  numPeriodGrouping::Int64 = 1
  "Correct spectral leakage."
  spectralLeakageCorrection::Bool = false
  "Load the real and imaginary parts as real numbers."
  loadasreal::Bool = false
end

@cached :shared function (params::CommonPreProcessingParameters)(
    algoT::Type{<:AbstractMPIRecoAlgorithm}, f::MPIFile, frequencies::Union{Vector{CartesianIndex{2}}, Nothing} = nothing)
  @debug "Loading the measurement" file = filepath(f) params.frames params.numAverages
  return MPIMeasurement(loadmeasurement(params, algoT, f, frequencies); frametime = frametime(f, params.numAverages))
end

"""
    MPIReco.frametime(f::MPIFile, numAverages = 1)

The time in seconds from a frame of `f` to the next after averaging `numAverages` frames.
"""
frametime(f::MPIFile, numAverages = 1) = acqNumAverages(f) * dfCycle(f) * numAverages

# the frequency components of the measurement with the dimensions component, period and frame, without the background
function loadmeasurement(params::CommonPreProcessingParameters, algoT, f::MPIFile, freqs)
  bg = params.measBGCorrection
  frames = something(params.frames, 1:(params.neglectBGFrames ? acqNumFGFrames(f) : acqNumFrames(f)))
  internal = bg isa InternalBackgroundCorrectionParameters
  u = getMeasurementsFD(f, params.neglectBGFrames; loadingkwargs(params, f)..., frames, params.numAverages, frequencies = freqs,
                        bgCorrection = internal, (internal ? (; bg.interpolateBG) : (;))...)
  bg isa ExternalBackgroundCorrection || return u
  frames = [mean(group) for group in Iterators.partition(frames, params.numAverages)]
  return bg(algoT, u, freqs, frames; loadingkwargs(params, f)...)
end
# the keywords of getMeasurementsFD that a background measurement shares with the measurement
loadingkwargs(params::CommonPreProcessingParameters, f) =
  (; params.numPeriodAverages, params.numPeriodGrouping, params.spectralLeakageCorrection, params.loadasreal,
     tfCorrection = something(params.tfCorrection, rxHasTransferFunction(f)))
