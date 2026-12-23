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
  "Correction of the background of the measurement"
  measBGCorrection::T = NoBackgroundCorrectionParameters()
  "Frames to be retrieved from the data"
  frames::Union{Nothing, UnitRange{Int64}, Vector{Int64}} = nothing
  "If measurement should be corrected with a transfer function. Default behaviour (nothing) is `rxHasTransferFunction`"
  tfCorrection::Union{Bool, Nothing} = nothing
  "If the numbers in `frames` count only the foreground frames, and not all frames of the file"
  neglectBGFrames::Bool = true
  "Number of frames that should be averaged together"
  numAverages::Int64 = 1
  "Number of periods within a frame that should be averaged together"
  numPeriodAverages::Int64 = 1
  "Number of periods within a frame that should be grouped together, i.e. interpreted as one period"
  numPeriodGrouping::Int64 = 1
  "If spectral leakage should be corrected"
  spectralLeakageCorrection::Bool = false
  "If measurement data should be loaded as two real numbers instead of a complex one"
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
