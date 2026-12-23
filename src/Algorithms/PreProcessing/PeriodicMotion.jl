export PeriodicMotionPreProcessing
"""
    PeriodicMotionPreProcessing(; sf, frames = nothing, alpha = 3.0, choosePeak = 1, higherHarmonic = 1, windowType = 1,
                                samplingPrecision = true, measBGCorrection = NoBackgroundCorrectionParameters())

Loads a multi-patch measurement of an object in periodic motion, sorted by the phase of the motion: each frame of the
result is one state of the motion, with a value per patch.

* `sf`: system matrices, used to find the frequency of the motion
* `choosePeak`, `higherHarmonic`: the peak of the spectrum for the frequency of the motion, which is a multiple
  `higherHarmonic` of it
* `alpha`, `windowType`: the width and type of the window around a state: 1 is Hann, 2 is FT1A05 and 3 a rectangle
* `samplingPrecision`: rounds to a sample, and not to a period of the drive field

The system matrices of the model are those of the patches of the measurement, in the order of the files:
`MultiPatchParameters(; sf, opParams = ExplicitMultiPatchParameter(tfCorrection = false), ffPosSF = PatchFocusFieldPositions())`.
"""
@parameter struct PeriodicMotionPreProcessing{BG<:AbstractMPIBackgroundCorrectionParameters} <: AbstractMPIPreProcessingParameters{BG}
  measBGCorrection::BG = NoBackgroundCorrectionParameters()
  frames::Union{Nothing, UnitRange{Int64}} = nothing
  alpha::Float64 = 3.0
  choosePeak::Int64 = 1
  samplingPrecision::Bool = true
  windowType::Int64 = 1
  higherHarmonic::Int64 = 1
  sf::MultiMPIFile
end

@cached :shared function (params::PeriodicMotionPreProcessing)(::Type{<:AbstractMPIRecoAlgorithm}, f::MPIFile,
                                                               freqs = nothing)
  @debug "Loading the measurement of a periodic motion" file = filepath(f) params.frames
  bg = params.measBGCorrection
  frames = something(params.frames, 1:acqNumFrames(f))
  frequency = getMotionFreq(params.sf, f, params.choosePeak) ./ params.higherHarmonic
  repetitions = getRepetitionsOfSameState(f, frequency, frames)
  u = getMeasurementsMotionCompFD(f, frequency, repetitions, freqs, frames, params.alpha, params.samplingPrecision, params.windowType)
  if bg isa ExternalBackgroundCorrection
    u = patchbackground(bg, u, freqs; spectralLeakageCorrection = true, tfCorrection = false)
  elseif !(bg isa NoBackgroundCorrectionParameters)
    throw(ArgumentError("$(nameof(typeof(bg))) is not supported for measurements with periodic motion"))
  end
  periods = first.(unflattenOffsetFieldShift(ffPos(f)))
  return MPIMeasurement(u; patches = PatchGeometry(f, periods), frametime = frametime(f))
end
