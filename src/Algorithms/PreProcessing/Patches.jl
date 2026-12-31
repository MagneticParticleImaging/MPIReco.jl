export PatchPreProcessingParameters
"""
    PatchPreProcessingParameters(; pre = CommonPreProcessingParameters())

Loads a multi-patch measurement with the parameters `pre`, and takes the mean of all periods at the same focus field
position. The result has a value per patch, for a [`MultiPatchParameters`](@ref) model.
"""
@parameter struct PatchPreProcessingParameters{T <: AbstractMPIBackgroundCorrectionParameters, P <: CommonPreProcessingParameters{T}} <: AbstractMPIPreProcessingParameters{T}
  pre::P = CommonPreProcessingParameters()
end

@cached :shared function (params::PatchPreProcessingParameters)(algoT::Type{<:AbstractMPIRecoAlgorithm}, f::MPIFile,
                                                                freqs = nothing)
  (; pre) = params
  bg = pre.measBGCorrection
  @debug "Loading the multi-patch measurement" file = filepath(f) pre.frames pre.numAverages
  # An external background is subtracted from the patches
  fgpre = bg isa ExternalBackgroundCorrection ?
    fromKwargs(CommonPreProcessingParameters; toKwargs(pre; flatten = DataType[])...,
               measBGCorrection = NoBackgroundCorrectionParameters()) : pre
  u = loadmeasurement(fgpre, algoT, f, freqs)
  periods = unflattenOffsetFieldShift(ffPos(f))
  upatch = similar(u, size(u, 1), length(periods), size(u, 3))
  for k in eachindex(periods)
    upatch[:, k, :] = mean(u[:, periods[k], :], dims = 2)
  end
  if bg isa ExternalBackgroundCorrection
    upatch = patchbackground(bg, upatch, freqs; loadingkwargs(pre, f)...)
  end
  return MPIMeasurement(upatch; patches = PatchGeometry(f, first.(periods)), frametime = frametime(f, pre.numAverages))
end

# the patches that are measured in the given periods
PatchGeometry(f::MPIFile, periods) = PatchGeometry(ffPos(f)[:, periods], acqGradient(f)[:, :, 1, periods])

"""
    MPIReco.patchbackground(bg::ExternalBackgroundCorrection, u, freqs; kwargs...)

The multi-patch measurement `u`, with a value per patch, without the background of `bg`: the mean of the periods of
each patch of the background measurement. `kwargs` are the keywords of `getMeasurementsFD`.
"""
function patchbackground(bg::SimpleExternalBackgroundCorrectionParameters, u, freqs; kwargs...)
  empty = getMeasurementsFD(bg.emptyMeas, false; kwargs..., bgCorrection = false, frames = bg.bgFrames, frequencies = freqs)
  numperiods = acqNumPeriodsPerPatch(bg.emptyMeas)
  numpatches = acqNumPatches(bg.emptyMeas)
  if numpatches < size(u, 2)
    throw(ArgumentError("the background measurement has $numpatches patches, the measurement $(size(u, 2))"))
  end
  background = [mean(view(empty, k, (1:numperiods) .+ (i - 1) * numperiods, :)) for k in axes(u, 1), i in axes(u, 2)]
  return u .- background
end
patchbackground(bg::ExternalBackgroundCorrection, u, freqs; kwargs...) =
  throw(ArgumentError("$(nameof(typeof(bg))) is not supported for multi-patch measurements"))
