# # Add Parameters of Your Own
#
# The steps of a reconstruction are parameters with abstract supertypes, and a new subtype can be
# used in every plan that has such a step. As examples, this guide implements a weighting and a
# frequency filter.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10, penalties=[L2(0.1f0)]);

# ## Writing a weighting
#
# The example weights every frequency component with a power of its signal-to-noise ratio in the
# calibration. A weighting is a subtype of [`AbstractWeightingParameters`](@ref). `@parameter` of
# AbstractImageReconstruction.jl declares the parameters with their defaults and defines a keyword
# constructor:

@parameter struct SNRWeightingParameters <: AbstractWeightingParameters
  exponent::Float64 = 0.5
end

# The step itself is a method of the parameters. It receives the type of the algorithm, the
# frequency components, the operator and the calibration file, and returns a weight for each row of
# the operator:

function (params::SNRWeightingParameters)(::Type{<:AbstractMPIRecoAlgorithm}, frequencies, operator, sf)
  snr = calibSNR(sf)[:, :, 1][frequencies]
  return (snr ./ maximum(snr)) .^ params.exponent
end

# ## Using the weighting in a plan
#
# The weighting replaces the step `weighting`, and its parameters can be set by name:

x = reconstruct("SinglePatch", measurement; params..., iterations=20, weighting=SNRWeightingParameters(; exponent=0.25))
fig = images_figure([("SNR weighting", x)]; size_per=300) #hide
save("own_parameters.png", fig) #hide
nothing #hide
# ![Reconstruction with the new weighting](own_parameters.png)

# The image shows the five dots of the phantom, with weak artifacts only.
#
# The steps get the type of the algorithm, so a method for one algorithm type can behave
# differently from the others. They do not see the algorithm itself. Their results therefore depend
# only on the parameters and the inputs, and can be stored in a cache
# ([Cache Intermediate Results](@ref)).
#
# ## Writing a frequency filter
#
# A frequency filter is a subtype of `AbstractFrequencyFilterParameter`. It receives the calibration
# file and returns the components. This one leaves out the components near the multiples of a
# frequency with interference:

@parameter struct InterferenceFilterParameters <: AbstractFrequencyFilterParameter
  frequency::Float64
  width::Float64
end

function (params::InterferenceFilterParameters)(::Type{<:AbstractMPIRecoAlgorithm}, file::MPIFile)
  f = rxFrequencies(file)
  disturbed(k) = abs(rem(f[k], params.frequency, RoundNearest)) < params.width
  return [CartesianIndex(k, c) for c in 1:rxNumChannels(file) for k in eachindex(f) if !disturbed(k)]
end

# It is combined with the default filter:

filters = [SNRThresholdFrequencyFilterParameter(; minFreq=80e3, recChannels=1:2, SNRThresh=2),
           InterferenceFilterParameters(; frequency=100e3, width=2e3)]
algo = build(MPIRecoPlan("SinglePatch"; sf, freqFilter=CompositeFrequencyFilterParameters(; filters)))
length(algo.frequencies)

# ## Replacing other steps
#
# Every step can be replaced in this way. The supertypes describe the method to implement:
#
# | step | supertype |
# |:-----|:----------|
# | the whole preprocessing (`pre`) | [`AbstractMPIPreProcessingParameters`](@ref) |
# | the background correction (`measBGCorrection`) | [`ExternalBackgroundCorrection`](@ref) |
# | the frequency components (`freqFilter`) | [`AbstractFrequencyFilterParameter`](@ref) |
# | the imaging model (`model`) | [`AbstractImagingModelParameters`](@ref), see [Add an Imaging Model](@ref) |
# | the weights (`weighting`) | [`AbstractWeightingParameters`](@ref) |
# | the background model (`bgEstimation`) | [`AbstractBackgroundEstimationParameters`](@ref) |
# | the solver (`reco`) | [`AbstractSolverParameters`](@ref) |
# | the penalties (`penalties`) | [`AbstractPenaltyParameters`](@ref) |
# | the constraints (`constraints`) | [`AbstractConstraintParameters`](@ref) |
#
# Running the steps in a different order requires a new algorithm, see
# [Add a Reconstruction Algorithm](@ref). To use the new types in stored plans, see
# [Provide Plans in a Package](@ref).
