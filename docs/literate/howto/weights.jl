# # Weight the Frequency Components
#
# The noise of the frequency components differs by orders of magnitude, and so does the norm of the
# rows of the system matrix. The step `weighting` multiplies the rows of the system matrix and the
# measurement with weights. Components with a large weight determine the image more strongly.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10, penalties=[L2(0.1f0)]);

# ## Choosing weights
#
# | weighting | weight of a row |
# |:----------|:----------------|
# | [`NoWeightingParameters`](@ref) | 1, the default |
# | [`ChannelWeightingParameters`](@ref) | a given weight for its receive channel |
# | [`WhiteningWeightingParameters`](@ref) | the inverse of the noise in the background frames of a file |
# | [`SystemMatrixWhiteningWeightingParameters`](@ref) | the inverse of the noise in the calibration |
# | [`RowNormWeightingParameters`](@ref) | the inverse norm of the row |
# | [`CustomWeightingParameters`](@ref) | given weights |
#
# The weights from the noise are scaled, so that the largest one is 1. The figure compares three of
# the weightings. Weights change how fast the solver converges, so the numbers of iterations differ:

images = [("no weights", reconstruct("SinglePatch", measurement; params..., iterations=3)),
          ("whitening", reconstruct("SinglePatch", measurement; params..., iterations=20,
                                    weighting=WhiteningWeightingParameters(; whiteningMeas=sf))),
          ("row norm", reconstruct("SinglePatch", measurement; params..., iterations=3,
                                   weighting=RowNormWeightingParameters()))]
fig = images_figure(images; colorrange=:each) #hide
save("weights.png", fig) #hide
nothing #hide
# ![Reconstructions without weights, with whitening and with row norm weights](weights.png)

# Whitening gives noisy components a small weight. The weak, smooth artifacts of the image without
# weights are gone, but a few isolated voxels have small nonzero values. Row norm weights give all
# rows the same norm, including rows that contain mostly noise. This image is noisier.
#
# ## Weighting the channels
#
# `channelWeights` has a value for each receive channel of the scanner:

x = reconstruct("SinglePatch", measurement; params..., iterations=3,
                weighting=ChannelWeightingParameters(; channelWeights=[1.0, 0.5, 0.0]));

# ## Combining weights
#
# [`CompositeWeightingParameters`](@ref) multiplies the weights of several steps:

weighting = CompositeWeightingParameters([WhiteningWeightingParameters(; whiteningMeas=sf),
                                          ChannelWeightingParameters(; channelWeights=[1.0, 0.5, 0.0])])
algo = build(MPIRecoPlan("SinglePatch"; params..., weighting))
x = reconstruct(algo, measurement)
length(algo.weights), extrema(algo.weights)

# The algorithm holds the weights, one per row of the operator. [Add Parameters of Your Own](@ref)
# shows how to write a new weighting.
