# # Single-Patch Reconstruction
#
# A single-patch measurement covers one field of view, whose size follows from the fields of the
# scanner. This tutorial reconstructs the measurement of [Getting Started](@ref) again and changes
# the parameters that affect the image most: the number of averages, the frequency components, the
# penalty and the number of iterations.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
nothing #hide

# ## Starting from a set of parameters
#
# The examples start from these parameters and change one at a time. Parameters can be collected in
# a named tuple:

params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:500, numAverages=500,
          iterations=3, penalties=L2(0.1f0))
x = reconstruct("SinglePatch", measurement; params...);

# The measurement was made with two drive fields, in the directions `x` and `y`. The scanner has a
# receive channel for each direction, so `recChannels=1:2` uses those of `x` and `y`. The components
# at low frequencies contain the signal that the drive field itself induces in the receiver.
# `minFreq=80e3` leaves out the components below 80 kHz.
#
# ## Averaging frames
#
# `frames` chooses the frames, and every `numAverages` of them are averaged. Averaging reduces the
# noise, but a moving object is blurred. The figure compares one frame with averages of 10 and 500
# frames:

images = map([1, 10, 500]) do n
  ("$n frame$(n == 1 ? "" : "s")", reconstruct("SinglePatch", measurement; params..., frames=1:n, numAverages=n))
end
fig = images_figure(images) #hide
save("single_patch_averages.png", fig) #hide
nothing #hide
# ![Reconstructions of the average of 1, 10 and 500 frames](single_patch_averages.png)

# In the image of one frame, noise surrounds the dots. The images of 10 and 500 frames look nearly
# the same.
#
# With `numAverages` smaller than the number of frames, the result is a time series. Its time axis
# is in seconds:

series = reconstruct("SinglePatch", measurement; params..., frames=1:100, numAverages=20)
using MPIReco.Tomograms: axis
size(series), axis(series, :time)

# ## Choosing frequency components
#
# `SNRThresh` selects the frequency components by their signal-to-noise ratio in the calibration. A
# high threshold leaves few components, and these contain little information about small structures.
# The figure shows three thresholds and the number of components they leave:

images = map([2, 5, 20]) do threshold
  algo = build(MPIRecoPlan("SinglePatch"; params..., SNRThresh=threshold))
  ("SNR ≥ $threshold, $(length(algo.frequencies)) components", reconstruct(algo, measurement))
end
fig = images_figure(images) #hide
save("single_patch_snr.png", fig) #hide
nothing #hide
# ![Reconstructions for three thresholds of the signal-to-noise ratio](single_patch_snr.png)

# With a threshold of 5 the dots run into each other, and with 20 they merge into one spot.
#
# ## Choosing the penalty
#
# The reconstruction looks for an image that fits the measurement, and the penalty `L2(λ)` favors
# images with small values ([Reconstruction as an Inverse Problem](@ref)). A large `λ` suppresses
# noise and blurs the image. With a small `λ`, the image follows the noise of the measurement. The
# figure shows three values after 20 iterations for the average of 10 frames, in which the noise is
# visible:

images = map([1.0f0, 0.1f0, 0.001f0]) do λ
  ("λ = $λ", reconstruct("SinglePatch", measurement; params..., frames=1:10, numAverages=10,
                         iterations=20, penalties=L2(λ)))
end
fig = images_figure(images; colorrange=:each) #hide
save("single_patch_penalty.png", fig) #hide
nothing #hide
# ![Reconstructions for three weights of the penalty](single_patch_penalty.png)

# With `λ = 1` the dots begin to merge, and with `λ = 0.001` single voxels around them have values.
# The weight is scaled by the mean squared norm of the columns of the system matrix, so that similar
# values work for different calibrations. Every image has a color scale of its own.
#
# ## Choosing the number of iterations
#
# The default solver `Kaczmarz` goes through all frequency components in every iteration. The figure
# compares the images after 1, 3 and 50 iterations for the average of 10 frames:

images = map([1, 3, 50]) do iterations
  ("$iterations iteration$(iterations == 1 ? "" : "s")", reconstruct("SinglePatch", measurement; params..., frames=1:10, numAverages=10, iterations))
end
fig = images_figure(images; colorrange=:each) #hide
save("single_patch_iterations.png", fig) #hide
nothing #hide
# ![Reconstructions after 1, 3 and 50 iterations](single_patch_iterations.png)

# The dots are visible after the first iteration. Weak artifacts around them disappear with more
# iterations, while the dots change little. With a smaller `λ`, more iterations also bring out the
# noise of the measurement, as in the right image of the previous figure.
#
# There is no reference image for a measured object, so the parameters are usually chosen by
# comparing images, best with a phantom of known shape.
#
# ## Reconstructing several measurements
#
# Reading the system matrix takes most of the time of a reconstruction. `build` creates an algorithm
# that contains the system matrix and can be applied to any number of measurements:

algo = build(MPIRecoPlan("SinglePatch"; params...))
x1 = reconstruct(algo, measurement)
x1 == x

# ## See also
#
# - [Configure a Reconstruction with Plans](@ref) and [Cache Intermediate Results](@ref) for
#   changing parameters without reading the files again
# - [Correct the Background](@ref) and [Weight the Frequency Components](@ref)
# - [Reconstruct Hands-Free](@ref), which chooses the penalty and the iterations from the data
