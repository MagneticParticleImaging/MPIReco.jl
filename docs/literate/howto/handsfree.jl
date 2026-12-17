# # Reconstruct Hands-Free
#
# The best penalty and number of iterations depend on the noise of a measurement. The plan
# `"SinglePatchHandsFree"` chooses them for every frame with the signal-to-noise ratios (SNR) of the
# calibration.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2);

# ## Running the reconstruction
#
# No penalty and no number of iterations are given. The method is a variant of the Kaczmarz method.
# It starts with a strong `L2` penalty and reduces it from iteration to iteration. To decide when to
# stop, it follows the curve of the norm of the image against the residual, the part of the
# measurement that the image does not explain:

images = map([1, 10, 500]) do n
  ("$n frame$(n == 1 ? "" : "s")", reconstruct("SinglePatchHandsFree", measurement; params..., frames=1:n, numAverages=n))
end
fig = images_figure(images; colorrange=:each) #hide
save("handsfree.png", fig) #hide
nothing #hide
# ![Hands-free reconstructions of 1, 10 and 500 averaged frames](handsfree.png)

# The averages of 10 and 500 frames show the dots of the phantom. For the single frame, the image is
# mostly noise. The printed messages show that all three reconstructions stopped at the largest
# allowed number of iterations, 25. With [other parameters](@ref "Single-Patch Reconstruction"), the
# plan `"SinglePatch"` shows the dots in a single frame too.
#
# ## Adjusting the method
#
# `iterbounds` are the smallest and largest number of iterations, and `startλ` is the first weight of
# the penalty. For time series, `equalizeIters=true` and `flattenIters=true` smooth the numbers of
# iterations over the frames:

x = reconstruct("SinglePatchHandsFree", measurement; params..., frames=1:100, numAverages=10,
                iterbounds=(2, 15), equalizeIters=true)
size(x)

# All parameters are listed in [`HandsFreeSolverParameters`](@ref). The method needs a calibration
# file that stores its SNR and works for a single patch.
#
# ## See also
#
# - K. Scheffler, M. Boberg, T. Knopp, "Solving the MPI reconstruction problem with automatically
#   tuned regularization parameters", Physics in Medicine & Biology 69(4), 045024, 2024.
