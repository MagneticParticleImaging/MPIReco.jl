# # Compressed System Matrices
#
# System matrices can be very large: a 3D calibration with many frequency components takes many
# gigabytes. The rows of a system matrix are smooth patterns, and a transform such as the Fourier
# transform or the discrete cosine transform (DCT) represents them with few large coefficients. The
# plan `"SinglePatchSparse"` stores only the largest coefficients in a sparse matrix. This tutorial
# compares images from compressed system matrices with the image from the full matrix.

using MPIReco, LinearAlgebra
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
using Logging #hide
Logging.disable_logging(Logging.Info) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:500, numAverages=500,
          iterations=3, penalties=[L2(0.1f0)])
x = reconstruct("SinglePatch", measurement; params...);

# ## Compressing the system matrix
#
# `sparseTrafo` is the transform, and `redFactor` the fraction of coefficients that every row keeps:

x_fft = reconstruct("SinglePatchSparse", measurement; params..., sparseTrafo="FFT", redFactor=0.1);

# With `thresh`, every row instead keeps the coefficients larger than the fraction `thresh` of its
# largest coefficient. If `thresh` is positive, `redFactor` is ignored.
#
# ## Comparing memory and images
#
# A sparse matrix also stores the position of every coefficient. The table compares the memory of
# the matrices and the relative difference of the images, `norm(x_sparse - x) / norm(x)`:

dense = build(MPIRecoPlan("SinglePatch"; params...))
images = Any[("full matrix", x)]
println(rpad("full", 16), Base.format_bytes(Base.summarysize(dense.imaging.operator)))
for trafo in ("FFT", "DCT-IV"), redFactor in (0.1, 0.01)
  algo = build(MPIRecoPlan("SinglePatchSparse"; params..., sparseTrafo=trafo, redFactor))
  x_sparse = reconstruct(algo, measurement)
  push!(images, ("$trafo, $redFactor", x_sparse))
  println(rpad("$trafo, $redFactor", 16), rpad(Base.format_bytes(Base.summarysize(algo.imaging.operator)), 14),
          round(norm(parent(x_sparse) - parent(x)) / norm(parent(x)); digits=3))
end

# The figure shows the images. With 10 % of the coefficients they look like that of the full matrix,
# with 1 % there are visible artifacts:

fig = images_figure(images; rows=2) #hide
save("compression.png", fig) #hide
nothing #hide
# ![Images from the full and from compressed system matrices](compression.png)

# ## Restricting the field of view
#
# Calibrations usually cover more than the region that the drive field reaches. `useDFFoV=true`
# interpolates the system matrix to this region, which is 22.4 × 22.4 mm here:

x_fov = reconstruct("SinglePatchSparse", measurement; params..., sparseTrafo="DCT-IV", redFactor=0.1, useDFFoV=true)
size(x_fov)

# The figure shows the image of this region, with voxels of nearly the same size as before:

fig = images_figure([("drive field region", x_fov)]; size_per=300) #hide
save("compression_fov.png", fig) #hide
nothing #hide
# ![Image of the region of the drive field](compression_fov.png)

Logging.disable_logging(Logging.BelowMinLevel) #hide
nothing #hide

# ## See also
#
# - [`SparseSystemMatrixParameters`](@ref) for all parameters
# - T. Knopp, A. Weber, "Local System Matrix Compression for Efficient Reconstruction in Magnetic
#   Particle Imaging", Advances in Mathematical Physics 2015, 472818, 2015.
