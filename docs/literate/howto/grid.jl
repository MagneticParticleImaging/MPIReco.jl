# # Choose the Image Grid
#
# The image is reconstructed on the grid of the calibration, because each voxel stands for a column
# of the system matrix. The system matrix can also be interpolated to another grid. This guide shows
# how, and how to place an image in the scanner.

using MPIReco
using MPIReco.Tomograms: axiscoords, geometry, space, transform_between
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10,
          iterations=3, penalties=[L2(0.1f0)])
x = reconstruct("SinglePatch", measurement; params...);

# ## Changing the number of voxels
#
# The step `gridding` is a [`SystemMatrixGriddingParameter`](@ref), which the plan fills with the
# values of the calibration. `gridsize`, `fov` and `center` change it. Lengths are in meters, like
# in the files. This grid has voxels of 2 mm in place of 1 mm:

x_coarse = reconstruct("SinglePatch", measurement; params..., gridsize=[22, 22, 1]);

# ## Changing the field of view
#
# Here the field of view is reduced to 24 × 24 mm with voxels of 0.5 mm. The interpolation gives a
# smoother image, but no more information than the calibration contains. Particles outside the
# field of view cannot be represented and cause artifacts, so the grid should contain the whole
# object:

x_fine = reconstruct("SinglePatch", measurement; params..., gridsize=[48, 48, 1], fov=[0.024, 0.024, 0.001]);

# The figure shows the three grids, each image with a color scale of its own. A value is the amount
# of tracer in a voxel relative to the sample of the calibration ([System Matrices and
# Calibration](@ref)), so it grows with the size of the voxels. With voxels of 2 mm, the dots are
# hardly separated:

fig = images_figure([("calibration", x), ("voxels of 2 mm", x_coarse), ("24 × 24 mm, 0.5 mm", x_fine)]; colorrange=:each) #hide
save("grid.png", fig) #hide
nothing #hide
# ![Reconstructions on three grids](grid.png)

# If the field of view is larger than that of the calibration, the system matrix is extrapolated.
#
# ## Placing an image in the scanner
#
# The positions of a single-patch image are those of the calibration. Its space, the coordinate
# system of the image, is therefore that of the calibration, which is identified by the UUID of the
# file:

space(x)

# The measurement may have used a focus field or another gradient, and then the image lies elsewhere
# in the scanner. `transform_between` gives the transform between the two, if both files store the
# fields:

using MPIReco: MPIScanner
transform_between(space(x), MPIScanner(), sf, measurement)

# Here it is the identity: the measurement lies at the position of the calibration.
#
# Multi-patch images lie in the space `MPIScanner()` already
# ([Multi-Patch Reconstruction](@ref)).
