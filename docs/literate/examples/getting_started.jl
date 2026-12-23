# # Getting Started
#
# This page reconstructs an image from a measurement of magnetic particle imaging (MPI). MPI
# measures the signal of magnetic nanoparticles, the tracer, and the image shows their
# concentration. The measurement shows a phantom with five dots filled with tracer, arranged like
# the five of a die.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Opening the files
#
# A reconstruction needs two files: the measurement and the calibration of the scanner. The
# calibration contains the system matrix, which describes the signal of a small sample of tracer at
# every position of the image ([System Matrices and Calibration](@ref)). `MPIFile` comes from
# [MPIFiles.jl](https://github.com/MagneticParticleImaging/MPIFiles.jl) and opens files in the
# Magnetic Particle Imaging Data Format (MDF) and in the format of Bruker scanners. In this
# documentation, `datadir` is a folder with
# [example files](http://media.tuhh.de/ibi/MPIReco/data.tar.gz):

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
nothing #hide

# The calibration covers 44 × 44 positions in a field of view of 44 × 44 mm. MPIFiles gives lengths
# in meters:

calibSize(sf), calibFov(sf)

# The measurement has 500 frames, each recorded in 0.65 ms:

acqNumFrames(measurement), dfCycle(measurement)

# ## Reconstructing the image
#
# `reconstruct` takes the name of a reconstruction plan, the measurement and the parameters. The
# plan `"SinglePatch"` reconstructs a measurement of one field of view:

x = reconstruct("SinglePatch", measurement; sf, frames=1:500, numAverages=500,
                minFreq=80e3, recChannels=1:2, SNRThresh=2,
                iterations=3, penalties=L2(0.1f0));

# The parameters choose
#
# - the calibration `sf`,
# - the frames, here the average of all 500,
# - the frequency components of the signal: those above 80 kHz of the first two receive channels,
#   whose signal-to-noise ratio (SNR) in the calibration is at least 2
#   ([Select Frequency Components](@ref)),
# - the solver: 3 iterations, with a penalty on large values that suppresses noise
#   ([Choose a Solver](@ref), [Use Penalties and Constraints](@ref)).
#
# ## Looking at the result
#
# The result is a `Tomogram` of [Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl),
# which stores the image together with its grid. Its dimensions are the contrast, the three
# directions in space and the time:

using MPIReco.Tomograms: axiscoords, dims, geometry
dims(x), size(x)

# This measurement has one contrast, one slice and, after averaging, one frame. `parent` gives the
# values as an array, and `axiscoords` the positions of the voxels in meters:

image = parent(x)[1, :, :, 1, 1]
size(image), extrema(axiscoords(geometry(x), 1))

# The figure shows the five dots. The values are relative to the tracer sample of the calibration.
# If the sample filled one voxel, a value of 1 is its concentration ([System Matrices and
# Calibration](@ref)). The dots have values of about 0.6 to 1:

fig = images_figure([("SinglePatch", x)]; size_per=350) #hide
save("getting_started.png", fig) #hide
nothing #hide
# ![Reconstruction of the phantom with five dots](getting_started.png)

# To plot an image with a plotting package, pass the positions and the values, for example
# `heatmap(axiscoords(geometry(x), 1), axiscoords(geometry(x), 2), image)` with Makie.jl. MPIReco
# exports names that plotting packages use too, such as `Axis`. If both packages are loaded, qualify
# the name, for example as `CairoMakie.Axis`.
#
# ## Next steps
#
# - [Single-Patch Reconstruction](@ref) shows how the parameters change this image.
# - [Multi-Patch Reconstruction](@ref) and [Multi-Contrast Reconstruction](@ref) reconstruct larger
#   fields of view and several tracers.
# - [Configure a Reconstruction with Plans](@ref) describes the plans and their parameters.
# - [What an MPI Scanner Measures](@ref) explains the signal.
