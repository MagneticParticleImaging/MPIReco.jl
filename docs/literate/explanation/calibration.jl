# # System Matrices and Calibration
#
# The signal of particles is proportional to their concentration, and the signals of particles at
# different positions add up. A measurement is therefore described by a matrix. This page explains
# the system matrix, how it is measured and what follows for the images.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
nothing #hide

# ## Rows and columns
#
# The entry `S[k, n]` of the system matrix is the frequency component `k` of the signal of particles
# in the voxel `n`. A **column** is the signal of one voxel. A **row** shows how sensitive a component
# is to each position, which can be drawn as an image.
#
# The shape of these patterns depends on how the particles magnetize and on the path of the fields, so
# it is hard to compute accurately. The system matrix is usually measured.
#
# ## Measuring a system matrix
#
# In a calibration, a small sample of tracer, the delta sample, is moved to the positions of a grid,
# and its signal is measured at each of them. The signal at one position is a column of the system
# matrix. Between the positions, the sample is moved out of the scanner for background measurements.
# This calibration has 44 × 44 positions and 23 background frames:

calibSize(sf), acqNumFGFrames(sf), acqNumBGFrames(sf)

# [`getSF`](@ref) reads the rows of selected frequency components with their grid. In this form, the
# rows are the columns of the array in memory:

using MPIReco.ImageUtils: complexColoring
using MPIReco: calibSNR
snr = calibSNR(sf)[:, 1:2, 1]
order = mixingFactors(sf)[:, 4]
components = [CartesianIndex(argmax(ifelse.((order .== k) .& (rxFrequencies(sf) .> 80e3), snr[:, 1], 0)), 1) for k in (6, 9, 15, 20)]
S, grid = getSF(sf, components)
size(S), shape(grid)

# The entries are complex. `complexColoring` of
# [ImageUtils.jl](https://github.com/tknopp/ImageUtils.jl) shows them in one image: the color is the
# phase and the brightness the amplitude. The figure shows four rows of the `x` channel, each
# relative to its largest amplitude. The patterns are waves, and they
# get finer with the mixing order. Components of a high order are needed for small details, but
# their signal-to-noise ratio (SNR) is usually smaller, here 6 and 3 for the orders 15 and 20:

fig = Figure(size=(1000, 290)) #hide
for (k, component) in enumerate(components) #hide
  row = reshape(S[:, k], 44, 44) #hide
  title = "order $(order[component[1]]), SNR $(round(Int, snr[component]))" #hide
  ax = Axis(fig[1, k]; aspect=DataAspect(), title, xlabel="x (mm)", ylabel=k == 1 ? "y (mm)" : "") #hide
  image!(ax, (-22, 22), (-22, 22), RGBf.(complexColoring(row)); interpolate=false) #hide
end #hide
legend = [a * cis(p) for a in range(0, 1, 100), p in range(-pi, pi, 200)] #hide
ax = Axis(fig[1, 5]; xlabel="amplitude", ylabel="phase", width=45, xticks=[0, 1], yticks=([-pi, 0, pi], ["-π", "0", "π"]), yaxisposition=:right) #hide
image!(ax, (0, 1), (-pi, pi), RGBf.(complexColoring(legend)); interpolate=false) #hide
save("calibration_rows.png", fig) #hide
nothing #hide
# ![Four rows of the system matrix](calibration_rows.png)

# The patterns are weaker outside the region that the drive field reaches, ±11.2 mm, and nearly zero
# at the edge of the image. Particles there give little signal and cannot be located well.
#
# ## The signal-to-noise ratio
#
# The background measurements also tell how noisy each component is. The calibration file stores the
# ratio of the signal of the sample to this noise, the SNR. It is used to select the components
# ([Select Frequency Components](@ref)) and to weight them
# ([Weight the Frequency Components](@ref)).
#
# ## What follows for the images
#
# - **The voxels are the calibration positions.** The image lies on the grid of the calibration and in
#   its coordinates ([Choose the Image Grid](@ref)).
# - **The values are relative.** A value is the amount of tracer in a voxel relative to the amount in
#   the delta sample. If the sample filled one voxel of the image, this is also the concentration
#   relative to that of the sample. Otherwise, the values have to be multiplied by the ratio of the
#   volumes of sample and voxel to get this concentration.
# - **The tracer and the fields must match.** A system matrix describes one tracer and one sequence of
#   fields. A measurement with another tracer, drive field or gradient needs another calibration. Patches
#   are an exception: a system matrix can be shifted to other positions of the focus field
#   ([Multi-Patch Reconstruction](@ref)).
#
# Different tracers in one object can be separated, if each of them was calibrated
# ([Multi-Contrast Reconstruction](@ref)).
#
# ## The transfer function
#
# The receive path changes the amplitude and phase of every frequency component. If the files store this
# transfer function, MPIReco corrects the system matrix and the measurement, so that both can come
# from different receivers. `tfCorrection=false` turns the correction off, for example if only one of
# the files has a transfer function.
