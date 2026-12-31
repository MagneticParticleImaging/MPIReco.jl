# # Multi-Patch Reconstruction
#
# The field of view of one measurement is limited by the amplitude of the drive field, usually to a
# few centimeters. Larger objects are measured in patches: additional fields, the focus fields, move
# the field of view to several positions. This tutorial reconstructs the four patches of a phantom
# with small dots, first one by one and then in a joint problem.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Opening the patches
#
# Each patch of this measurement is a file of its own. `MultiMPIFile` combines them into one
# measurement. A file with several focus field positions can be used directly.

folder = joinpath(datadir, "measurements", "20211226_203916_MultiPatch")
files = [MPIFile(joinpath(folder, "$k.mdf")) for k in 1:4]
measurement = MultiMPIFile(files)
nothing #hide

# The drive field covers 16 × 16 mm, and the patches are at ±8 mm in `x` and `y`. The positions are
# in meters, with a column per patch:

using MPIReco: ffPos
acqFov(files[1])[1:2], reduce(hcat, vec.(ffPos.(files)))

# ## Reconstructing the patches one by one
#
# We reconstruct every patch with the plan `"SinglePatch"` and a system matrix that was calibrated
# in the center of the scanner:

center = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
params = (; SNRThresh=5, minFreq=80e3, recChannels=1:2, iterations=3, penalties=[L2(0.1f0)], tfCorrection=false)
patches = [reconstruct("SinglePatch", file; sf=center, params...) for file in files]
fig = images_figure([("patch $k", patches[k]) for k in 1:4]) #hide
save("multi_patch_single.png", fig) #hide
nothing #hide
# ![Reconstructions of the four patches](multi_patch_single.png)

# Each image shows a part of the phantom in the coordinates of the calibration, so the images are
# shifted against each other. The particles outside the field of view of the drive field add signal
# too, which causes artifacts at the edges.
#
# ## Reconstructing all patches together
#
# The plan `"MultiPatch"` reconstructs one image from all patches. Each patch contributes equations
# for the voxels around it. A voxel that several patches see is determined by all of these patches.
# `sf` is a `MultiMPIFile` of one or more system matrices. With only the system matrix of the
# center, the plan shifts this matrix to every patch:

x_one = reconstruct("MultiPatch", measurement; sf=MultiMPIFile([center]), params...);

# The fields of a scanner are not perfectly homogeneous, so a system matrix of the center does not
# fit exactly at other positions. For this measurement, a system matrix was also measured with the
# focus field of each patch. The plan takes the nearest system matrix for each patch:

four = MultiMPIFile([MPIFile(joinpath(datadir, "calibrations", "$k.mdf")) for k in 8:11])
x_four = reconstruct("MultiPatch", measurement; sf=four, params...);

# The figure shows both images. They lie in the coordinates of the scanner. With four system
# matrices, the dots of the phantom are separated:

fig = images_figure([("one system matrix", x_one), ("four system matrices", x_four)]; #hide
                    size_per=330, limits=((-20, 20), (-20, 20))) #hide
save("multi_patch_joint.png", fig) #hide
nothing #hide
# ![Joint reconstructions with one and with four system matrices](multi_patch_joint.png)

# The grid of the image covers the positions of all system matrices. The system matrix of the center
# covers 40 × 40 mm and is shifted to the four patches, so the image is larger. For the four system
# matrices, the sample was moved to the same positions in the scanner and only the focus field
# differed, so the image covers only these positions:

using MPIReco.Tomograms: axiscoords, geometry, space
size(x_one), size(x_four), space(x_four)

# ## Assigning system matrices
#
# The step `opParams` controls how the system matrices are assigned. The default
# [`RegularMultiPatchOperatorParameter`](@ref) takes the nearest one with the same gradient of the
# selection field. With [`ExplicitMultiPatchParameter`](@ref), `mapping` gives the index of the
# system matrix of every patch:

x = reconstruct("MultiPatch", measurement; sf=four, params...,
                opParams=ExplicitMultiPatchParameter(; mapping=[1, 2, 3, 4], tfCorrection=false));

# The focus field positions are read from the files. If they are missing or inaccurate,
# `ffPos=CustomFocusFieldPositions(positions)` sets those of the patches, and `ffPosSF` those of the
# system matrices, as matrices with a column per position in meters.
#
# ## See also
#
# - [Imaging Operators](@ref) for the operator behind this plan, [`MultiPatchOperator`](@ref)
# - [Periodic Motion](@ref) for patches of a moving object
# - [Average and Group Periods](@ref) for reading several periods as a single patch
