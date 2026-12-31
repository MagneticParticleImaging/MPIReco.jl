# # Multi-Contrast Reconstruction
#
# Different tracers give different signals, and the signal of a tracer also depends on its
# surroundings, for example on the temperature or the viscosity. If a system matrix was measured for
# each tracer or state, one measurement can be separated into one image per tracer or state. These
# images are called contrasts. This tutorial simulates a measurement of two tracers, so that the
# result can be compared with the true images.

using MPIReco, Random
using MPIReco.Tomograms: Tomogram, axiscoords, geometry
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Combining two calibrations
#
# The calibrations of the tracers Resovist and Perimag were made with the same sequence of fields.
# [`MultiContrastFile`](@ref) combines them. The second one was measured on 15 × 15 positions and is
# interpolated to the 30 × 30 positions of the first:

resovist = MPIFile(joinpath(datadir, "calibrations", "14.mdf"))
perimag = MPIFile(joinpath(datadir, "calibrations", "2.mdf"))
sf = MultiContrastFile([resovist, perimag])
calibSize(resovist), calibSize(perimag)

# We build the algorithm of the plan `"SinglePatch"` with this file. The system matrix has a block
# of columns for each tracer, and its rows are the frequency components that the filter selects in
# both calibrations:

params = (; SNRThresh=5, minFreq=80e3, recChannels=1:2, tfCorrection=false, iterations=50, penalties=[L2(0.01f0)])
algo = build(MPIRecoPlan("SinglePatch"; sf, params...))
size(algo.imaging.operator)

# ## Simulating a measurement
#
# The object has two disks with Resovist and one with Perimag, all with the concentration of the
# calibration. The system matrix gives the measurement, to which we add noise with a standard
# deviation of 1 % of the largest value in the real and the imaginary part:

disk(x, y) = [(a - x)^2 + (b - y)^2 <= 2.6^2 ? 1.0f0 : 0.0f0 for a in -14.5:14.5, b in -14.5:14.5]
truth = zeros(Float32, 30, 30, 1, 2)
truth[:, :, 1, 1] = disk(-5, 3) + disk(4, 5)   # Resovist
truth[:, :, 1, 2] = disk(4, -4)                # Perimag

u = algo.imaging.operator * ComplexF32.(vec(truth))
u .+= 0.01f0 * maximum(abs, u) .* complex.(randn(Xoshiro(1), Float32, length(u)), randn(Xoshiro(2), Float32, length(u)));

# ## Separating the tracers
#
# An algorithm also reconstructs an array of frequency components, with the dimensions component,
# patch and frame:

x = reconstruct(algo, reshape(u, :, 1, 1))
size(x)

# The first dimension of the image is the contrast, in the order of the files. The figure shows the
# true and the reconstructed images of both tracers. The disks appear in the image of their tracer,
# and each image also contains a weaker trace of the other tracer and scattered small values:

x_true = Tomogram(permutedims(reshape(truth, 30, 30, 1, 2, 1), (4, 1, 2, 3, 5)), x.domain) #hide
fig = images_figure([("Resovist, true", x_true, (; contrast=1)), ("Perimag, true", x_true, (; contrast=2)), #hide
                     ("Resovist", x, (; contrast=1)), ("Perimag", x, (; contrast=2))]; rows=2) #hide
save("multi_contrast.png", fig) #hide
nothing #hide
# ![True and reconstructed images of two tracers](multi_contrast.png)

# The crosstalk is the mean value in the disks of the other tracer, whose true value is 0. It is about
# 0.15 here, where the concentration of the tracers is 1:

using Statistics
crosstalk(c, other) = mean(parent(x)[c, :, :, 1, 1][truth[:, :, 1, other].>0])
crosstalk(1, 2), crosstalk(2, 1)

# If only the system matrix of Resovist is used, the signal of Perimag is explained by Resovist, and
# all disks appear in one image:

single = build(MPIRecoPlan("SinglePatch"; sf=resovist, tfCorrection=false, iterations=50, penalties=[L2(0.01f0)],
                           freqFilter=DirectSelectionFrequencyFilterParameters(; freqIndices=algo.frequencies)))
x_single = reconstruct(single, reshape(u, :, 1, 1))
fig = images_figure([("only Resovist", x_single)]; size_per=300) #hide
save("multi_contrast_single.png", fig) #hide
nothing #hide
# ![Reconstruction with the system matrix of Resovist only](multi_contrast_single.png)

# ## Reconstructing measured data
#
# For measured data, pass the `MultiContrastFile` as `sf`:
#
# ```julia
# x = reconstruct("SinglePatch", measurement; sf=MultiContrastFile([resovist, perimag]), params...)
# ```
#
# The calibrations must have been measured with the sequence of the measurement.
