# # Simulate a Measurement
#
# A simulated measurement has a known true image, so a reconstruction can be compared with it. An
# operator computes the measurement of an image, which is called a forward projection. This guide
# simulates a measurement of a single patch and one of several patches.

using MPIReco, LinearAlgebra, Random
using MPIReco.Tomograms: Tomogram
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Creating the image
#
# We load a system matrix with its grid ([Load System Matrices as Operators](@ref)). The image is
# computed from the positions of the voxels in meters. It has a ring with the value 1 and a disk with
# the value 0.5 inside of it. The values are relative to the delta sample of the calibration
# ([System Matrices and Calibration](@ref)):

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
frequencies = filterFrequencies(sf; minFreq=80e3, recChannels=1:2, SNRThresh=2)
S, grid = getSF(sf, frequencies, nothing, Kaczmarz)

function ring_and_disk(x, y)
  r = hypot(x, y)
  return 0.005 < r < 0.008 ? 1.0f0 : r < 0.002 ? 0.5f0 : 0.0f0
end
c = [ring_and_disk(x, y) for (x, y, z) in grid];

# ## Computing the measurement
#
# The product with the operator gives the frequency components. We add complex noise with a standard
# deviation of 0.1 % of the largest component:

add_noise(u, level; seed=1) = u .+ level * maximum(abs, u) .* randn(Xoshiro(seed), eltype(u), size(u))
u = add_noise(S * c, 1.0f-3)
size(u)

# The measured noise differs between the components and can be estimated from the background frames
# of a file ([Weight the Frequency Components](@ref)). Here it is the same for all of them.
#
# ## Reconstructing the image
#
# The plan `"LowLevel"` reconstructs from arrays ([Reconstruct from Arrays](@ref)):

x = reconstruct("LowLevel", u; S, grid, iterations=20, penalties=[L2(0.01f0)])
x_true = Tomogram(reshape(c, 1, shape(grid)..., 1), x.domain)
norm(parent(x) - parent(x_true)) / norm(parent(x_true))

# The figure shows the true image and the reconstruction. The printed value is their relative
# difference:

fig = images_figure([("true", x_true), ("reconstruction", x)]) #hide
save("simulation.png", fig) #hide
nothing #hide
# ![True image and its reconstruction from simulated data](simulation.png)

# The simulation and the reconstruction use the same system matrix, so the errors of a calibration are
# missing. To include them, simulate with one calibration and reconstruct with another one of the same
# tracer and sequence, or simulate on a finer grid.
#
# ## Simulating several patches
#
# With a [`MultiPatchOperator`](@ref), one product gives the measurements of all patches. The image is
# defined on the grid of the operator, which covers all of them:

center = MultiMPIFile([MPIFile(joinpath(datadir, "calibrations", "12.mdf"))])
frequencies_patches = filterFrequencies(center; minFreq=80e3, recChannels=1:2, SNRThresh=5)
positions = [-0.008 -0.008 0.008 0.008
             -0.008 0.008 -0.008 0.008
             0.0 0.0 0.0 0.0]
gradient = repeat(acqGradient(center[1])[:, :, 1, 1], 1, 1, 4)
S_patches = MultiPatchOperator(center, frequencies_patches; FFPos=positions, FFPosSF=zeros(3, 1), gradient,
                               bgCorrection=false, tfCorrection=false, roundPatches=true)

dots = [(-0.012, -0.010), (-0.004, 0.004), (0.004, -0.004), (0.012, 0.010)]
c_patches = [any(((a, b),) -> hypot(x - a, y - b) < 0.0025, dots) ? 1.0f0 : 0.0f0 for (x, y, z) in S_patches.grid]
u_patches = add_noise(S_patches * c_patches, 1.0f-3)
size(u_patches)

# `reshape(u_patches, :, 4)` gives a matrix with a column per patch. The reconstruction uses the
# operator like a matrix:

x_patches = reconstruct("LowLevel", u_patches; S=S_patches, grid=S_patches.grid, iterations=20, penalties=[L2(0.01f0)])
x_patches_true = Tomogram(reshape(c_patches, 1, shape(S_patches.grid)..., 1), x_patches.domain) #hide
fig = images_figure([("true", x_patches_true), ("reconstruction", x_patches)]) #hide
save("simulation_patches.png", fig) #hide
nothing #hide
# ![True image of four dots and its reconstruction from four simulated patches](simulation_patches.png)

# The four dots lie in different patches, and the joint reconstruction shows all of them.
#
# [Multi-Contrast Reconstruction](@ref) simulates a measurement of two tracers in the same way.
