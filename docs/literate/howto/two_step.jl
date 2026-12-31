# # Reconstruct in Two Steps
#
# If an object contains high and low concentrations, one set of parameters may not suit both: a
# strong penalty blurs the high concentrations, and a weak one gives a noisy image of the low
# concentrations. The plan `"SinglePatchTwoStep"` reconstructs the high concentrations first,
# subtracts their signal from the measurement, and reconstructs the rest with other parameters.

using MPIReco, Random
using MPIReco.Tomograms: Tomogram
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Simulating a measurement
#
# The example simulates a disk with the concentration 1 and one with 0.05. The measurement is computed
# with the system matrix of a calibration, and noise with a standard deviation of 0.05 % of the
# largest value is added to the real and the imaginary part:

sf = MPIFile(joinpath(datadir, "calibrations", "14.mdf"))
params = (; sf, SNRThresh=2, minFreq=80e3, recChannels=1:2, tfCorrection=false)
disk(x, y) = [(a - x)^2 + (b - y)^2 <= 2.6^2 ? 1.0f0 : 0.0f0 for a in -14.5:14.5, b in -14.5:14.5]
truth = disk(-6, 0) + 0.05f0 * disk(5, 0)

S = build(MPIRecoPlan("SinglePatch"; params...)).imaging.operator
u = S * ComplexF32.(vec(truth))
u .+= 5.0f-4 * maximum(abs, u) .* complex.(randn(Xoshiro(1), Float32, length(u)), randn(Xoshiro(2), Float32, length(u)))
u = reshape(u, :, 1, 1);   # frequency component, patch and frame

# ## Setting the parameters of both reconstructions
#
# The iterations and the penalties are settings of each step, `high` and `low`. The other settings are those of
# both:

x = reconstruct("SinglePatchTwoStep", u; params..., threshold=0.2, highIterations=100, highPenalties=[L2(0.001f0)],
                lowIterations=20, lowPenalties=[L2(0.01f0)]);

# Other parameters can be set in one of the steps with the plan, such as `plan.low.pre.numAverages` of
# `plan = MPIRecoPlan("SinglePatchTwoStep")`.
#
# The voxels with at least `threshold` times the largest value of the first image are kept as high
# concentrations. The result is the sum of these and of the second image.
#
# ## Comparing with single reconstructions
#
# The figure shows the true image, a single reconstruction with each set of parameters and the
# two-step reconstruction. The color scale ends at 0.1 to show the low concentration, so all larger
# values, such as those of the left disk, have the same color:

x_high = reconstruct("SinglePatch", u; params..., iterations=100, penalties=[L2(0.001f0)])
x_low = reconstruct("SinglePatch", u; params..., iterations=20, penalties=[L2(0.01f0)])
x_true = Tomogram(reshape(truth, 1, 30, 30, 1, 1), x.domain) #hide
fig = images_figure([("true", x_true), ("parameters of high", x_high), ("parameters of low", x_low), ("two steps", x)]; #hide
                    rows=2, colorrange=(0, 0.1)) #hide
save("two_step.png", fig) #hide
nothing #hide
# ![True image, two single reconstructions and the two-step reconstruction](two_step.png)

# With the parameters of `high`, the right disk is noisy. With those of `low`, it is more even, but
# the left disk is larger than in the true image. The two-step reconstruction has a left disk of
# about the true size and a right disk similar to that of `low`.
#
# The relative errors `norm(x - truth) / norm(truth)` of the disk with the low concentration are:

using LinearAlgebra
region = 18:27, 11:20   # voxels around the right disk
relative_error(x) = norm(parent(x)[1, region..., 1, 1] - truth[region...]) / norm(truth[region...])
(; high=relative_error(x_high), low=relative_error(x_low), two_steps=relative_error(x))
