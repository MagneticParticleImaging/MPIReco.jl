# # Correct the Background
#
# A scanner measures a signal even without particles, the background. It comes from the drive field
# and from the electronics, and it changes slowly with time. This guide shows how to subtract it
# from the measurement and from the calibration, and how to estimate it with the image.

using MPIReco, Statistics
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# The example is a measurement whose signal is mostly background. A second file contains an empty
# measurement, made without a sample:

folder = joinpath(datadir, "measurements", "20211226_204133_Background")
measurement = MPIFile(joinpath(folder, "1.mdf"))
empty = MPIFile(joinpath(folder, "2.mdf"))
sf = MPIFile(joinpath(datadir, "calibrations", "2.mdf"))
nothing #hide

# The figure shows the spectrum of the `x` channel of both files. At many frequencies, the empty
# measurement has the same amplitude as the measurement, so the signal there is mostly background:

spectrum(file, frames) = vec(abs.(mean(getMeasurementsFD(file; frames, tfCorrection=false, bgCorrection=false)[:, 1, 1, :]; dims=2)))
f = rxFrequencies(measurement) ./ 1e3
fig = Figure(size=(760, 320)) #hide
ax = Axis(fig[1, 1]; xlabel="frequency (kHz)", ylabel="amplitude (a.u.)", yscale=log10, yticks=LogTicks(0:2:6)) #hide
lines!(ax, f[2:400], spectrum(measurement, 1:20)[2:400]; label="measurement") #hide
lines!(ax, f[2:400], spectrum(empty, 1:20)[2:400]; label="empty measurement") #hide
axislegend(ax) #hide
save("background_spectrum.png", fig) #hide
nothing #hide
# ![Spectra of the measurement and of the empty measurement](background_spectrum.png)

# ## Subtracting an empty measurement
#
# The step `measBGCorrection` corrects the measurement.
# [`SimpleExternalBackgroundCorrectionParameters`](@ref) subtracts the mean of the frames `bgFrames`
# of another file:

params = (; sf, SNRThresh=2, minFreq=30e3, recChannels=1:3, frames=1:20, numAverages=20, iterations=10,
          penalties=L2(0.1f0), tfCorrection=false)
correction = SimpleExternalBackgroundCorrectionParameters(; emptyMeas=empty, bgFrames=1:20)
x = reconstruct("SinglePatch", measurement; params...)
x_corrected = reconstruct("SinglePatch", measurement; params..., measBGCorrection=correction)
maximum(x), maximum(x_corrected)

# The figure shows both images, each with a color scale of its own. Without the correction, the
# background causes nonzero values in the whole field of view. With the correction, only a small
# area has nonzero values, and they are about 20 times smaller:

fig = images_figure([("uncorrected", x), ("corrected", x_corrected)]; colorrange=:each) #hide
save("background_images.png", fig) #hide
nothing #hide
# ![Images without and with subtraction of the background](background_images.png)

# If there are empty frames before and after the measurement in one file,
# [`LinearInterpolatedExternalBackgroundCorrectionParameters`](@ref) interpolates linearly in time
# between them.
#
# ## Using the background frames of the measurement
#
# Some measurements contain background frames themselves. `acqNumBGFrames` gives their number:

head = MPIFile(joinpath(datadir, "measurements", "20211226_203850_HeadScanner", "1.mdf"))
acqNumBGFrames(head), acqNumFGFrames(head)

# [`InternalBackgroundCorrectionParameters`](@ref) subtracts their mean. With `interpolateBG=true`,
# it interpolates between them in time:
#
# ```julia
# x = reconstruct("SinglePatch", head; params..., measBGCorrection=InternalBackgroundCorrectionParameters())
# ```
#
# By default, `frames` counts only the frames with the object. With `neglectBGFrames=false` it counts
# all frames of the file.
#
# ## Correcting the calibration
#
# A calibration contains background measurements between those of the sample. `calibBGCorrection=true`
# subtracts them from the system matrix. It is independent of the correction of the measurement:

x = reconstruct("SinglePatch", measurement; params..., measBGCorrection=correction, calibBGCorrection=true);

# ## Estimating the background with the image
#
# The plan `"SinglePatchBGEstimation"` estimates the image and the background together. The
# background is a combination of `dictSize` patterns, which are computed from background
# measurements. `loader` gives the sources of these measurements, as a vector of
# [`MeasurementBGDictLoader`](@ref) for measurements and [`SystemMatrixBGDictLoader`](@ref) for
# calibrations. `β` is the weight of a penalty on the background:

loader = AbstractBGDictLoader[MeasurementBGDictLoader(; file=empty, bgFrames=1:20), SystemMatrixBGDictLoader(; file=sf)]
x_joint = reconstruct("SinglePatchBGEstimation", measurement; params..., loader, dictSize=3, β=0.01f0)
size(x_joint)

# This reconstruction needs the solver `Kaczmarz` and a penalty `L2` with a positive weight, see
# [`BackgroundEstimationParameters`](@ref). A small `β` allows a strong background, which can also
# contain signal of the particles.
