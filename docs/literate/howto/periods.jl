# # Average and Group Periods
#
# A frame of a measurement consists of one or more periods, the repetitions of the drive field. This
# guide shows how a reconstruction reads frames with several periods.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# The example comes from a scanner for the human head, in which the selection field also moves. The
# 6500 periods of a frame belong to different positions of the field:

sf = MPIFile(joinpath(datadir, "calibrations", "1.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_203850_HeadScanner", "1.mdf"))
acqNumPeriodsPerFrame(measurement), acqNumFGFrames(measurement), calibSize(sf)

# ## Averaging neighboring periods
#
# `numPeriodAverages` replaces every group of this many neighboring periods by their mean. It applies
# to the measurement and to the system matrix, and the keyword sets both:

params = (; sf, frames=1:10, numAverages=10, numPeriodAverages=65, minFreq=30e3, iterations=20, penalties=[L2(0.01f0)])
algo = build(MPIRecoPlan("SinglePatch"; params...))
x_periods = reconstruct(algo, measurement)
length(algo.frequencies), size(algo.imaging.operator)

# The frame now has 6500 / 65 = 100 periods. MPIReco treats each period like a patch, so the system
# matrix has a row for every combination of frequency component and period. The number of periods
# must be a multiple of `numPeriodAverages`.
#
# ## Grouping periods
#
# With `numPeriodGrouping`, this many periods form one long period before the Fourier transform. The
# spectrum of the long period has more and narrower frequency components, in which the changes from
# period to period appear as sidebands. Here the 100 averaged periods become one:

algo = build(MPIRecoPlan("SinglePatch"; params..., numPeriodGrouping=100, SNRThresh=-1))
x_grouped = reconstruct(algo, measurement)
length(algo.frequencies), size(algo.imaging.operator)

# Each row now belongs to one component of the long period, so the filter can choose among them
# ([Select Frequency Components](@ref)). `numSidebandFreqs` keeps only the components that are at
# most this many components away from one of a single period.
#
# The figure shows the images of both variants. They are nearly the same:

fig = images_figure([("100 periods", x_periods), ("one grouped period", x_grouped)]) #hide
save("periods.png", fig) #hide
nothing #hide
# ![Reconstructions with separate and with grouped periods](periods.png)

# ## Reading patches
#
# In a multi-patch measurement, the periods belong to the positions of the focus field. The plan
# `"MultiPatch"` averages all periods at the same position ([Multi-Patch Reconstruction](@ref)). If
# the system matrix was measured with the same sequence of positions, as in the example above, the
# plan `"SinglePatch"` reconstructs the measurement directly.
