# # Periodic Motion
#
# A multi-patch measurement takes time, and an object that moves during the measurement is blurred.
# If the motion is periodic, like the heartbeat or breathing, the data can be sorted by the phase of
# the motion. The image of each phase then uses the data of many repetitions. This tutorial
# reconstructs a rotating phantom, measured with four patches in 3D.

using MPIReco
using MPIReco.Tomograms: axis
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Opening the measurement
#
# The measurement has 2 frames with 800 periods each. Within a frame, the focus field goes through
# the four patches. Each patch was calibrated at its position:

folder = joinpath(datadir, "measurements", "20211226_204336_Rotation")
measurement = MPIFile(joinpath(folder, "1.mdf"))
sf = MultiMPIFile([MPIFile(joinpath(datadir, "calibrations", "$k.mdf")) for k in 3:6])
params = (; sf, SNRThresh=10, minFreq=80e3, recChannels=1:3, iterations=1)
acqNumPeriodsPerFrame(measurement), acqNumPatches(measurement)

# ## Reconstructing while ignoring the motion
#
# The plan `"MultiPatch"` averages all periods of a patch. As the system matrices belong to the
# patches in the order of the files, we assign them explicitly
# ([Multi-Patch Reconstruction](@ref)):

x_static = reconstruct("MultiPatch", measurement; params..., frames=1:1, tfCorrection=false,
                       opParams=ExplicitMultiPatchParameter(; tfCorrection=false), ffPosSF=PatchFocusFieldPositions());

# ## Reconstructing the states of the motion
#
# The plan `"MultiPatchMotion"` finds the frequency of the motion in the spectrum of the signal over
# the periods. `choosePeak` is the index of the peak to use, and `higherHarmonic` is the multiple of
# the motion frequency at which this peak lies. Both depend on the object. `alpha` is the width of
# the time window around each state, in periods of the drive field, and `windowType` its shape:

x = reconstruct("MultiPatchMotion", measurement; params..., frames=1:2, choosePeak=4, higherHarmonic=4,
                alpha=1.2, windowType="Hann")
size(x)

# The last dimension of the image contains the states of one period of the motion. The figure shows
# maximum intensity projections along `z`, the largest value along every line in this direction. In
# the reconstruction that ignores the motion, the rotating parts of the phantom appear as rings. In
# the states they are separate objects, which move from state to state:

using MPIReco.Tomograms: ImageDomain, Tomogram, geometry #hide
function projection(x, frame) #hide
  mip = maximum(parent(x)[:, :, :, :, frame:frame]; dims=4) #hide
  Tomogram(mip, ImageDomain(geometry(x)[:, :, 1:1]; axes=merge(x.domain.axes, (; time=axis(x, :time)[1:1])))) #hide
end #hide
states = round.(Int, range(1, size(x, 5); length=6))[1:5] #hide
images = [("motion ignored", projection(x_static, 1)); [("state $k", projection(x, k)) for k in states]] #hide
fig = images_figure(images; rows=2, colorrange=:each) #hide
save("motion.png", fig) #hide
nothing #hide
# ![Maximum intensity projections of the reconstruction that ignores the motion and of five states of the motion](motion.png)

# ## Finding the parameters of the motion
#
# The frequency that the plan uses can be computed on its own, in Hz. The result has a row for each
# frame and a column for each patch. The values should be nearly the same and match the known motion,
# here a rotation:

frequency = MPIReco.getMotionFreq(sf, measurement, 4) / 4

# If the frequency is wrong, try other values of `choosePeak` and `higherHarmonic`. The parameters
# are described in [`PeriodicMotionPreProcessing`](@ref).
#
# ## See also
#
# - N. Gdaniec, M. Schlüter, M. Möddel, M. G. Kaul, K. M. Krishnan, A. Schlaefer, T. Knopp,
#   "Detection and Compensation of Periodic Motion in Magnetic Particle Imaging", IEEE Transactions
#   on Medical Imaging 36(7), 1511-1521, 2017.
