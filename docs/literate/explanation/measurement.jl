# # What an MPI Scanner Measures
#
# Magnetic particle imaging (MPI) measures how magnetic nanoparticles react to changing magnetic
# fields. This page follows the signal from the fields to the frequency components that a
# reconstruction uses.

using MPIReco, Statistics
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
nothing #hide

# ## The fields
#
# The magnetization of the particles follows the magnetic field, but it saturates: in strong fields
# it hardly changes any more. MPI uses this with two fields.
#
# ### How particles respond to a drive field
#
# The magnetization curve describes how the magnetization `M` of the particles depends on the field
# `H`. For ideal particles it is the Langevin function. We compute it for magnetite particles with a
# diameter of 30 nm at 20 °C and give the field as a flux density in T:

langevin(ξ) = abs(ξ) < 1e-3 ? ξ / 3 : coth(ξ) - 1 / ξ
moment = 474e3 * pi / 6 * (30e-9)^3   # saturation magnetization times volume, in A m²
magnetization(H) = langevin(moment * H / (1.380649e-23 * 293))
nothing #hide

# A drive field with an amplitude of 14 mT and a frequency of 25 kHz magnetizes the particles. The
# receive coils measure the change of the magnetization, so the signal is its negative derivative:

f_drive, amplitude = 25e3, 14e-3
t = range(0, 3 / f_drive, 3001)
H = amplitude .* sin.(2pi * f_drive .* t)
M = magnetization.(H)
s = -diff(M) ./ step(t);

# The harmonics are the amplitudes of the signal at multiples of the drive frequency:

harmonics(s) = [2 * abs(mean(s .* cispi.(-2k * f_drive .* t[1:end-1]))) for k in 1:15]
fig = encoding_figure(H -> magnetization(1e-3H), 1e6t[1:end-1], 1e3H[1:end-1], M[1:end-1], s ./ maximum(abs, s), #hide
                      harmonics(s) ./ maximum(harmonics(s))) #hide
save("measurement_encoding.png", fig) #hide
nothing #hide
# ![Magnetization curve, drive field, magnetization, signal and spectrum](measurement_encoding.png)

# The field on the lower left moves along the magnetization curve above it, shown relative to the
# saturation. The dashed lines mark the largest values of the field. The blue curve is the slope of
# the magnetization, which is large only near zero. The particles saturate in every half period, so the magnetization is
# flattened and not a sine. It changes fast when the field passes zero, which gives the peaks of the
# signal. The spectrum therefore contains harmonics of the drive frequency, and not only the drive
# frequency itself. This separates the particles from the drive field, which the coils also receive.
#
# ### How the selection field encodes the position
#
# A constant field of 30 mT is now added to the same drive field. The signal and the spectrum are
# relative to the maxima of the previous figure:

M_offset = magnetization.(H .+ 30e-3)
s_offset = -diff(M_offset) ./ step(t)
fig = encoding_figure(H -> magnetization(1e-3H), 1e6t[1:end-1], 1e3H[1:end-1] .+ 30, M_offset[1:end-1], s_offset ./ maximum(abs, s), #hide
                      harmonics(s_offset) ./ maximum(harmonics(s)); fieldrange=(-30, 50)) #hide
save("measurement_offset.png", fig) #hide
nothing #hide
# ![The same with an additional constant field](measurement_offset.png)

# The particles stay saturated. Their magnetization hardly changes, and they give almost no signal.
# MPI uses this to distinguish positions.
#
# ### How the field-free point moves
#
# The **selection field** is zero at one point, the field-free point, and grows with the distance from
# it. Only near this point are the particles not saturated. The **drive fields** oscillate, one for
# each direction, and move the field-free point through the field of view. The particles it passes
# change their magnetization, and this induces a voltage in the receive coils.
#
# The measurement of this page has two drive fields with slightly different frequencies in Hz, and
# an amplitude of 14 mT (field strengths are stored in T):

dfBaseFrequency(measurement) ./ vec(dfDivider(measurement))[1:2], vec(dfStrength(measurement))[1:2]

# The field-free point moves along a Lissajous curve. Its position follows from the drive field and the
# gradient of the selection field, in T/m:

gradient = abs.([acqGradient(measurement)[k, k, 1, 1] for k in 1:2])
amplitude = vec(dfStrength(measurement))[1:2] ./ gradient
frequencies = dfBaseFrequency(measurement) ./ vec(dfDivider(measurement))[1:2]
t = range(0, dfCycle(measurement), 4000)
curve = [1e3 * amplitude[k] .* sin.(2pi * frequencies[k] .* t) for k in 1:2];

# The curve closes after one period, the cycle of the drive field, here 0.65 ms. The size of the
# region it covers is twice the amplitude divided by the gradient, 22.4 mm in both directions. The
# figure shows the first 0.15 ms of the curve in blue and the whole period in gray:

fig = Figure(size=(380, 360)) #hide
ax = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x (mm)", ylabel="y (mm)") #hide
lines!(ax, curve...; color=(:gray, 0.5), linewidth=0.8) #hide
lines!(ax, curve[1][t.<=0.15e-3], curve[2][t.<=0.15e-3]; linewidth=2) #hide
save("measurement_curve.png", fig) #hide
nothing #hide
# ![Path of the field-free point](measurement_curve.png)

# A larger region needs a stronger drive field, which is limited by its effects on patients and by the
# power of the scanner. **Focus fields** move the whole curve to other positions instead, the
# patches ([Multi-Patch Reconstruction](@ref)).
#
# ## The signal
#
# The receive coils measure the voltage over time. The drive fields induce a much larger voltage than
# the particles, so filters in the scanner remove their frequencies. The figure shows the signal of the
# `x` channel for the average of 500 frames. This file stores it in arbitrary units (a.u.):

signal = mean(getMeasurements(measurement; frames=1:500)[:, 1, 1, :]; dims=2)
time = 1e3 * dfCycle(measurement) .* (0:length(signal)-1) ./ length(signal)
fig = Figure(size=(720, 260)) #hide
ax = Axis(fig[1, 1]; xlabel="time (ms)", ylabel="voltage (a.u.)") #hide
lines!(ax, time, vec(signal); linewidth=0.8) #hide
save("measurement_signal.png", fig) #hide
nothing #hide
# ![Signal of the x channel over one period](measurement_signal.png)

# ## The frequency components
#
# The fields repeat in every period, and so does the signal. Its spectrum therefore contains only
# multiples of the repetition frequency. These are the frequency components. The magnetization is
# not proportional to the field, so the signal contains components at sums of multiples of the drive
# frequencies, `m f_x + n f_y`. The number `|m| + |n|` is the mixing order:

spectrum = abs.(mean(getMeasurementsFD(measurement; frames=1:500)[:, 1, 1, :]; dims=2))
f = rxFrequencies(measurement) ./ 1e3
fig = Figure(size=(720, 260)) #hide
ax = Axis(fig[1, 1]; xlabel="frequency (kHz)", ylabel="amplitude (a.u.)", yscale=log10, yticks=LogTicks(0:2:6)) #hide
lines!(ax, f[2:end], vec(spectrum)[2:end]; linewidth=0.8) #hide
vlines!(ax, [80]; color=:gray, linestyle=:dash) #hide
save("measurement_spectrum.png", fig) #hide
nothing #hide
# ![Spectrum of the x channel](measurement_spectrum.png)

# The amplitude falls with the frequency until only noise remains. Below the dashed line at 80 kHz,
# the components also contain remnants of the drive fields and their harmonics, which the filters
# did not remove. Reconstructions therefore use a selection of the components ([Select Frequency
# Components](@ref)).
#
# ## The background
#
# The scanner also measures a signal without particles, the background, which comes from the drive
# fields and the electronics and changes with time. To correct it, a file can contain background
# frames, or a separate empty measurement is made ([Correct the Background](@ref)).
#
# ## Frames, periods and averages
#
# The data of a file has the dimensions sample (or frequency component), receive channel, period and
# frame:

size(getMeasurementsFD(measurement; frames=1:10))

# A **period** is one cycle of the drive field. A **frame** has several periods if other fields change
# between them, for example the focus field. The scanner can also average several cycles before it
# stores them. [Average and Group Periods](@ref) describes how a reconstruction uses the periods.
#
# ## See also
#
# - J. Rahmer, J. Weizenecker, B. Gleich, J. Borgert, "Signal encoding in magnetic particle imaging:
#   properties of the system function", BMC Medical Imaging 9, 4, 2009.
# - B. Gleich, J. Weizenecker, "Tomographic imaging using the nonlinear response of magnetic
#   particles", Nature 435, 1214-1217, 2005.
# - T. Knopp, N. Gdaniec, M. Möddel, "Magnetic particle imaging: from proof of principle to
#   preclinical applications", Physics in Medicine & Biology 62(14), R124, 2017.
