# # Select Frequency Components
#
# The signal of each receive channel is described by its frequency components. Only some of them
# contain a useful signal of the particles. The step `freqFilter` of a reconstruction selects them
# with the calibration. Only the selected rows of the system matrix are loaded.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, frames=1:500, numAverages=500, iterations=3, penalties=[L2(0.1f0)]);

# ## Using thresholds
#
# The default filter, [`SNRThresholdFrequencyFilterParameter`](@ref), keeps the components that meet
# all conditions. Its parameters can be set by name:
#
# | parameter | keeps |
# |:----------|:------|
# | `minFreq`, `maxFreq` | frequencies in this range, in Hz |
# | `recChannels` | these receive channels |
# | `SNRThresh` | components with at least this signal-to-noise ratio (SNR) in the calibration |
# | `maxMixingOrder` | components up to this mixing order |

x = reconstruct("SinglePatch", measurement; params..., minFreq=80e3, recChannels=1:2, SNRThresh=2);

# After `build`, the algorithm holds the selected components as `CartesianIndex(component, channel)`:

algo = build(MPIRecoPlan("SinglePatch"; params..., minFreq=80e3, recChannels=1:2, SNRThresh=2))
length(algo.frequencies), first(algo.frequencies)

# To try a threshold without reading the system matrix, use the function of MPIFiles.jl that the
# filter calls:

[length(filterFrequencies(sf; minFreq=80e3, recChannels=1:2, SNRThresh)) for SNRThresh in (2, 5, 20)]

# The figure shows the SNR of the calibration for both channels. The horizontal line is the
# threshold of 2, and the dashed line is at 80 kHz. The components above the threshold and to the
# right of the dashed line are used. An SNR below 0.01 is drawn at 0.01:

snr = calibSNR(sf)[:, :, 1]
f = rxFrequencies(sf) ./ 1e3
fig = Figure(size=(760, 320)) #hide
ax = Axis(fig[1, 1]; xlabel="frequency (kHz)", ylabel="SNR", yscale=log10) #hide
for (channel, name) in ((1, "x channel"), (2, "y channel")) #hide
  scatter!(ax, f, max.(snr[:, channel], 1e-2); markersize=5, label=name) #hide
end #hide
hlines!(ax, [2]; color=:black) #hide
vlines!(ax, [80]; color=:gray, linestyle=:dash) #hide
axislegend(ax) #hide
save("frequencies.png", fig) #hide
nothing #hide
# ![Signal-to-noise ratio of the frequency components of the calibration](frequencies.png)

# ## Selecting components directly
#
# [`DirectSelectionFrequencyFilterParameters`](@ref) takes a list of components. Integers select the
# same components in all receive channels. This filter does not have the parameters of the default
# filter, such as `SNRThresh`, so leave them out:

selection = [index for index in filterFrequencies(sf; minFreq=80e3, recChannels=1:2, SNRThresh=2) if isodd(index[1])]
x_direct = reconstruct("SinglePatch", measurement; params...,
                       freqFilter=DirectSelectionFrequencyFilterParameters(; freqIndices=selection));

# ## Combining filters
#
# [`CompositeFrequencyFilterParameters`](@ref) keeps the components that all of its filters keep:

filters = [SNRThresholdFrequencyFilterParameter(; minFreq=80e3, recChannels=1:2, SNRThresh=2),
           DirectSelectionFrequencyFilterParameters(; freqIndices=100:500)]
algo = build(MPIRecoPlan("SinglePatch"; params..., freqFilter=CompositeFrequencyFilterParameters(; filters)))
length(algo.frequencies)

# For other rules, write a filter of your own ([Add Parameters of Your Own](@ref)).
