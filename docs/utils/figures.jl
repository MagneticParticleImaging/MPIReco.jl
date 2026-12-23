# The test data and the image figures shared by the documentation pages (included with #hide).

using CairoMakie, LazyArtifacts
using CairoMakie: Axis   # ImageUtils exports another `Axis`
import MPIReco.Tomograms

# the folder with the files of the examples
const datadir = artifact"data"

millimeters(x, d) = 1000 .* Tomograms.axiscoords(Tomograms.geometry(x), d)

# a slice of a reconstruction with the dimensions contrast, x, y, z and time
slice(x; contrast=1, z=1, frame=1) = Array(parent(x))[contrast, :, :, z, frame]

# Slices of reconstructions side by side at their positions in mm, in one color scale with its colorbar, or with a
# colorbar each for `colorrange = :each`. `images` are (title, Tomogram) or (title, Tomogram, options of `slice`).
function images_figure(images; colorrange=:shared, rows=1, size_per=250, label="relative concentration", limits=nothing)
  cols = cld(length(images), rows)
  slices = [slice(x; (isempty(options) ? (;) : only(options))...) for (_, x, options...) in images]
  each = colorrange === :each
  range = colorrange isa Tuple ? colorrange : (min(0, minimum(minimum, slices)), maximum(maximum, slices))
  fig = Figure(size=((size_per + (each ? 80 : 0)) * cols + (each ? 0 : 90), (size_per + 40) * rows))
  for (i, (title, x)) in enumerate(images)
    row, col = fldmod1(i, cols)
    position = each ? fig[row, 2col-1] : fig[row, col]
    ax = Axis(position; aspect=DataAspect(), title, xlabel=row == rows ? "x (mm)" : "", ylabel=col == 1 ? "y (mm)" : "")
    isnothing(limits) || limits!(ax, limits...)
    hm = heatmap!(ax, millimeters(x, 1), millimeters(x, 2), slices[i]; colormap=:viridis,
                  colorrange=each ? (min(0, minimum(slices[i])), maximum(slices[i])) : range)
    each && Colorbar(fig[row, 2col], hm; label=col == cols ? label : "")
  end
  each || Colorbar(fig[1:rows, cols+1]; colormap=:viridis, limits=range, label)
  return fig
end

# The encoding of the signal: magnetization curve `M(H)` with the fields `H` (mT) below it, and the magnetization, the signal
# and the spectrum that follow. `t` is in microseconds, `harmonics` are the amplitudes of the harmonics 1, 2, ...
function encoding_figure(M, t, H, magnetization, signal, harmonics; fieldrange=(-30, 30), signalrange=(-1.1, 1.1))
  fig = Figure(size=(860, 480))
  blue, red, green = Makie.wong_colors()[1], Makie.wong_colors()[6], Makie.wong_colors()[3]
  ax = Axis(fig[1, 1]; title="magnetization curve", limits=(fieldrange, (-1.1, 1.1)))
  fields = range(fieldrange...; length=400)
  slope = diff(M.(fields))
  lines!(ax, fields[1:end-1], slope ./ maximum(slope); color=(blue, 0.5), linewidth=1.5, label="dM/dH")
  lines!(ax, fields, M.(fields); color=:black, linewidth=2, label="M")
  axislegend(ax; position=:rb, labelsize=11, padding=4)
  band = extrema(H)
  vlines!(ax, collect(band); color=red, linestyle=:dash)
  hidexdecorations!(ax; grid=false)
  ax = Axis(fig[2, 1]; xlabel="field H (mT)", ylabel="time (μs)", yreversed=true, limits=(fieldrange, nothing), title="field H(t)")
  lines!(ax, H, t; color=red, linewidth=2)
  vlines!(ax, collect(band); color=red, linestyle=:dash)
  ax = Axis(fig[1, 2]; xlabel="time (μs)", title="magnetization M(t)", limits=(nothing, (-1.1, 1.1)))
  hlines!(ax, collect(M.(band)); color=(:black, 0.5), linestyle=:dash)
  lines!(ax, t, magnetization; color=green, linewidth=2)
  ax = Axis(fig[1, 3]; xlabel="time (μs)", ylabel="relative to the maximum", title="signal s(t)", limits=(nothing, signalrange))
  lines!(ax, t, signal; color=blue, linewidth=2)
  ax = Axis(fig[2, 2:3]; xlabel="harmonic of the drive frequency", ylabel="relative amplitude", title="spectrum", xticks=1:2:length(harmonics),
            limits=(nothing, (0, 1.1)))
  stem!(ax, 1:length(harmonics), harmonics; color=blue, stemcolor=blue)
  return fig
end
