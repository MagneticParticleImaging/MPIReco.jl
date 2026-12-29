# # Use Penalties and Constraints
#
# Penalties favor images with certain properties, and constraints allow only certain images. Both
# are terms of [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl), whose names MPIReco
# exports.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10,
          weighting=WhiteningWeightingParameters(; whiteningMeas=sf));

# The reconstructions on this page weight the frequency components by their noise
# ([Weight the Frequency Components](@ref)).
#
# ## Choosing a penalty
#
# `penalties` is one penalty or a vector of them. The number is the weight `λ`:
#
# | penalty | favors |
# |:--------|:-------|
# | `L2(λ)` | images with small values (Tikhonov regularization) |
# | `L1(λ)` | images with few nonzero voxels |
# | `TV(λ; dims=(:x, :y))` | images with few jumps between neighboring voxels (total variation) |
#
# The dimensions of the images are `:x`, `:y`, `:z`, `:contrast` and `:time`.

images = map([("L2", L2(0.4f0)), ("L1", L1(0.05f0)), ("TV", TV(0.05f0; dims=(:x, :y)))]) do (name, penalties)
  (name, reconstruct("SinglePatch", measurement; params..., solver=FISTA, iterations=1000, penalties))
end
fig = images_figure(images; colorrange=:each) #hide
save("penalties.png", fig) #hide
nothing #hide
# ![Reconstructions with the penalties L2, L1 and total variation](penalties.png)

# The figure shows how the penalties change the image: with `L1`, few voxels have large values, and
# with `TV` the image consists of areas of equal value. Every image has a color scale of its own.
#
# Not every solver supports every penalty, see [Choose a Solver](@ref). `ADMM` supports several at
# once:

x = reconstruct("SinglePatch", measurement; params..., solver=ADMM, iterations=20,
                penalties=[TV(0.005f0; dims=(:x, :y)), L1(0.005f0)]);

# ## Choosing constraints
#
# The concentration of particles is real and not negative. By default, the images are constrained to
# such values. `enforcePositive=false` allows negative values. `enforcePositive=false` together with
# `enforceReal=false` allows complex values during the reconstruction, and the result is their real
# part. The example allows negative values:

constrained = reconstruct("SinglePatch", measurement; params..., iterations=30, solver=CGNR, penalties=L2(0.1f0))
negative = reconstruct("SinglePatch", measurement; params..., iterations=30, solver=CGNR, penalties=L2(0.1f0),
                       enforcePositive=false)
minimum(constrained), minimum(negative)

# Other constraints are given with [`CustomConstraintParameters`](@ref), for example an upper bound
# with `Projection(f)`, where `f` maps an image to the nearest allowed image:

bound = CustomConstraintParameters(; terms=[Projection(x -> clamp.(real.(x), 0, 0.5f0))])
x = reconstruct("SinglePatch", measurement; params..., iterations=10, penalties=L2(0.1f0), constraints=bound)
extrema(x)
