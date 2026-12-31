# # Observe a Reconstruction with Callbacks
#
# A callback is a function that the solver calls during the iterations, for example to store
# intermediate images or to print the progress.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, penalties=[L2(0.1f0)]);

# ## Writing a callback
#
# A callback takes the solver, the number of the frame and the number of the iteration. It is passed
# with a `do` block. The callback is also called before the first iteration, with the number 0.
# `solversolution` gives the current image as a vector:

maxima = Float32[]
x = reconstruct("SinglePatch", measurement; params..., frames=1:10, numAverages=10, iterations=10) do solver, frame, iteration
  push!(maxima, maximum(real, solversolution(solver)))
end
maxima

# ## Storing the images of all iterations
#
# [`StoreSolutionPerFrameCallback`](@ref) stores a copy of every iteration. Its field `solutions`
# has a vector for each frame, which contains the images of the iterations:

store = StoreSolutionPerFrameCallback(ComplexF32)
x = reconstruct(store, "SinglePatch", measurement; params..., frames=1:20, numAverages=10, iterations=10)
length(store.solutions), length(store.solutions[1])

# The figure shows the first frame after 1, 3 and 10 iterations:

fig = Figure(size=(820, 280)) #hide
for (k, iteration) in enumerate((1, 3, 10)) #hide
  image = reshape(real.(store.solutions[1][iteration+1]), 44, 44) #hide
  ax = Axis(fig[1, k]; aspect=DataAspect(), title="iteration $iteration", xlabel="x (mm)", ylabel=k == 1 ? "y (mm)" : "") #hide
  heatmap!(ax, millimeters(x, 1), millimeters(x, 2), image; colorrange=(0, 1.1)) #hide
end #hide
Colorbar(fig[1, 4]; limits=(0, 1.1), label="relative concentration") #hide
save("callbacks.png", fig) #hide
nothing #hide
# ![Images after 1, 3 and 10 iterations](callbacks.png)

# ## Comparing with a reference
#
# [`CompareSolutionPerFrameCallback`](@ref) compares every iteration with a reference image, a matrix
# with a column per frame. The comparison is a function of the reference and the image. Here the
# reference is the final image of the reconstruction above, so the differences decrease to 0:

using LinearAlgebra
reference = reduce(hcat, [last(frame) for frame in store.solutions])
compare = CompareSolutionPerFrameCallback(reference, (ref, x) -> norm(x - ref) / norm(ref))
reconstruct(compare, "SinglePatch", measurement; params..., frames=1:20, numAverages=10, iterations=10)
round.(compare.results[1]; digits=3)

# ## Using several callbacks
#
# The parameter `callbacks` takes one callback or a vector of them, also in a plan:

plan = MPIRecoPlan("SinglePatch"; params..., callbacks=[store, compare]);

# A callback can read the state of the solver, but should not change it. The solution belongs to the
# solver and is overwritten in the next iteration, so store a copy of it.
