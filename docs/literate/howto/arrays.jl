# # Reconstruct from Arrays
#
# The plan `"LowLevel"` reconstructs from a matrix and an array, without files. It suits simulated
# data, operators of other packages and data that was processed in a script.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Passing a matrix
#
# `S` is the system matrix with a row per frequency component and a column per voxel. The measurement
# is an array whose last dimension is the frame:

S = randn(ComplexF32, 400, 10 * 10)
c = rand(Float32, 100, 3)
u = reshape(S * c, 400, 1, 3)
x = reconstruct("LowLevel", u; S, iterations=50, penalties=[L2(0.0f0)])
size(x), maximum(abs, x - c) < 1e-2

# Without a grid, the result is a matrix with a column per frame. With one, it is a `Tomogram`. The
# grid has its shape, its field of view and its center in meters:

grid = RegularGridPositions([10, 10, 1], [0.02, 0.02, 0.001], [0.0, 0.0, 0.0])
x = reconstruct("LowLevel", u; S, grid, iterations=50, penalties=[L2(0.0f0)])
size(x)

# The solver and its options, the penalties, the constraints and the weights
# ([`CustomWeightingParameters`](@ref)) are set as in the other plans. The default solver `Kaczmarz`
# reads the matrix by rows. This is faster if each row is contiguous in memory. Julia stores
# matrices by columns, so pass a large matrix as `S=transpose(collect(transpose(S)))`.
#
# ## Loading data from files
#
# The functions with which the plans load their data can also be called directly. `getSF` loads a
# system matrix and its grid, in the memory layout that suits the given solver, and
# `getMeasurementsFD` the same components of a measurement:

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
frequencies = filterFrequencies(sf; minFreq=80e3, recChannels=1:2, SNRThresh=2)
S, grid = getSF(sf, frequencies, nothing, Kaczmarz)
u = getMeasurementsFD(measurement; frequencies, frames=1:10, numAverages=10)
x = reconstruct("LowLevel", u; S, grid, iterations=3, penalties=[L2(0.1f0)]);

# This is the image that `"SinglePatch"` gives with the same parameters:

x_plan = reconstruct("SinglePatch", measurement; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2,
                     frames=1:10, numAverages=10, iterations=3, penalties=[L2(0.1f0)])
parent(x) ≈ parent(x_plan)

# [Load System Matrices as Operators](@ref) describes the other types of operators.
#
# ## Using an operator
#
# `S` can also be an operator that computes its products without storing a matrix. For example, the
# matrix can be multiplied with weights lazily:

using MPIReco.LinearOperatorCollection
weights = rand(Float32, length(frequencies))
WS = ProdOp(WeightingOp(weights), S)
x = reconstruct("LowLevel", weights .* vec(u); S=WS, grid, iterations=20, penalties=[L2(0.1f0)], solver="CGNR")
size(x)

# [Imaging Operators](@ref) lists the functions that an operator needs.
#
# ## Calling a file plan with an array
#
# The other single-patch plans also take an array in place of a file, with the dimensions frequency
# component, patch and frame, as the preprocessing gives it. The components must be those that the
# algorithm selected, `algo.frequencies`.
