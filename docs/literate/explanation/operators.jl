# # Imaging Operators
#
# An imaging operator maps an image to a measurement. The simplest one is the system matrix itself,
# but an operator can also compute its products without storing all entries. This page describes the
# operators of MPIReco and what an operator needs to work with a solver.

using MPIReco, LinearAlgebra
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# [Load System Matrices as Operators](@ref) shows how to use them in scripts.
#
# ## Matrices
#
# The plan `"SinglePatch"` uses the system matrix as a dense matrix. Its rows are the frequency
# components, and its columns are the voxels, for several contrasts one block after the other.

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
algo = build(MPIRecoPlan("SinglePatch"; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2))
size(algo.imaging.operator), typeof(algo.imaging.operator)

# The matrix is a `transpose`, because `Kaczmarz` reads it by rows. Julia stores matrices by columns,
# so the rows are read fast if they are the columns of the matrix in memory. For the other solvers,
# the plans prepare the layout that suits them.
#
# The plan `"SinglePatchSparse"` uses a sparse matrix. It contains the coefficients of the rows in a
# basis such as the Fourier basis ([Compressed System Matrices](@ref)). The solver computes the
# coefficients of the image, and the basis turns them into the image.
#
# ## The multi-patch operator
#
# In a multi-patch measurement, every patch sees a part of the image. The joint matrix has a block of
# rows for each patch, and a block is zero outside the voxels of its patch. Often several patches
# also share a system matrix. The [`MultiPatchOperator`](@ref) uses this: it stores each system
# matrix once, and for each patch the voxels it sees. It depends on the positions of the patches in
# the measurement, so a reconstruction builds it in each run. Here we run the two steps of the
# reconstruction that lead to it, the preprocessing and the model:

folder = joinpath(datadir, "measurements", "20211226_203916_MultiPatch")
measurement = MultiMPIFile([MPIFile(joinpath(folder, "$k.mdf")) for k in 1:4])
center = MultiMPIFile([MPIFile(joinpath(datadir, "calibrations", "12.mdf"))])
algo = build(MPIRecoPlan("MultiPatch"; sf=center, SNRThresh=5, minFreq=80e3, recChannels=1:2, tfCorrection=false, roundPatches=true))
op = algo.model(algo, algo.pre(algo, measurement)).operator
size(op), length(op.S), size(op.S[1])

# Four patches share one system matrix here. The figure marks the nonzero entries of the joint matrix,
# for every 5th row and column. The blocks of rows are the patches:

rows, cols = 1:5:size(op, 1), 1:5:size(op, 2)
pattern = [op[r, c] != 0 for r in rows, c in cols]
fig = Figure(size=(640, 330)) #hide
ax = Axis(fig[1, 1]; xlabel="voxel", ylabel="row", yreversed=true) #hide
heatmap!(ax, cols, rows, permutedims(pattern); colormap=[:white, :steelblue]) #hide
save("operators_multipatch.png", fig) #hide
nothing #hide
# ![Nonzero entries of the multi-patch operator](operators_multipatch.png)

# If a patch and its system matrix are not a whole number of voxels apart, the matrix is
# interpolated, and the operator stores a matrix for that patch. With `roundPatches=true`, as above,
# the patches are moved to the nearest voxel instead ([`RegularMultiPatchOperatorParameter`](@ref)).
#
# ## What the solvers need
#
# An operator is defined by the functions it supports, not by its type. Which ones are needed
# depends on the solver:
#
# - Solvers such as `CGNR`, `FISTA` and `ADMM` use **products** of the operator and its adjoint with
#   vectors, `mul!(u, S, c)` and `mul!(c, S', u)`.
# - `Kaczmarz` uses **single rows**: the product of a row with the image, `dot_with_matrix_row`, the
#   addition of a row to the image, `kaczmarz_update!`, and the squared norm of a row, `rownorm²`.
#
# Many operators have fast products but no fast access to rows, for example those that use a Fourier
# transform. They cannot be used with `Kaczmarz`. [`hasrowaccess`](@ref) tells whether an operator
# has these functions:

using MPIReco.LinearOperatorCollection
S = op.S[1]
F = FFTOp(ComplexF32; shape=(8, 8))
hasrowaccess(S, zeros(ComplexF32, size(S, 2))), hasrowaccess(F, zeros(ComplexF32, 64))

# [`AbstractMPIOperator`](@ref) lists all functions, including those for GPUs and caches. It is the
# supertype of the operators of MPIReco, but operators of other packages do not have to be subtypes.
# [Add an Imaging Model](@ref) implements an operator and uses it in a plan.
#
# ## Combining operators
#
# The operators of
# [LinearOperatorCollection.jl](https://github.com/JuliaImageRecon/LinearOperatorCollection.jl)
# combine others lazily. Weights, for example, are a diagonal operator `WeightingOp(w)`, and
# `ProdOp(WeightingOp(w), S)` is the product with the system matrix. Solvers on the normal equations
# use `normalOperator`, which computes the product with `S' * S`. For a weighted matrix, it multiplies
# the squared weights in between and needs no second copy of the matrix:

w = rand(Float32, size(S, 1))
c = rand(ComplexF32, size(S, 2))
N = normalOperator(ProdOp(WeightingOp(w), S))
N * c ≈ S' * (w .^ 2 .* (S * c))

# ## On the GPU
#
# With a GPU array type as `arrayType`, the operator is moved to the device with `adapt` of
# [Adapt.jl](https://github.com/JuliaGPU/Adapt.jl). Dense matrices become GPU arrays. The multi-patch
# operator has kernels written with
# [KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl)
# ([Run a Reconstruction on the GPU](@ref)).
