# # Add an Imaging Model
#
# The imaging model is the operator that maps an image to the measurement, together with the grid of
# the image. It is usually a measured system matrix, but it can also be a physical model or a
# compressed matrix. As an example, this guide approximates the system matrix by a product of two
# smaller matrices.

using MPIReco, LinearAlgebra
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; frames=1:10, numAverages=10, penalties=[L2(0.1f0)]);

# ## Writing the operator
#
# The operator represents `S = U * V'`, where `U` and `V` have few columns. It stores both factors and
# computes products with them. As a subtype of [`AbstractMPIOperator`](@ref), it is a matrix with the
# frequency components as rows and the voxels as columns:

struct LowRankMatrix{T,A<:AbstractMatrix{T}} <: AbstractMPIOperator{T}
  U::A
  V::A
end
Base.size(A::LowRankMatrix) = (size(A.U, 1), size(A.V, 1))
Base.getindex(A::LowRankMatrix, i::Int, j::Int) = sum(A.U[i, k] * conj(A.V[j, k]) for k in axes(A.U, 2))

# Solvers such as `CGNR` need the products with the operator and its adjoint. The scaling of the
# penalties needs the squared norm of the rows:

function LinearAlgebra.mul!(b::AbstractVector, A::LowRankMatrix, x::AbstractVector)
  mul!(b, A.U, A.V' * x)
end
function LinearAlgebra.mul!(x::AbstractVector, A::Adjoint{<:Any,<:LowRankMatrix}, b::AbstractVector)
  (; U, V) = parent(A)
  mul!(x, V, U' * b)
end
MPIReco.rownorm²(A::LowRankMatrix, k::Int64) = sum(abs2, A.V * conj(A.U[k, :]))

# The operator has no functions for single rows, so `Kaczmarz` cannot use it. [Imaging
# Operators](@ref) lists the functions and what they are needed for.
#
# ## Writing the parameters
#
# The parameters are a subtype of [`AbstractImagingModelParameters`](@ref). They contain the
# parameters of the full system matrix and the number of columns, `rank`:

@parameter struct LowRankParameters{D<:DenseSystemMatrixParameters} <: AbstractImagingModelParameters
  matrix::D
  rank::Int64 = 50
end

# Two methods are needed. `MPIReco.frequencies` returns the selected frequency components. The same
# components are loaded from the measurement. The parameters themselves build the
# [`ImagingModel`](@ref) from the operator and the grid. `solver` is the type of the solver spec, for models whose layout
# in memory depends on it. Here both start from the full system
# matrix, whose singular value decomposition (SVD) gives the factors:

MPIReco.frequencies(params::LowRankParameters, algoT) = MPIReco.frequencies(params.matrix, algoT)
MPIReco.calibration(params::LowRankParameters) = MPIReco.calibration(params.matrix)

function (params::LowRankParameters)(algoT::Type{<:AbstractMPIRecoAlgorithm}, frequencies, solver)
  full = params.matrix(algoT, frequencies, solver)
  F = svd(Matrix(full.operator))
  k = 1:params.rank
  S = LowRankMatrix(F.U[:, k] .* F.S[k]', F.V[:, k])
  return ImagingModel(S; grid=full.geometry, frequencies)
end

# `MPIReco.calibration` is optional. It gives the calibration file to steps that use its noise, such
# as the whitening ([Weight the Frequency Components](@ref)).
#
# ## Reconstructing with the model
#
# The new model replaces the step `model`. The operator is built once, with the algorithm:

matrix = DenseSystemMatrixParameters(; sf, freqFilter=SNRThresholdFrequencyFilterParameter(; minFreq=80e3, recChannels=1:2, SNRThresh=2))
x = reconstruct("SinglePatch", measurement; params..., solver="CGNR", iterations=20, model=matrix)
images = [("full matrix", x)]
for rank in (100, 20)
  model = LowRankParameters(; matrix, rank)
  push!(images, ("rank $rank", reconstruct("SinglePatch", measurement; params..., solver="CGNR", iterations=20, model)))
end

# The figure compares the images. The full matrix has 384 rows. With 100 columns in the factors, the
# image looks like that of the full matrix, and with 20 it is blurred:

fig = images_figure(images) #hide
save("own_model.png", fig) #hide
nothing #hide
# ![Images from the full matrix and from two approximations](own_model.png)

# ## Using the patch positions of the measurement
#
# A model may need the positions of the patches in the measurement, like
# [`MultiPatchParameters`](@ref). It then defines `MPIReco.needsmeasurement(params) = true` and takes
# them as another argument, a [`PatchGeometry`](@ref). Such a model is built when the measurement is
# reconstructed.
