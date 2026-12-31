export CustomSystemMatrixParameters
"""
    CustomSystemMatrixParameters(; S, op = nothing, grid = nothing, space = nothing, freqs = nothing)

The operator `S`, such as a system matrix, as it is. For `Kaczmarz`, a matrix is fastest as the transpose of a matrix with
the frequencies as its columns. `op` is the basis of the image in which `S` is given. `grid` and `space` are those of
[`ImagingModel`](@ref), without a grid the reconstruction gives a matrix with a column per frame. `freqs` are the frequency
components of the rows, for measurements that are loaded from a file.
"""
@parameter struct CustomSystemMatrixParameters{A, B, G, SP, F} <: AbstractImagingModelParameters
  "System matrix, or another operator with a row per value of a frame and a column per voxel."
  S::A
  "Basis in which the operator is given."
  op::B = nothing
  "Grid of the image. Without it, the result is a matrix with a column per frame."
  grid::G = nothing
  "Space of the grid, such as `MPIScanner()`."
  space::SP = nothing
  "Frequency components of the rows, to load a measurement from a file."
  freqs::F = nothing
end
frequencies(params::CustomSystemMatrixParameters, algoT) = params.freqs
(params::CustomSystemMatrixParameters)(::Type{<:AbstractMPIRecoAlgorithm}, freqs, solver::Type{<:AbstractLinearSolverSpec}) =
  ImagingModel(params.S; params.grid, params.space, basis = params.op, frequencies = freqs)
