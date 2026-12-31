"""
    MPIOperators

The operators of magnetic particle imaging (MPI), which map images to measurements, for files of MPIFiles.jl. The
system matrix of a calibration is a plain matrix, read and interpolated to a grid with [`getSF`](@ref), or a sparse
matrix of coefficients in the basis of a transform. [`MultiPatchOperator`](@ref) combines the system matrices of several
patches. [`AbstractMPIOperator`](@ref) describes the functions of an operator.
"""
module MPIOperators

using Adapt
using LinearAlgebra
using LinearOperatorCollection
using MPIFiles
using ProgressMeter
using RegularizedLeastSquares
using RegularizedLeastSquares.LinearOperators
using SparseArrays
using TomographicProblems: AbstractLinearSolverSpec, KaczmarzSpec
import Base: eltype, getindex, iterate, length, size
import LinearAlgebra: mul!
import MPIFiles: calibFov, calibSize, filterFrequencies
import RegularizedLeastSquares: dot_with_matrix_row, kaczmarz_update!

const shape = MPIFiles.shape

include("Files.jl")
include("MultiContrast.jl")
include("Operators.jl")
include("RowEnergy.jl")
include("Background.jl")
include("SystemMatrix/SystemMatrix.jl")
include("MultiPatch/MultiPatch.jl")
include("TemporalRegularization.jl")

end
