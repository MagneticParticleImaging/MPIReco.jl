export AbstractSolverParameters
"""
    AbstractSolverParameters <: AbstractMPIRecoParameters

Supertype of the parameters that solve for the images. A subtype implements

    MPIReco.solvertype(params) -> type of a solver spec
    (params)(algo, model::ImagingModel, measurement::MPIMeasurement, weights, background) -> Tomogram

for an algorithm or its type. The data of the [`MPIMeasurement`](@ref) is in the memory of the model, see
[`MPIReco.framematrix`](@ref). `weights` is a
vector with a value per row of the operator and `background` a [`BackgroundModel`](@ref), or `nothing`. The images have the
dimensions of [`imagedomain`](@ref).
"""
abstract type AbstractSolverParameters <: AbstractMPIRecoParameters end

"""
    MPIReco.solvertype(params::AbstractSolverParameters)

The type of the solver spec of `params`, such as `KaczmarzSpec`, for the steps whose results depend on the solver, such as
the layout of the system matrix, see [`MPIReco.lazytranspose`](@ref).
"""
function solvertype end

"""
    MPIReco.framematrix(model::ImagingModel, measurement::MPIMeasurement)

The data of `measurement` as a matrix with the rows and the element type of the operator of `model` and a column per frame.
"""
function framematrix(model::ImagingModel, measurement::MPIMeasurement)
  (; data) = measurement
  T = eltype(model.operator)
  if eltype(data) != T
    @warn "The operator has the element type $T, the measurement $(eltype(data)). The measurement is converted."
    data = map(T, data)
  end
  return reshape(data, size(model.operator, 1), :)
end

include("Regularization.jl")
include("LeastSquares.jl")
include("HandsFreeKaczmarz.jl")
include("HandsFree.jl")
