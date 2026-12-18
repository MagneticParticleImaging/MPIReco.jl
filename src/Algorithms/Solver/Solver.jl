export AbstractSolverParameters
"""
    AbstractSolverParameters{SL <: AbstractLinearSolver} <: AbstractMPIRecoParameters

Supertype of the parameters that solve for the images with a solver type `SL` of RegularizedLeastSquares.jl. A subtype
implements

    (params)(algo, model::ImagingModel, measurement::MPIMeasurement, weights, background) -> Tomogram

for an algorithm or its type. The data of the [`MPIMeasurement`](@ref) is in the memory of the model. `weights` is a
vector with a value per row of the operator and `background` a [`BackgroundModel`](@ref), or `nothing`. The images have the
dimensions of [`imagedomain`](@ref).
"""
abstract type AbstractSolverParameters{SL<:AbstractLinearSolver} <: AbstractMPIRecoParameters end
solvertype(::AbstractSolverParameters{SL}) where SL = SL

include("Regularization.jl")
include("LeastSquares.jl")
include("HandsFreeKaczmarz.jl")
include("HandsFree.jl")
