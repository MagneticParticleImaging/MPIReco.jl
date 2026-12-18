export AbstractConstraintParameters
"""
    AbstractConstraintParameters <: AbstractMPIRecoParameters

Supertype of the parameters for the constraints of a reconstruction. A subtype implements

    (params)(algoT, model::ImagingModel) -> constraints

for an algorithm type `algoT <: AbstractMPIRecoAlgorithm`, and gives a vector of constraints of Tomograph.jl.
"""
abstract type AbstractConstraintParameters <: AbstractMPIRecoParameters end

export ConstraintParameters
"""
    ConstraintParameters(; enforceReal = true, enforcePositive = true)

Real and nonnegative values. `enforcePositive` includes `enforceReal`.
"""
@parameter struct ConstraintParameters <: AbstractConstraintParameters
  enforceReal::Bool = true
  enforcePositive::Bool = true
end
(params::ConstraintParameters)(::Type{<:AbstractMPIRecoAlgorithm}, model) =
  params.enforcePositive ? [PositiveProjection()] : params.enforceReal ? [RealProjection()] : []

export CustomConstraintParameters
"""
    CustomConstraintParameters(; terms = [])

The constraints `terms` of Tomograph.jl, such as `PositiveProjection()` or `Projection(f)`.
"""
@parameter struct CustomConstraintParameters{C <: AbstractVector} <: AbstractConstraintParameters
  terms::C = []
end
(params::CustomConstraintParameters)(::Type{<:AbstractMPIRecoAlgorithm}, model) = params.terms

# one penalty or several
const Penalties = Union{AbstractVector, AbstractPenalty, Transformed, OnPart, AbstractRegularization}

export RegularizationParameters
"""
    RegularizationParameters(; penalties = [], constraints = ConstraintParameters())

The penalties and constraints of a reconstruction. `penalties` is a penalty of Tomograph.jl, such as `L2(0.1f0)`, or a vector
of them. The images have the dimensions x, y, z, contrast and time, for penalties along dimensions such as
`TV(0.1f0; dims = (:x, :y))`. `constraints` are [`AbstractConstraintParameters`](@ref).
"""
@parameter struct RegularizationParameters{P <: Penalties, C <: AbstractConstraintParameters} <: AbstractMPIRecoParameters
  penalties::P = []
  constraints::C = ConstraintParameters()
end
penalties(params::RegularizationParameters) = params.penalties isa AbstractVector ? params.penalties : [params.penalties]
