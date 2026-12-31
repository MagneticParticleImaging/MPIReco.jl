export AbstractPenaltyParameters, AbstractConstraintParameters
"""
    AbstractPenaltyParameters <: AbstractMPIRecoParameters

Supertype of penalties that are built for an imaging model, instead of the list in [`RegularizationParameters`](@ref),
such as a penalty that depends on the grid of the image. A subtype implements

    (params)(algoT, model::ImagingModel) -> penalties

for an algorithm type `algoT <: AbstractMPIRecoAlgorithm`, and returns a list of penalties of TomographicProblems.jl.
"""
abstract type AbstractPenaltyParameters <: AbstractMPIRecoParameters end

"""
    AbstractConstraintParameters <: AbstractMPIRecoParameters

Supertype of constraints that are built for an imaging model, like [`AbstractPenaltyParameters`](@ref) with the same
method.
"""
abstract type AbstractConstraintParameters <: AbstractMPIRecoParameters end

export ConstraintParameters
"""
    ConstraintParameters(; enforceReal = true, enforcePositive = true)

The usual constraints of an image: real values, and with `enforcePositive`, which includes `enforceReal`, values that are not
negative.
"""
@parameter struct ConstraintParameters <: AbstractConstraintParameters
  "Particle concentrations are real numbers. Positive values are always real."
  enforceReal::Bool = true
  "Particle concentrations are never negative. Sets negative values to zero."
  enforcePositive::Bool = true
end
(params::ConstraintParameters)(::Type{<:AbstractMPIRecoAlgorithm}, model::ImagingModel) =
  params.enforcePositive ? [PositiveProjection()] : params.enforceReal ? [RealProjection()] : AbstractConstraint[]

export RegularizationParameters
"""
    RegularizationParameters(; penalties = AbstractPenalty[], constraints = ConstraintParameters())

The penalties and constraints of a reconstruction. `penalties` is a list of terms of TomographicProblems.jl such as
`L2(λ)`, `L1(λ)` or `TV(λ)`, or an [`AbstractPenaltyParameters`](@ref) that builds the list for the model. The images have
the dimensions x, y, z, contrast and time, for penalties along dimensions such as `TV(λ; dims = (:x, :y))`. `constraints`
are the [`ConstraintParameters`](@ref), other [`AbstractConstraintParameters`](@ref), or a list such as `[Projection(f)]`.

```julia
RegularizationParameters(penalties = [L2(0.1f0)], constraints = ConstraintParameters(enforcePositive = false))
```
"""
@parameter struct RegularizationParameters{P <: Union{Vector{<:PenaltyTerm}, AbstractPenaltyParameters},
                                           C <: Union{Vector{<:ConstraintTerm}, AbstractConstraintParameters}} <:
                  AbstractMPIRecoParameters
  "Knowledge about the image, such as `[L2(0.1)]` for small values. Larger numbers give a smoother image with less noise."
  penalties::P = AbstractPenalty[]
  "What the image must satisfy."
  constraints::C = ConstraintParameters()
end

# The terms of a list, or those that parameters build for the model
regularizers(terms::Vector, algoT, model) = terms
regularizers(params, algoT, model) = params(algoT, model)
