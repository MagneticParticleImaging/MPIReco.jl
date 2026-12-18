export AbstractMPIBackgroundCorrectionParameters
"""
    AbstractMPIBackgroundCorrectionParameters <: AbstractMPIRecoParameters

Supertype of the background corrections of a measurement. New corrections are subtypes of
[`ExternalBackgroundCorrection`](@ref).
"""
abstract type AbstractMPIBackgroundCorrectionParameters <: AbstractMPIRecoParameters end

export AbstractMPIPreProcessingParameters
"""
    AbstractMPIPreProcessingParameters{BG <: AbstractMPIBackgroundCorrectionParameters} <: AbstractMPIRecoParameters

Supertype of the parameters that load and process a measurement, such as [`CommonPreProcessingParameters`](@ref). A subtype
implements

    (params)(algoT, file::MPIFile, frequencies) -> MPIMeasurement

for an algorithm type `algoT <: AbstractMPIRecoAlgorithm`. `frequencies` are the components that the imaging model uses, or
`nothing` for all.
"""
abstract type AbstractMPIPreProcessingParameters{T<:AbstractMPIBackgroundCorrectionParameters} <: AbstractMPIRecoParameters end

export PatchGeometry
"""
    PatchGeometry(positions, gradients)

The patches of a measurement: the focus field positions in meters as a matrix with a column per patch, and the gradients
of the selection field with the size (3, 3, patches).
"""
struct PatchGeometry{P <: AbstractMatrix, G <: AbstractArray}
  positions::P
  gradients::G
end
Base.length(patches::PatchGeometry) = size(patches.positions, 2)
# By content, so that a cache finds the operator for the next measurement of the same patches
Base.hash(patches::PatchGeometry, h::UInt) = hash(patches.positions, hash(patches.gradients, hash(:PatchGeometry, h)))
Base.:(==)(a::PatchGeometry, b::PatchGeometry) = a.positions == b.positions && a.gradients == b.gradients

export MPIMeasurement
"""
    MPIMeasurement(data; patches = nothing, frametime = 1.0)

A measurement after the preprocessing: `data` with the dimensions frequency component, patch and frame, the
[`PatchGeometry`](@ref) if the second dimension are the patches of a multi-patch measurement, and the time from a frame to
the next in seconds.
"""
struct MPIMeasurement{U <: AbstractArray, P <: Union{Nothing, PatchGeometry}}
  data::U
  patches::P
  frametime::Float64
end
MPIMeasurement(data; patches = nothing, frametime = 1.0) = MPIMeasurement(data, patches, Float64(frametime))

include("Common.jl")
include("BackgroundCorrection.jl")
include("Patches.jl")
include("PeriodicMotion.jl")
