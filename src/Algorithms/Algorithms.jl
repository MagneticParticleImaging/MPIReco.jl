export AbstractMPIRecoAlgorithm
"""
    AbstractMPIRecoAlgorithm <: AbstractImageReconstructionAlgorithm

Supertype of the reconstruction algorithms, such as [`IterativeReconstruction`](@ref).
"""
abstract type AbstractMPIRecoAlgorithm <: AbstractImageReconstructionAlgorithm end

export AbstractMPIRecoParameters
"""
    AbstractMPIRecoParameters <: AbstractImageReconstructionParameters

Supertype of the parameters of the steps of a reconstruction.
"""
abstract type AbstractMPIRecoParameters <: AbstractImageReconstructionParameters end

export AbstractMPIModality, MPI
"""
    AbstractMPIModality <: AbstractModality

Supertype of the modalities of MPI (AbstractImageReconstruction.jl). MPIReco saves and loads the values of plan files,
such as `MPIFile`s, and keys files in caches for all of them. A package with plans and algorithms of its own defines
its own modality, `struct MyMPI <: AbstractMPIModality end`, with its own registry.
"""
abstract type AbstractMPIModality <: AbstractModality end

"""
    MPI() <: AbstractMPIModality

The modality of MPIReco: its registry holds the plans of MPIReco, found by name with `MPIRecoPlan(name)` or
`RecoPlan(MPI(), name)`.
"""
struct MPI <: AbstractMPIModality end
AbstractImageReconstruction.modality(::Type{<:AbstractMPIRecoAlgorithm}) = MPI()

# The reconstructions of MPIReco take files and arrays of frequency components
AbstractImageReconstruction.perform(algo::AbstractMPIRecoAlgorithm, data) =
  throw(ArgumentError("a reconstruction takes an MPIFile, such as MPIFile(\"measurement.mdf\"), or an array of " *
                      "frequency components, got $(typeof(data))"))

"""
    needsmeasurement(params)

Return whether the result of a step depends on the measurement. Steps that do not, the default, run once when the
algorithm is constructed.
"""
needsmeasurement(params::AbstractMPIRecoParameters) = false

include("PreProcessing/PreProcessing.jl")
include("Model/Model.jl")
include("Weighting.jl")
include("BackgroundEstimation.jl")
include("Solver/Solver.jl")
include("Iterative.jl")
include("TwoStep.jl")
# TODO: unfinished, see the notes in the file
#include("TemporalRegularization.jl")
include("Plans.jl")
include("Serialization.jl")
