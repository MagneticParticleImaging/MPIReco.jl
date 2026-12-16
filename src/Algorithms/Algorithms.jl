export AbstractMPIRecoAlgorithm
abstract type AbstractMPIRecoAlgorithm <: AbstractImageReconstructionAlgorithm end

export AbstractMPIRecoParameters
abstract type AbstractMPIRecoParameters <: AbstractImageReconstructionParameters end

# the parameters inside a cache
unwrap(params::AbstractMPIRecoParameters) = params
unwrap(params::AbstractUtilityReconstructionParameters) = unwrap(parameter(params))

"""
    needsmeasurement(params)

Return whether the result of a step depends on the measurement. Steps that do not, the default, run once when the
algorithm is built.
"""
needsmeasurement(params::AbstractMPIRecoParameters) = false
needsmeasurement(params::AbstractUtilityReconstructionParameters) = needsmeasurement(unwrap(params))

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
