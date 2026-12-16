export AbstractImagingModelParameters
"""
    AbstractImagingModelParameters <: AbstractMPIRecoParameters

Supertype of the parameters that build the [`ImagingModel`](@ref) of an [`IterativeReconstruction`](@ref), such as
[`DenseSystemMatrixParameters`](@ref), [`SparseSystemMatrixParameters`](@ref) and [`MultiPatchParameters`](@ref). A
subtype implements

    MPIReco.frequencies(params, algoT) -> frequencies
    (params)(algoT, frequencies, solver) -> ImagingModel

for an algorithm type `algoT <: AbstractMPIRecoAlgorithm` and a solver type of RegularizedLeastSquares.jl. `frequencies`
are the components to load from the measurement, or `nothing` for all. The model is built in host memory, once with the
algorithm. If it depends on the positions of the patches of a measurement, the subtype implements

    MPIReco.needsmeasurement(params) = true
    (params)(algoT, frequencies, solver, patches::PatchGeometry) -> ImagingModel

instead. Optional are

    MPIReco.calibration(params) -> MPIFile
    (params)(algoT, model::ImagingModel, arrayType) -> ImagingModel

the calibration file, for steps that use its noise, and the move of the model to the memory of `arrayType`.
"""
abstract type AbstractImagingModelParameters <: AbstractMPIRecoParameters end

frequencies(params::AbstractUtilityReconstructionParameters{<:AbstractImagingModelParameters}, algoT) =
  frequencies(unwrap(params), algoT)

"""
    calibration(params::AbstractImagingModelParameters)

The calibration file of an imaging model, or `nothing`.
"""
calibration(params::AbstractImagingModelParameters) = hasproperty(params, :sf) ? params.sf : nothing
calibration(params::AbstractUtilityReconstructionParameters) = calibration(unwrap(params))

function (params::AbstractImagingModelParameters)(::Type{<:AbstractMPIRecoAlgorithm}, model::ImagingModel,
                                                  arrayType::Type{<:AbstractArray})
  @debug "Moving the imaging model to $arrayType"
  return ImagingModel(adaptSF(arrayType, model.operator), model.geometry, model.basis, model.frequencies)
end

include("FrequencyFilter.jl")
include("SystemMatrix.jl")
include("Dense.jl")
include("Sparse.jl")
include("MultiPatch.jl")
include("Custom.jl")
