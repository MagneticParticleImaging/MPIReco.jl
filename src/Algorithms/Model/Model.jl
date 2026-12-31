export AbstractImagingModelParameters
"""
    AbstractImagingModelParameters <: AbstractMPIRecoParameters

Supertype of the parameters that build the [`ImagingModel`](@ref) of an [`IterativeReconstruction`](@ref), such as
[`DenseSystemMatrixParameters`](@ref), [`SparseSystemMatrixParameters`](@ref) and [`MultiPatchParameters`](@ref). A
subtype implements

    MPIReco.frequencies(params, algoT) -> Vector{CartesianIndex{2}} or nothing
    (params)(algoT, frequencies, solver) -> ImagingModel

for an algorithm type `algoT <: AbstractMPIRecoAlgorithm` and the type `solver` of a solver spec of TomographicProblems.jl, such as `KaczmarzSpec`. `frequencies`
are the components to load from the measurement, or `nothing` for all. The model is built in host memory, once when the
algorithm is constructed. If it depends on the positions of the patches of a measurement, the subtype implements

    MPIReco.needsmeasurement(params) = true
    (params)(algoT, frequencies, solver, patches::PatchGeometry) -> ImagingModel

instead. Optional are

    MPIReco.calibration(params) -> MPIFile
    (params)(algoT, model::ImagingModel, arrayType) -> ImagingModel

the calibration file, for steps that use its noise, and the move of the model to the memory of `arrayType`.
"""
abstract type AbstractImagingModelParameters <: AbstractMPIRecoParameters end

"""
    calibration(params::AbstractImagingModelParameters)

The calibration file of an imaging model, or `nothing`.
"""
calibration(params::AbstractImagingModelParameters) = hasproperty(params, :sf) ? params.sf : nothing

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
