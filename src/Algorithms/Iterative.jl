export IterativeReconstruction
"""
    IterativeReconstruction(; model, pre = CommonPreProcessingParameters(), weighting = NoWeightingParameters(),
                            bgEstimation = NoBackgroundEstimationParameters(),
                            reco = LeastSquaresSolverParameter(), arrayType = Array)

Reconstructs images with a solver for a linear model of the measurement, in the steps

* `pre` loads and processes the measurement, an [`AbstractMPIPreProcessingParameters`](@ref).
* `model` builds the operator and the grid of the image, an [`AbstractImagingModelParameters`](@ref).
* `weighting` gives a weight per row of the operator, an [`AbstractWeightingParameters`](@ref).
* `bgEstimation` adds a background to the unknown, an [`AbstractBackgroundEstimationParameters`](@ref).
* `reco` solves for the images, an [`AbstractSolverParameters`](@ref) with the penalties and constraints.

`arrayType` is the array type of the solver, such as `CuArray`. `reconstruct(algo, data)` takes an `MPIFile`, and
gives a `Tomogram` with the dimensions contrast, x, y, z and time. It also takes an array with the dimensions
frequency component, patch and frame, as the preprocessing gives it, if the model does not depend on the measurement.

Steps that do not depend on the measurement run once, when the algorithm is constructed. After that, `algo.frequencies`,
`algo.imaging` and `algo.weights` hold the frequency components, the [`ImagingModel`](@ref) in the memory of
`arrayType` and the weights. A model that depends on the measurement, such as that of [`MultiPatchParameters`](@ref),
is built by `reconstruct`; then `algo.imaging` is `nothing`. Loading the measurement and the system matrix are cached
steps, so a change of the solver does not read the files again.
"""
@reconstruction struct IterativeReconstruction{PR <: AbstractMPIPreProcessingParameters,
                                               M <: AbstractImagingModelParameters, W <: AbstractWeightingParameters,
                                               B <: AbstractBackgroundEstimationParameters,
                                               S <: AbstractSolverParameters, arrT <: AbstractArray,
                                               I <: Union{Nothing, ImagingModel}, V <: Union{Nothing, AbstractVector},
                                               BG <: Union{Nothing, BackgroundModel}} <:
                       AbstractMPIRecoAlgorithm
  "Loading and processing of the measurement."
  pre::PR = CommonPreProcessingParameters()
  "System matrix and grid of the image."
  model::M
  "Weights of the frequency components."
  weighting::W = NoWeightingParameters()
  "Estimation of a background together with the image."
  bgEstimation::B = NoBackgroundEstimationParameters()
  "Solver with the penalties and constraints."
  reco::S = LeastSquaresSolverParameter()
  "Array type of the solver. An array type of a GPU package, such as `CuArray`, runs it on the GPU."
  arrayType::Type{arrT} = Array
  "Frequency components of the model, or `nothing` for all"
  @state frequencies::Union{Nothing, Vector{CartesianIndex{2}}}
  "Model in the memory of `arrayType`, or `nothing` if it depends on the measurement"
  @state imaging::I
  "Weights of the rows of the operator, or `nothing`"
  @state weights::V
  "Background in the memory of `arrayType`, or `nothing`"
  @state background::BG
end

function AbstractImageReconstruction.initstate(::Type{<:IterativeReconstruction}, steps)
  (; arrayType) = steps
  freqs = frequencies(steps.model, IterativeReconstruction)
  background = adapt(arrayType, steps.bgEstimation(IterativeReconstruction, freqs))
  if needsmeasurement(steps.model)
    return (; frequencies = freqs, imaging = nothing, weights = nothing, background)
  end
  model = steps.model(IterativeReconstruction, freqs, solvertype(steps.reco))
  weights = needsmeasurement(steps.weighting) ? nothing : modelweights(steps, model)
  imaging = arrayType <: Array ? model : steps.model(IterativeReconstruction, model, arrayType)
  return (; frequencies = freqs, imaging, weights, background)
end

function AbstractImageReconstruction.perform(algo::IterativeReconstruction,
                                             data::Union{MPIFile, AbstractArray{<:Number}})
  measurement = algo.pre(algo, data)
  model = algo.model(algo, measurement)
  weights = algo.weighting(algo, model, measurement)
  images = algo.reco(algo, model, measurement, weights, algo.background)
  return recoimage(images; recometa(data)...)
end

# The steps for an algorithm: they return what the algorithm holds, or call the method for its type

function (params::AbstractMPIPreProcessingParameters)(algo::IterativeReconstruction, data::MPIFile)
  (; data, patches, frametime) = params(IterativeReconstruction, data, algo.frequencies)
  return MPIMeasurement(adapt(algo.arrayType, data), patches, frametime)
end
(params::AbstractMPIPreProcessingParameters)(algo::IterativeReconstruction, data::AbstractArray{<:Number}) =
  MPIMeasurement(adapt(algo.arrayType, data))

function (params::AbstractImagingModelParameters)(algo::IterativeReconstruction, measurement::MPIMeasurement)
  needsmeasurement(params) || return algo.imaging
  model = hostmodel(algo, measurement)
  return algo.arrayType <: Array ? model : params(IterativeReconstruction, model, algo.arrayType)
end

function (params::AbstractWeightingParameters)(algo::IterativeReconstruction, model::ImagingModel,
                                               measurement::MPIMeasurement)
  needsmeasurement(algo.model) || needsmeasurement(params) || return algo.weights
  model = algo.arrayType <: Array ? model : hostmodel(algo, measurement)
  return needsmeasurement(params) ? modelweights(algo, model, measurement) : modelweights(algo, model)
end

"""
    MPIReco.hostmodel(algo::IterativeReconstruction, measurement::MPIMeasurement)

The [`ImagingModel`](@ref) for `measurement` in host memory, from which the weights are computed.
"""
function hostmodel(algo::IterativeReconstruction, measurement::MPIMeasurement)
  solver = solvertype(algo.reco)
  needsmeasurement(algo.model) || return algo.model(IterativeReconstruction, algo.frequencies, solver)
  if isnothing(measurement.patches)
    throw(ArgumentError("$(nameof(typeof(algo.model))) needs the patch positions of the measurement: an MPIFile " *
                        "with a preprocessing that gives a value per patch, such as PatchPreProcessingParameters"))
  end
  return algo.model(IterativeReconstruction, algo.frequencies, solver, measurement.patches)
end

"""
    MPIReco.modelweights(steps, model::ImagingModel, measurement...)

The weights of the rows of `model`, a model in host memory, with the precision of its operator and in the memory of
`steps.arrayType`, or `nothing`. `steps` is an [`IterativeReconstruction`](@ref) or its fields.
"""
function modelweights(steps, model::ImagingModel, measurement...)
  (; weighting, arrayType) = steps
  weights = weighting(IterativeReconstruction, model.frequencies, model.operator, calibration(steps.model),
                      measurement...)
  return isnothing(weights) ? nothing : adapt(arrayType, map(real(eltype(model.operator)), weights))
end

"""
    MPIReco.recometa(data)

The keywords of `recoimage` that describe the reconstruction of `data`: the metadata of an `MPIFile`, none for an
array.
"""
recometa(data::MPIFile) = (; meta = MDFRecoMetadata(data))
recometa(data::AbstractArray) = (;)
