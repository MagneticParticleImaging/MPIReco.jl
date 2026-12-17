export IterativeParameters
"""
    IterativeParameters(; model, pre = CommonPreProcessingParameters(), weighting = NoWeightingParameters(),
                        bgEstimation = NoBackgroundEstimationParameters(), solverParams = LeastSquaresSolverParameter(),
                        arrayType = Array)

The steps of an [`IterativeReconstruction`](@ref):

* `pre` loads and processes the measurement, an [`AbstractMPIPreProcessingParameters`](@ref).
* `model` builds the operator and the grid of the image, an [`AbstractImagingModelParameters`](@ref).
* `weighting` gives a weight per row of the operator, an [`AbstractWeightingParameters`](@ref).
* `bgEstimation` adds a background to the unknown, an [`AbstractBackgroundEstimationParameters`](@ref).
* `solverParams` solves for the images, an [`AbstractSolverParameters`](@ref) with the penalties and constraints.

`arrayType` is the array type of the solver, such as `CuArray`. `pre`, `model` and `weighting` can be inside of a
`ProcessResultCache`.
"""
@parameter struct IterativeParameters{PR <: AbstractMPIPreProcessingParameters, M <: AbstractImagingModelParameters,
                                      W <: AbstractWeightingParameters, B <: AbstractBackgroundEstimationParameters,
                                      S <: AbstractSolverParameters, arrT <: AbstractArray} <: AbstractMPIRecoParameters
  pre::Union{PR, AbstractUtilityReconstructionParameters{PR}} = CommonPreProcessingParameters()
  model::Union{M, AbstractUtilityReconstructionParameters{M}}
  weighting::Union{W, AbstractUtilityReconstructionParameters{W}} = NoWeightingParameters()
  bgEstimation::B = NoBackgroundEstimationParameters()
  solverParams::S = LeastSquaresSolverParameter()
  arrayType::Type{arrT} = Array
end

export IterativeReconstruction
"""
    IterativeReconstruction(params::IterativeParameters)

Reconstructs images with a solver for a linear model of the measurement. `reconstruct(algo, data)` takes an `MPIFile`, and
gives a `Tomogram` with the dimensions contrast, x, y, z and time. It also takes an array with the dimensions frequency
component, patch and frame, as the preprocessing gives it, if the model does not depend on the measurement.

Steps that do not depend on the measurement run once, when the algorithm is built. After that, `algo.frequencies`,
`algo.model` and `algo.weights` hold the frequency components, the [`ImagingModel`](@ref) and the weights. A model that
depends on the measurement, such as that of [`MultiPatchParameters`](@ref), is set by `reconstruct`.
"""
@reconstruction constructor = false mutable struct IterativeReconstruction{P <: IterativeParameters} <: AbstractMPIRecoAlgorithm
  @parameter params::P
  frequencies::Any
  background::Union{Nothing, BackgroundModel}
  model::Union{Nothing, ImagingModel}
  weights::Union{Nothing, AbstractVector}
end

function IterativeReconstruction(params::IterativeParameters)
  freqs = frequencies(params.model, IterativeReconstruction)
  background = params.bgEstimation(IterativeReconstruction, freqs)
  algo = IterativeReconstruction{typeof(params)}(params, freqs, background, nothing, nothing, @reconstruction_internals IterativeReconstruction)
  if !needsmeasurement(params.model)
    setmodel!(algo, params.model(IterativeReconstruction, freqs, solvertype(params.solverParams)))
  end
  return algo
end

function (params::IterativeParameters)(algo::IterativeReconstruction, data::Union{MPIFile, AbstractArray{<:Number}})
  measurement = preprocess(algo, data)
  return recoimage(solveimages(algo, measurement); recometa(data)...)
end
(params::IterativeParameters)(algo::IterativeReconstruction, data) = throw(wrongdata(data))
wrongdata(data) = ArgumentError("a reconstruction takes an MPIFile, such as MPIFile(\"measurement.mdf\"), or an array of " *
                                "frequency components, got $(typeof(data))")

recometa(data::MPIFile) = (; meta = MDFRecoMetadata(data))
recometa(data::AbstractArray) = (;)

# Takes a model in host memory. The weights are computed there too: hashes of arrays on a GPU are expensive, and caches
# of the weights need them.
function setmodel!(algo::IterativeReconstruction, model::ImagingModel)
  (; params) = algo
  if !needsmeasurement(params.weighting)
    algo.weights = modelweights(algo, model)
  end
  algo.model = params.arrayType <: Array ? model : params.model(IterativeReconstruction, model, params.arrayType)
  T = eltype(model.operator)
  if !isnothing(algo.background)
    dictionary = adapt(params.arrayType, convert(Matrix{T}, algo.background.dictionary))
    algo.background = BackgroundModel(dictionary, algo.background.weight)
  end
  return algo
end
function modelweights(algo::IterativeReconstruction, model::ImagingModel, measurement...)
  (; weighting, arrayType) = algo.params
  weights = weighting(IterativeReconstruction, model.frequencies, model.operator, calibration(algo.params.model), measurement...)
  return isnothing(weights) ? nothing : adapt(arrayType, map(real(eltype(model.operator)), weights))
end

# the measurement in the memory and with the element type of the model, which is built now if it depends on the measurement
function preprocess(algo::IterativeReconstruction, data::MPIFile)
  (; params, frequencies) = algo
  # Not `algo` or its full type: a cache of `pre` would miss after a change of any other parameter, such as the solver
  measurement = params.pre(IterativeReconstruction, data, frequencies)
  if needsmeasurement(params.model)
    if isnothing(measurement.patches)
      throw(ArgumentError("$(nameof(typeof(unwrap(params.model)))) needs a preprocessing that gives a value per patch, " *
                          "such as PatchPreProcessingParameters"))
    end
    setmodel!(algo, params.model(IterativeReconstruction, frequencies, solvertype(params.solverParams), measurement.patches))
  end
  return modelmeasurement(algo, measurement)
end
function preprocess(algo::IterativeReconstruction, data::AbstractArray)
  if needsmeasurement(algo.params.model)
    throw(ArgumentError("$(nameof(typeof(unwrap(algo.params.model)))) needs the patch positions of an MPIFile, got an array"))
  end
  return modelmeasurement(algo, MPIMeasurement(data))
end
function modelmeasurement(algo::IterativeReconstruction, measurement::MPIMeasurement)
  (; params, model) = algo
  if needsmeasurement(params.weighting)
    algo.weights = modelweights(algo, model, measurement)
  end
  (; data, patches, frametime) = measurement
  T = eltype(model.operator)
  if eltype(data) != T
    @warn "The operator has the element type $T, the measurement $(eltype(data)). The measurement is converted."
    data = map(T, data)
  end
  return MPIMeasurement(adapt(params.arrayType, data), patches, frametime)
end

# the images with the dimensions x, y, z, contrast and time
function solveimages(algo::IterativeReconstruction, measurement::MPIMeasurement)
  (; params, model, weights, background) = algo
  return params.solverParams(algo, model, measurement, weights, background)
end
