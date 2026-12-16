export AbstractSystemMatrixParameter
abstract type AbstractSystemMatrixParameter <: AbstractMPIRecoParameters end

export AbstractSystemMatrixGriddingParameter
abstract type AbstractSystemMatrixGriddingParameter <: AbstractSystemMatrixParameter end

export NoGridding
struct NoGridding <: AbstractSystemMatrixGriddingParameter end

export SystemMatrixGriddingParameter
@parameter struct SystemMatrixGriddingParameter <: AbstractSystemMatrixGriddingParameter
  gridsize::Vector{Int64} = [1, 1, 1]
  fov::Vector{Float64} = [0.0, 0.0, 0.0]
  center::Vector{Float64} = [0.0,0.0,0.0]
  deadPixels::Union{Nothing, Vector{Int64}} = nothing
end

SystemMatrixGriddingParameter(file::MPIFile) = SystemMatrixGriddingParameter(
  gridsize = calibSize(file),
  fov = calibFov(file),
  center = calibFovCenter(file)
)

export defaultParameterTfCorrection, defaultParameterGridSize, defaultParameterCalibCenter, defaultParameterCalibFov
defaultParameterTfCorrection(new::MPIFile) = rxHasTransferFunction(new)
defaultParameterTfCorrection(new::Missing) = missing
defaultParameterGridSize(new::MPIFile) = gridSizeCommon(new)
defaultParameterGridSize(new::Missing) = missing
defaultParameterCalibCenter(new::MPIFile) = calibFovCenter(new)
defaultParameterCalibCenter(new::Missing) = missing
defaultParameterCalibFov(new::MPIFile) = calibFov(new)
defaultParameterCalibFov(new::Missing) = missing

# Maybe implement custom defaults with optional given sf -> remove @kwdef
#function SystemMatrixGriddingParameter(;sf::MPIFile, gridsize = nothing, fov = nothing, center = [0.0, 0.0, 0.0], deadPixels = Int64[])
#  if isnothing(gridsize)
#    gridsize = gridSizeCommon(sf)
#  end
#  if isnothing(fov)
#    fov = calibFov(sf)
#  end
#  return SNRThresholdFrequencyFilterParameter(gridsize, fov, center, deadPixels)
#end
export AbstractSystemMatrixLoadingParameter
abstract type AbstractSystemMatrixLoadingParameter <: AbstractSystemMatrixParameter end

export DenseSystemMatixLoadingParameter
@parameter struct DenseSystemMatixLoadingParameter{F<:AbstractFrequencyFilterParameter, G<:AbstractSystemMatrixGriddingParameter} <: AbstractSystemMatrixLoadingParameter
  freqFilter::F
  gridding::G
  bgCorrection::Bool = false
  tfCorrection::Union{Bool, Nothing} = nothing
  loadasreal::Bool = false
end
function (params::DenseSystemMatixLoadingParameter)(t::Type{<:AbstractMPIRecoAlgorithm}, sf::MPIFile)
  # Construct freqFilter
  frequencies = params.freqFilter(t, sf)
  return frequencies, params(t, sf, frequencies)...
end
function (params::DenseSystemMatixLoadingParameter)(t::Type{<:AbstractMPIRecoAlgorithm}, sf::MPIFile, frequencies::Vector{CartesianIndex{2}})
  S, grid = getSF(sf, frequencies, nothing; toKwargs(params, default = Dict{Symbol, Any}(:tfCorrection => rxHasTransferFunction(sf)))...)
  @info "Loading SM"
  return S, grid
end

export SparseSystemMatrixLoadingParameter
@parameter struct SparseSystemMatrixLoadingParameter{F<:AbstractFrequencyFilterParameter} <: AbstractSystemMatrixLoadingParameter
  freqFilter::F
  sparseTrafo::String
  thresh::Union{Float64, Vector{Float64}} = 0.0
  redFactor::Union{Float64, Vector{Float64}} = 0.1
  bgCorrection::Bool = false
  tfCorrection::Union{Bool, Nothing} = nothing
  loadasreal::Bool=false
  useDFFoV::Bool = false
end
function (params::SparseSystemMatrixLoadingParameter)(t::Type{<:AbstractMPIRecoAlgorithm}, sf::MPIFile)
  # Construct freqFilter
  frequencies = params.freqFilter(t, sf)
  return frequencies, params(t, sf, frequencies)...
end
function (params::SparseSystemMatrixLoadingParameter)(t::Type{<:AbstractMPIRecoAlgorithm}, sf::MPIFile, frequencies::Vector{CartesianIndex{2}})
  S, grid = getSF(sf, frequencies, params.sparseTrafo; toKwargs(params, default = Dict{Symbol, Any}(:tfCorrection => rxHasTransferFunction(sf)))...)
  return S, grid
end
function (params::SparseSystemMatrixLoadingParameter)(t::Type{<:AbstractMPIRecoAlgorithm}, sf::MPIFile, elType::Type{<:Number}, arrayType, shape::NTuple{N, Int64}) where N
  return createLinearOperator(params.sparseTrafo, elType; shape, S = typeof(arrayType{elType}(undef, 0)))
end
function (params::SparseSystemMatrixLoadingParameter)(t::Type{<:AbstractMPIRecoAlgorithm}, sf::MultiContrastFile, elType::Type{<:Number}, arrayType, shape::NTuple{N, Int64}) where N
  ops = [createLinearOperator(params.sparseTrafo, elType; shape, S = typeof(arrayType{elType}(undef, 0))) for i = 1:length(sf)]
  return DiagOp(ops)
end


# In this instance we want to dispatch before the cache and call individual steps processing steps which in turn can use the cache. This is only effective if the cache size is >= number of sub-processes
# Alternative solutions require us to nest our parameters with caches in between
function (params::Union{L, ProcessResultCache{L}})(type::Type{<:AbstractMPIRecoAlgorithm}, sf::MPIFile, solverT, arrayType = Array) where L <: AbstractSystemMatrixLoadingParameter
  # Each process step can access the cache
  freqs, sf, grid = params(type, sf)
  sf, grid = params(type, sf, solverT, grid)
  sf = params(type, sf, arrayType)
  return freqs, sf, grid
end
function (params::AbstractSystemMatrixLoadingParameter)(type::Type{<:AbstractMPIRecoAlgorithm}, sf::AbstractArray, solverT::Type{<:AbstractLinearSolver}, grid)
  @info "Preparing SF"
  return prepareSF(solverT, sf, grid)
end
function (params::AbstractSystemMatrixLoadingParameter)(type::Type{<:AbstractMPIRecoAlgorithm}, sf::AbstractArray, arrayType::Type{<:AbstractArray})
  @info "Adapting SF"
  return adaptSF(arrayType, sf)
end
