export SinglePatchBGEstimationAlgorithm, SinglePatchBGEstimationReconstructionParameter
"""
    SinglePatchBGEstimationReconstructionParameter(; sf, sfLoad, solverParams, λ, β, bgDict, constraints, arrayType)

Reconstructs the particle concentration together with a background signal, a combination of the vectors of the
dictionary `bgDict`. `λ` is the weight of the L2 penalty of the concentration, scaled with the normalization
`normalizeReg` of `solverParams`, and `β` that of the coefficients of the background. Both must be positive.
`constraints` apply to the concentration only.
"""
@parameter struct SinglePatchBGEstimationReconstructionParameter{L<:DenseSystemMatixLoadingParameter,
  SP<:AbstractSolverParameters{Kaczmarz}, arrT <: AbstractArray, C<:AbstractVector} <: AbstractSinglePatchReconstructionParameters
  # File
  sf::MPIFile
  sfLoad::Union{L, AbstractUtilityReconstructionParameters{L}}
  arrayType::Type{arrT} = Array
  # Solver
  solverParams::SP
  λ::Float32
  β::Float32
  constraints::C = [PositiveProjection()]
  bgDict::BGDictParameter
end

@reconstruction constructor = false mutable struct SinglePatchBGEstimationAlgorithm{P <: AbstractSinglePatchAlgorithmParameters, arrT <: AbstractArray} <: AbstractSinglePatchReconstructionAlgorithm
  @parameter params::P
  # Could also do reconstruction progress meter here
  sf::Union{MPIFile,Vector{MPIFile}}
  S::AbstractArray
  arrayType::Type{arrT}
  bgDict::AbstractArray
  grid::RegularGridPositions
  freqs::Vector{CartesianIndex{2}}
end

function SinglePatchReconstruction(params::SinglePatchParameters{<:AbstractMPIPreProcessingParameters,<:SinglePatchBGEstimationReconstructionParameter,PT}) where {PT<:AbstractMPIPostProcessingParameters}
  return SinglePatchBGEstimationAlgorithm(params)
end
function SinglePatchBGEstimationAlgorithm(params::SinglePatchParameters{<:AbstractMPIPreProcessingParameters,R,PT}) where {R<:SinglePatchBGEstimationReconstructionParameter,PT<:AbstractMPIPostProcessingParameters}
  freqs, S, grid, arrayType = prepareSystemMatrix(params.reco)
  bgDict = adapt(arrayType, map(eltype(S), params.reco.bgDict(SinglePatchBGEstimationAlgorithm, freqs)))
  return SinglePatchBGEstimationAlgorithm{typeof(params), arrayType}(params, params.reco.sf, S, arrayType, bgDict, grid, freqs, @reconstruction_internals SinglePatchBGEstimationAlgorithm)
end
recoAlgorithmTypes(::Type{SinglePatchBGEstimationAlgorithm}) = SystemMatrixBasedAlgorithm()

function prepareSystemMatrix(reco::SinglePatchBGEstimationReconstructionParameter{L}) where {L<:AbstractSystemMatrixLoadingParameter}
  freqs, sf, grid = reco.sfLoad(AbstractMPIRecoAlgorithm, reco.sf, Kaczmarz, reco.arrayType)
  return freqs, sf, grid, reco.arrayType
end

function (params::SinglePatchParameters)(algo::SinglePatchBGEstimationAlgorithm, data::MPIFile)
  return params(algo, data, algo.freqs)
end

"""
    BackgroundDomain(numcoefficients, numframes)

The domain of the background: the coefficients of the vectors of a dictionary for each frame.
"""
struct BackgroundDomain <: Tomograms.AbstractDomain
  numcoefficients::Int64
  numframes::Int64
end
Tomograms.dims(::BackgroundDomain) = (:coefficient, :frame)
Base.size(domain::BackgroundDomain) = (domain.numcoefficients, domain.numframes)

function (params::SinglePatchBGEstimationReconstructionParameter)(algo::SinglePatchBGEstimationAlgorithm, u)
  xdomain = JointDomain(particles = framedomain(algo.grid, algo.S, u),
                        background = BackgroundDomain(size(algo.bgDict, 2), size(u)[end]))

  # The solver works on the rows of the joint operator, which are the columns in memory
  A = transpose(vcat(transpose(algo.S), transpose(algo.bgDict)))

  # The normalization concerns the system matrix alone, not the joint operator
  reg = RegularizedLeastSquares.normalize(params.solverParams.normalizeReg, L2Regularization(params.λ), algo.S, nothing)
  weight = Float32(RegularizedLeastSquares.λ(reg))
  spec = Tomograph.solverspec(params.solverParams; normalizeReg = NoNormalization())
  penalties = [OnPart(:particles, L2(weight)), OnPart(:background, L2(params.β))]
  constraints = [OnPart(:particles, constraint) for constraint in params.constraints]

  result = solveframes(params.solverParams, A, u, xdomain; penalties, constraints, spec)

  return gridresult(result.particles)
end
