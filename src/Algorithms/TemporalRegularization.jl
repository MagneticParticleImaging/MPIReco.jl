# TODO: finish this algorithm. The file is not included and does not run: it uses parameter types and functions of the
# algorithms before `IterativeReconstruction`, and some names in it are undefined (`S`, `β`, `bgDict`, `c`, `result`).
#
# The method: image and background are estimated only for some frames, `idxFG` and `idxBG`, and interpolated linearly for
# the frames between them. All frames are then one problem with one operator, the `TemporalRegularizationOperator` in
# src/MPIOperators/TemporalRegularization.jl.
#
# Missing:
# - a problem with all frames in one data term, `MPIProblem` has one per frame
# - parameters for `idxFG`, `idxBG` and the interpolation as a step of `IterativeParameters`, or an algorithm of its own
# - a plan and tests

export SinglePatchTemporalRegularizationAlgorithm, SinglePatchTemporalRegularizationReconstructionParameter
@parameter struct SinglePatchTemporalRegularizationReconstructionParameter{L<:DenseSystemMatixLoadingParameter,
  SP<:AbstractSolverParameters, arrT <: AbstractArray} <: AbstractSinglePatchReconstructionParameters
  # File
  sf::MPIFile
  sfLoad::Union{L, AbstractUtilityReconstructionParameters{L}}
  arrayType::Type{arrT} = Array
  # Solver
  solverParams::SP
  λ::Float32
  β::Float32
  # weightingType::WeightingType = WeightingType.None
  idxFG::Union{Nothing, UnitRange{Int64}, Vector{Int64}} = nothing
  idxFG::Union{Nothing, UnitRange{Int64}, Vector{Int64}} = nothing
  bgDict::BGDictParameter
end

@reconstruction constructor = false mutable struct SinglePatchTemporalRegularizationAlgorithm{P <: AbstractSinglePatchAlgorithmParameters, arrT <: AbstractArray} <: AbstractSinglePatchReconstructionAlgorithm
  @parameter params::P
  sf::Union{MPIFile,Vector{MPIFile}}
  S::AbstractArray
  arrayType::Type{arrT}
  bgDict::AbstractArray
  idxFG::Union{Nothing, UnitRange{Int64}, Vector{Int64}} = nothing
  idxFG::Union{Nothing, UnitRange{Int64}, Vector{Int64}} = nothing
  grid::RegularGridPositions
  freqs::Vector{CartesianIndex{2}}
end

function SinglePatchReconstruction(params::SinglePatchParameters{<:AbstractMPIPreProcessingParameters,<:SinglePatchTemporalRegularizationReconstructionParameter,PT}) where {PT<:AbstractMPIPostProcessingParameters}
  return SinglePatchTemporalRegularizationAlgorithm(params)
end
function SinglePatchTemporalRegularizationAlgorithm(params::SinglePatchParameters{<:AbstractMPIPreProcessingParameters,R,PT}) where {R<:SinglePatchTemporalRegularizationReconstructionParameter,PT<:AbstractMPIPostProcessingParameters}
  freqs, S, grid, arrayType = prepareSystemMatrix(params.reco)
  return SinglePatchTemporalRegularizationAlgorithm(params, params.reco.sf, S, arrayType, params.reco.bgDict(SinglePatchTemporalRegularizationAlgorithm, freqs)
    ,params.reco.idxFG, params.reco.idxBG, grid, freqs, @reconstruction_internals SinglePatchTemporalRegularizationAlgorithm)
end
recoAlgorithmTypes(::Type{SinglePatchTemporalRegularizationAlgorithm}) = SystemMatrixBasedAlgorithm()

function prepareSystemMatrix(reco::SinglePatchTemporalRegularizationReconstructionParameter{L}) where {L<:AbstractSystemMatrixLoadingParameter}
  freqs, sf, grid = reco.sfLoad(AbstractMPIRecoAlgorithm, reco.sf, Kaczmarz, reco.arrayType)
  return freqs, sf, grid, reco.arrayType
end

function (params::AbstractMPIPreProcessingParameters)(algo::SinglePatchTemporalRegularizationAlgorithm, f::MPIFile)
  result = params(typeof(algo), f)
  if eltype(algo.S) != eltype(result)
    @warn "System matrix and measurement have different element data type. Mapping measurment data to system matrix element type."
    result = map(eltype(algo.S), result)
  end
  result = adapt(algo.arrayType, result)
  return result
end


function (params::SinglePatchTemporalRegularizationReconstructionParameter)(algo::SinglePatchTemporalRegularizationAlgorithm, u::Array)
  weights = nothing # getWeights(...)

  L = size(u)[end]
  idxFG = isnothing(algo.idxFG) ? (collect(1:L)) : algo.idxFG
  idxFG = isnothing(algo.idxBG) ? (collect(1:L)) : algo.idxBG

  # Prepare Regularization
  reg = L2Regularization(Float32(params.λ))
  λ = RegularizedLeastSquares.normalize(params.solverParams.normalizeReg, reg, algo.S, nothing) # Scaling happens outside
  reg = L2Regularization(Float32(1))

  # TODO interpMeth as parameter
  op = TemporalRegularizationOperator(Float32(1/(sqrt(λ)))*S, Float32(1/(sqrt(β)))*bgDict, L; :linear, idxFG, idxBG )

  MSub, NSub, Q, J, Γ = getSizes(op)

  constraintMask = zeros(Bool, op.N)
  constraintMask[1:(NSub*J)] .= 1
  
  # Enforce no normalization
  solverParams = fromKwargs(typeof(params.solverParams); toKwargs(params.solverParams, overwrite = Dict{Symbol, Any}(:normalizeReg => NoNormalization()))...)
  solverParams = ConstraintMaskedSolverParameters(;constraintMask = constraintMask, params = params.solverParams)

  solver = LeastSquaresParameters(solver = Kaczmarz, S = op, reg = [reg], solverParams = solverParams)

  temp = solver(algo, u)
  temp = real.( reshape(temp[1:(NSub*J),:],NSub,J) ./ sqrt(λ) ) 

  cInterp = similar(temp, size(c,1), op.L)
  for l=1:op.L
    for κ=1:length(op.idxCoeffsFG[l])
      cInterp[:,l] .+= op.coeffsFG[l][κ] * temp[:, op.idxCoeffsFG[l][κ]]
    end
  end

  return gridresult(result, algo.grid, algo.sf)
end

# The same method as functions, which solve without the plans. They are the reference for the algorithm: `S` is the system
# matrix of `bSF` at `freq` on `grid`, and `bgDict` comes from `getBackgroundDictionary`.
function reconstructionTempReg(S, bSF::Union{T,Vector{T}}, bMeas::MPIFile, freq::Array, grid;
  frames = nothing, bEmpty = nothing, emptyMeas= bEmpty, bgFrames = 1, numAverages = 1,
  bgDict = nothing, spectralLeakageCorrection=false, λ = 0.001, β = 0.01, solver = "Kaczmarz", 
  bgCorrectionInternal=false, interpMeth=:linear, idxFG=nothing, idxBG=nothing, kargs...) where {T<:MPIFile}

  bgCorrection = emptyMeas != nothing ? true : false

  @debug "Loading emptymeas ..."
  if emptyMeas != nothing
      uEmpty = getMeasurementsFD(emptyMeas, frequencies=freq, frames=bgFrames, numAverages=length(bgFrames),
       spectralLeakageCorrection=spectralLeakageCorrection, bgCorrection=bgCorrectionInternal)
  end

  frames == nothing && (frames = 1:acqNumFrames(bMeas))

  u = getMeasurementsFD(bMeas, frequencies=freq, frames=frames, numAverages=numAverages, spectralLeakageCorrection=spectralLeakageCorrection,
                          bgCorrection=bgCorrectionInternal)

  L = -fld(-length(frames),numAverages) # number of tomograms to be reconstructed

  idxFG == nothing && (idxFG = collect(1:L))
  idxBG == nothing && (idxBG = collect(1:L))

  if emptyMeas != nothing
    u = u .- uEmpty
  end

  #initialize output
  #image = initImage(bSF,bMeas,L,numAverages,grid,false)

  if sum(abs.(λ)) > 0 
    trace = calculateTraceOfNormalMatrix(S,nothing)
    λ *= trace / size(S,1)
  end

  Op = TemporalRegularizationOperator(Float32(1/(sqrt(λ)))*S, Float32(1/(sqrt(β)))*bgDict, L; 
                                      interpMeth, idxFG, idxBG )

  c = reconstructionTempReg(Op, u; λ, β, solver, shape=shape(grid), kargs...)

  cInterp = similar(c, size(c,1), Op.L)
  for l=1:Op.L
    for κ=1:length(Op.idxCoeffsFG[l])
      cInterp[:,l] .+= Op.coeffsFG[l][κ] * c[:, Op.idxCoeffsFG[l][κ]]
    end
  end

  image = initImage(bSF, bMeas, Op.L, numAverages, grid, false)

  image[:] .= vec(cInterp)

  return image 
end

"""
Joint reconstruction of MPI signal and background. Implemented in a low-level
fashion
"""
function reconstructionTempReg(Op::TemporalRegularizationOperator, u::Array;
                        β = 0.1, λ=0.001, solver = "Kaczmarz", enforceReal=false, enforcePositive=false,
                        relativeLambda=true, backgroundCoefficients = nothing, kargs...)

  MSub, NSub, Q, J, Γ = getSizes(Op)

  u = reshape(u, :, Op.L)
  c = zeros(NSub, J)

  constraintMask = zeros(Bool, Op.N)
  constraintMask[1:(NSub*J)] .= 1

  solv = createLinearSolver(solver, Op; λ=1.0, constraintMask=constraintMask, 
                            enforceReal=enforceReal,
			                      enforcePositive=enforcePositive, kargs...)


  y = solve!(solv, vec(u))
  c = real.( reshape(y[1:(NSub*J),:],NSub,J) ./ sqrt(λ) ) 

  #if backgroundCoefficients != nothing
  #  append!(backgroundCoefficients, vec(y[(N+1):end,:] ./ sqrt(β)))
  #end

  return c
end
