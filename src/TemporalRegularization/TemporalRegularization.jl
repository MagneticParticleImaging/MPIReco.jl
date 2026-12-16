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

  @info size(u)  size(S) size(bgDict) L

  #initialize output
  #image = initImage(bSF,bMeas,L,numAverages,grid,false)

  if sum(abs.(λ)) > 0 
    trace = calculateTraceOfNormalMatrix(S,nothing)
    λ *= trace / size(S,1)
  end

  Op = TemporalRegularizationOperator(Float32(1/(sqrt(λ)))*S, Float32(1/(sqrt(β)))*bgDict, L; 
                                      interpMeth, idxFG, idxBG )

  global Top = Op

  c = reconstructionTempReg(Op, u; λ, β, solver, shape=shape(grid), kargs...)

  cInterp = similar(c, size(c,1), Op.L)
  for l=1:Op.L
    for κ=1:length(Op.idxCoeffsFG[l])
      cInterp[:,l] .+= Op.coeffsFG[l][κ] * c[:, Op.idxCoeffsFG[l][κ]]
    end
  end

  image = initImage(bSF, bMeas, Op.L, numAverages, grid, false)

  @info size(image)

  image[:] .= vec(cInterp)

  @info size(image)

  return image 
end

global Top = nothing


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

  @info "SIZES" size(Op) size(u) size(reshape(u,:,1))


  y = solve!(solv, vec(u))
  c = real.( reshape(y[1:(NSub*J),:],NSub,J) ./ sqrt(λ) ) 

  #if backgroundCoefficients != nothing
  #  append!(backgroundCoefficients, vec(y[(N+1):end,:] ./ sqrt(β)))
  #end

  return c
end
