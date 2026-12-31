export HandsFreeSolverParameters
"""
    HandsFreeSolverParameters(; iterbounds = (1, 25), enforceReal = true, enforcePositive = true,
                              normalizeReg = SystemMatrixBasedNormalization(), startλ = 5.0, SNRbounds = (0, 1),
                              stoppingParas = (0.25, 2.0), equalizeIters = false, flattenIters = false)

The hands-free Kaczmarz method: it chooses the rows, the regularization and the number of iterations with the
signal-to-noise ratios of the calibration.
"""
@parameter struct HandsFreeSolverParameters{N <: AbstractRegularizationNormalization} <: AbstractSolverParameters
  "Smallest and largest number of iterations."
  iterbounds::Tuple{Int64, Int64}=(1, 25)
  "Particle concentrations are real numbers."
  enforceReal::Bool=true
  "Particle concentrations are never negative. Has an effect only for real values."
  enforcePositive::Bool=true
  "Scaling of the penalty weight, for example with the mean size of the system matrix."
  normalizeReg::N = SystemMatrixBasedNormalization()
  "Weight of the L2 penalty in the first iteration."
  startλ::Float64=5.0
  "Threshold of the signal-to-noise ratio in the first iteration, and its lower limit."
  SNRbounds::Tuple{Float64, Float64}=(0, 1)
  "Parameters of the stopping criterion."
  stoppingParas::Tuple{Float64, Float64}=(0.25, 2.0)
  "Expect about as many iterations as for the last frames."
  equalizeIters::Bool=false
  "Reconstruct every frame again with the mean number of iterations of its neighbors."
  flattenIters::Bool=false
end
solvertype(::HandsFreeSolverParameters) = KaczmarzSpec

function (params::HandsFreeSolverParameters)(algo::AbstractMPIRecoAlgorithm, model::ImagingModel, measurement::MPIMeasurement,
                                             weights, background)
  isnothing(background) || throw(ArgumentError("the hands-free reconstruction does not estimate a background"))
  sf = calibration(algo.model)
  isnothing(sf) && throw(ArgumentError("the hands-free reconstruction needs a calibration file for its signal-to-noise ratios"))
  S = model.operator
  snr = real(eltype(S)).(vec(MPIFiles.getCalibSNR(sf)[model.frequencies, 1]))
  if length(snr) != size(S, 1)
    throw(DimensionMismatch("the hands-free reconstruction needs one patch: the operator has $(size(S, 1)) rows for $(length(snr)) frequency components"))
  end
  @debug "Solving hands-free" size = size(S)
  x = handsfree(params, S, framematrix(model, measurement), snr; op = model.basis, weights)
  domain = imagedomain(model, size(x, 2); measurement.frametime)
  return Tomogram(reshape(real(eltype(S)).(x), size(domain)), domain)
end

"""
    handsfree(solverParams, S, u, snr; op, weights)

Reconstructs every frame of `u` with the hands-free Kaczmarz method, which chooses the regularization and the number of
iterations with the signal-to-noise ratios `snr` of the rows of `S`. Gives a matrix with one column per frame.
"""
function handsfree(solverParams::HandsFreeSolverParameters, S, u::AbstractArray, snr::AbstractVector; op = nothing, weights = nothing)

  N = size(S, 2)
  L = size(u)[end]
  u = reshape(u, size(S, 1), L)
  c = zeros(N, L)

  reg = AbstractRegularization[L2Regularization(real(eltype(u))(solverParams.startλ))]
  if solverParams.enforceReal
    push!(reg, solverParams.enforcePositive ? PositiveRegularization() : RealRegularization())
  end
  if !isnothing(op)
    reg = map(r -> TransformedRegularization(r, op), reg)
  end

  if !isnothing(weights)
    S = ProdOp(WeightingOp(weights), S)
    u = weights .* u
  end

  it = zeros(L)
  w_it = zeros(L)
  curv = [zeros(solverParams.iterbounds[2]) for i=1:L]

  solv = Kaczmarz(S, snr; reg = reg, iterbounds = solverParams.iterbounds, stoppingParas = solverParams.stoppingParas, SNRbounds = solverParams.SNRbounds, normalizeReg = solverParams.normalizeReg)

  for l=1:L
    d = solve!(solv, u[:, l])

    # Update curve meta data
    curv[l] = solv.state.curvatures
    it[l] = solv.state.iteration
    w_it[l] = solv.state.wanted_iters

    # Store frame
    if !isnothing(op)
      d[:] = op*d
    end
    c[:, l] = Array(real(d))
    
    if solverParams.equalizeIters && l >= 3
      solv.state.expected_iters = round(Int, sum(it[l-2:l].*[0.1, 0.3, 0.6]))
    end
  end

  if solverParams.flattenIters
    for l=1:L
      iter = round(Int, mean(it[maximum((1, l-5)):minimum((l+5, L))]))
      solv.state.iterbounds = (iter, iter)
      solv.state.expected_iters = iter

      d = solve!(solv, u[:, l])

      # Update curve meta data
      curv[l] = solv.state.curvatures
      it[l] = solv.state.iteration
      w_it[l] = solv.state.iteration
  
      # Store frame
      if !isnothing(op)
        d[:] = op*d
      end
      c[:, l] = Array(real(d))  
    end
  end

  return c

end
