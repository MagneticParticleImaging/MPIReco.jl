export HandsFreeSolverParameters
@parameter struct HandsFreeSolverParameters <: AbstractSolverParameters{Kaczmarz}
  iterbounds::Tuple{Int64, Int64}=(1, 25)
  enforceReal::Bool=true
  enforcePositive::Bool=true
  normalizeReg::AbstractRegularizationNormalization = SystemMatrixBasedNormalization()
  startλ::Float64=5.0
  SNRbounds::Tuple{Float64, Float64}=(0, 1)
  stoppingParas::Tuple{Float64, Float64}=(0.25, 2.0)
  equalizeIters::Bool=false
  flattenIters::Bool=false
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
