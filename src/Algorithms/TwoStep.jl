export TwoStepParameters
"""
    TwoStepParameters(; high, low, threshold)

The parameters of a [`TwoStepReconstruction`](@ref): the [`IterativeParameters`](@ref) `high` and `low` of the first and the
second reconstruction, and `threshold`, a fraction of the maximum of the first image.
"""
@parameter struct TwoStepParameters{H <: IterativeParameters, L <: IterativeParameters} <: AbstractMPIRecoParameters
  high::H
  low::L
  threshold::Float64
end

export TwoStepReconstruction
"""
    TwoStepReconstruction(params::TwoStepParameters)

Reconstructs high and low concentrations in two steps. The first reconstruction, `high`, gives the high concentrations: the
voxels whose magnitude is at least the fraction `threshold` of the maximum. Their signal is subtracted from the
measurement, and the second reconstruction, `low`, gives the rest. The result is the sum of both. Both must have the same
grid.
"""
@reconstruction constructor = false mutable struct TwoStepReconstruction{P <: TwoStepParameters, H, L} <: AbstractMPIRecoAlgorithm
  @parameter params::P
  high::IterativeReconstruction{H}
  low::IterativeReconstruction{L}
end
function TwoStepReconstruction(params::TwoStepParameters{H, L}) where {H, L}
  high, low = IterativeReconstruction(params.high), IterativeReconstruction(params.low)
  return TwoStepReconstruction{typeof(params), H, L}(params, high, low, @reconstruction_internals TwoStepReconstruction)
end

function (params::TwoStepParameters)(algo::TwoStepReconstruction, data::Union{MPIFile, AbstractArray{<:Number}})
  (; high, low) = algo
  xhigh = real.(parent(solveimages(high, preprocess(high, data))))
  level = params.threshold * maximum(abs, xhigh)
  xhigh = map(x -> abs(x) < level ? zero(x) : x, xhigh)

  # The measurement may be cached and is not changed
  measurement = preprocess(low, data)
  if high.model.geometry != low.model.geometry
    throw(ArgumentError("the two steps have images on different grids: $(high.model.geometry) and $(low.model.geometry)"))
  end
  signal = project(low.model, map(eltype(low.model.operator), xhigh))
  rest = MPIMeasurement(measurement.data .- reshape(signal, size(measurement.data)), measurement.patches, measurement.frametime)
  xlow = solveimages(low, rest)
  return recoimage(Tomogram(real.(parent(xlow)) .+ xhigh, xlow.domain); recometa(data)...)
end
(params::TwoStepParameters)(algo::TwoStepReconstruction, data) = throw(wrongdata(data))
