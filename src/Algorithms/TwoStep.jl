export TwoStepReconstruction
"""
    TwoStepReconstruction(; high, low, threshold)

Reconstructs high and low concentrations in two steps with the [`IterativeReconstruction`](@ref)s `high` and `low`.
The first, `high`, gives the high concentrations: the voxels whose magnitude is at least the fraction `threshold` of
the maximum. Their signal is subtracted from the measurement, and the second reconstruction, `low`, gives the rest. The
result is the sum of both. Both must have the same grid.
"""
@reconstruction struct TwoStepReconstruction{H <: IterativeReconstruction, L <: IterativeReconstruction} <:
                       AbstractMPIRecoAlgorithm
  "Reconstruction of the high concentrations."
  high::H
  "Reconstruction of the rest."
  low::L
  "Fraction of the maximum from which a voxel has a high concentration."
  threshold::Float64
end

function AbstractImageReconstruction.perform(algo::TwoStepReconstruction,
                                             data::Union{MPIFile, AbstractArray{<:Number}})
  (; high, low) = algo
  measurement = high.pre(high, data)
  model = high.model(high, measurement)
  weights = high.weighting(high, model, measurement)
  xhigh = real.(parent(high.reco(high, model, measurement, weights, high.background)))
  level = algo.threshold * maximum(abs, xhigh)
  xhigh = map(x -> abs(x) < level ? zero(x) : x, xhigh)
  (; geometry) = model

  measurement = low.pre(low, data)
  model = low.model(low, measurement)
  if geometry != model.geometry
    throw(ArgumentError("the two steps have images on different grids: $geometry and $(model.geometry)"))
  end
  weights = low.weighting(low, model, measurement)
  # The measurement may be cached and is not changed
  signal = project(model, map(eltype(model.operator), xhigh))
  rest = MPIMeasurement(measurement.data .- reshape(signal, size(measurement.data)), measurement.patches,
                        measurement.frametime)
  xlow = low.reco(low, model, rest, weights, low.background)
  return recoimage(Tomogram(real.(parent(xlow)) .+ xhigh, xlow.domain); recometa(data)...)
end
