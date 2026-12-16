@testset "Two-Step Reconstruction" begin
  bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
  b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))

  # Two frames, the two steps with system matrices of different frequencies
  params = (; sf = bSF, minFreq = 80e3, recChannels = 1:2, frames = [1, 1], spectralLeakageCorrection = true)
  high = (; SNRThresh = 10, iterations = 3, penalties = [L2(0.1f0)])
  low = (; SNRThresh = 5, iterations = 5, penalties = [L2(0.01f0)])
  function twostep(threshold; kwargs...)
    plan = MPIRecoPlan("SinglePatchTwoStep"; params..., threshold)
    setAll!(plan.parameter.high; high...)
    setAll!(plan.parameter.low; low..., kwargs...)
    return build(plan)
  end

  algoLow = build(MPIRecoPlan("SinglePatch"; params..., low...))
  cHigh, cLow = reconstruct("SinglePatch", b; params..., high...), reconstruct(algoLow, b)

  # Nothing lies above the threshold: only the second step
  @test parent(reconstruct(twostep(2.0), b)) ≈ parent(cLow)

  # The steps by hand: the voxels above half of the maximum, and the rest from the remaining signal
  thresholded = map(x -> x < maximum(cHigh) / 2 ? zero(x) : x, parent(cHigh))
  @test 0 < count(!iszero, thresholded) < length(thresholded)
  u = algoLow.params.pre(algoLow, b, algoLow.frequencies).data
  S = algoLow.model.operator
  signal = S * ComplexF32.(reshape(thresholded, :, 2))
  rest = reconstruct("LowLevel", reshape(u, :, 2) .- signal; S, low.iterations, low.penalties)
  algo = twostep(0.5)
  c = reconstruct(algo, b)
  @test parent(c) ≈ reshape(rest, size(c)) .+ thresholded
  @test Tomograms.dims(c) == Tomograms.dims(cLow)
  @test geometry(c) == geometry(cLow)

  # A cached measurement is not changed
  @test parent(reconstruct(algo, b)) ≈ parent(c)

  # Both steps need the same grid
  @test_throws "different grids" reconstruct(twostep(0.5; gridsize = [10, 10, 1]), b)
end
