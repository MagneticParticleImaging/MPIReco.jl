@testset "Two-Step Reconstruction" begin
  bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
  b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))

  # Two frames, the two steps with system matrices of different frequencies
  loading(SNRThresh) = DenseSystemMatixLoadingParameter(;
    freqFilter = SNRThresholdFrequencyFilterParameter(; SNRThresh, minFreq = 80e3, maxFreq = rxBandwidth(bSF), recChannels = 1:2),
    gridding = SystemMatrixGriddingParameter(bSF))
  pre = CommonPreProcessingParameters(; bgParams = NoBackgroundCorrectionParameters(), frames = [1, 1], spectralLeakageCorrection = true)
  high = (; sfLoad = loading(10), solverParams = SimpleSolverParameters(; iterations = 3), penalties = [L2(0.1f0)])
  low = (; sfLoad = loading(5), solverParams = SimpleSolverParameters(; iterations = 5), penalties = [L2(0.01f0)])
  singlestep(params) = MPIReco.SinglePatchReconstruction(SinglePatchParameters(; pre, reco = SinglePatchReconstructionParameter(; sf = bSF, params...)))
  twostep(Γ; pre = pre) = MPIReco.SinglePatchReconstruction(SinglePatchParameters(; pre, reco = SinglePatchTwoStepReconstructionParameters(;
    Γ, sf = bSF, sfLoadHigh = high.sfLoad, sfLoadLow = low.sfLoad, solverParams_high = high.solverParams,
    solverParams_low = low.solverParams, penalties_high = high.penalties, penalties_low = low.penalties)))

  algoLow = singlestep(low)
  cHigh, cLow = reconstruct(singlestep(high), b), reconstruct(algoLow, b)

  # Nothing lies above the threshold: only the second step
  @test parent(reconstruct(twostep(2.0), b)) ≈ parent(cLow)

  # The steps by hand: the voxels above half of the maximum, and the rest from the remaining signal
  thresholded = map(x -> x < maximum(cHigh) / 2 ? zero(x) : x, parent(cHigh))
  @test 0 < count(!iszero, thresholded) < length(thresholded)
  u = pre(algoLow, b, algoLow.freqs)
  signal = algoLow.S * ComplexF32.(reshape(thresholded, :, 2))
  rest = reconstruct("LowLevel", reshape(u, :, 2) .- signal; S = algoLow.S, iterations = 5, penalties = low.penalties)
  c = reconstruct(twostep(0.5), b)
  @test parent(c) ≈ reshape(rest, size(c)) .+ thresholded
  @test Tomograms.dims(c) == Tomograms.dims(cLow)
  @test geometry(c) == geometry(cLow)

  # A cached measurement is not changed
  algo = twostep(0.5; pre = ProcessResultCache(pre))
  @test parent(reconstruct(algo, b)) ≈ parent(c)
  @test parent(reconstruct(algo, b)) ≈ parent(c)
end
