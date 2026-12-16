using LinearAlgebra

@testset "Background Estimation" begin
  bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
  b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))

  pre = CommonPreProcessingParameters(; bgParams = NoBackgroundCorrectionParameters(), frames = [1, 1], spectralLeakageCorrection = true)
  sfLoad = DenseSystemMatixLoadingParameter(;
    freqFilter = SNRThresholdFrequencyFilterParameter(; SNRThresh = 5, minFreq = 80e3, maxFreq = rxBandwidth(bSF), recChannels = 1:2),
    gridding = SystemMatrixGriddingParameter(bSF))
  bgDict = BGDictParameter(; loader = AbstractBGDictLoader[SystemMatrixBGDictLoader(; file = bSF)], dictSize = 3)
  λ, β = 10.0f0, 0.01f0
  algorithm(; iterations = 200, kwargs...) = MPIReco.SinglePatchReconstruction(SinglePatchParameters(; pre,
    reco = SinglePatchBGEstimationReconstructionParameter(; sf = bSF, sfLoad, solverParams = SimpleSolverParameters(; iterations), λ, β, bgDict, kwargs...)))

  # Without constraints: the normal equations of the joint problem, the weight of the concentration scaled with the
  # system matrix
  algo = algorithm(; constraints = [])
  c = reconstruct(algo, b)
  S, D = ComplexF64.(algo.S), ComplexF64.(algo.bgDict)
  N = size(S, 2)
  A = hcat(S, D)
  weights = [fill(λ * norm(S)^2 / N, N); fill(Float64(β), size(D, 2))]
  u = ComplexF64.(reshape(pre(algo, b, algo.freqs), :, 2))
  x = (A' * A + Diagonal(weights)) \ (A' * u)
  @test isapprox(reshape(parent(c), :, 2), real(x[1:N, :]), rtol = 1e-3)
  # The background matters for this measurement
  alone = (S' * S + weights[1] * I) \ (S' * u)
  @test !isapprox(real(alone), real(x[1:N, :]), rtol = 0.1)

  # By default the concentration is nonnegative
  positive = reconstruct(algorithm(; iterations = 20), b)
  @test all(>=(0), parent(positive))
  @test any(>(0), parent(positive))
  @test Tomograms.dims(positive) == (:contrast, :x, :y, :z, :time)
end
