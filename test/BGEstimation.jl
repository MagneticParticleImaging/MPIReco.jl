using LinearAlgebra

@testset "Background Estimation" begin
  bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
  b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))

  λ, β = 10.0f0, 0.01f0
  params = (; sf = bSF, SNRThresh = 5, minFreq = 80e3, recChannels = 1:2, frames = [1, 1], spectralLeakageCorrection = true,
            loader = AbstractBGDictLoader[SystemMatrixBGDictLoader(; file = bSF)], dictSize = 3, penalties = [L2(λ)], β)
  algorithm(; iterations = 200, kwargs...) = build(MPIRecoPlan("SinglePatchBGEstimation"; params..., iterations, kwargs...))

  # Without constraints: the normal equations of the joint problem, the weight of the concentration scaled with the
  # system matrix
  algo = algorithm(; enforceReal = false, enforcePositive = false)
  c = reconstruct(algo, b)
  S, D = ComplexF64.(algo.imaging.operator), ComplexF64.(algo.background.dictionary)
  N = size(S, 2)
  A = hcat(S, D)
  weights = [fill(λ * norm(S)^2 / N, N); fill(Float64(β), size(D, 2))]
  u = ComplexF64.(reshape(algo.pre(typeof(algo), b, algo.frequencies).data, :, 2))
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

  # The weights apply to the rows of both parts
  weighted = reconstruct(algorithm(; enforceReal = false, enforcePositive = false, weighting = RowNormWeightingParameters()), b)
  W = Diagonal(1 ./ sqrt.(sum(abs2, S, dims = 2)[:]))
  xw = ((W * A)' * (W * A) + Diagonal(weights)) \ ((W * A)' * (W * u))
  @test !isapprox(reshape(parent(weighted), :, 2), real(x[1:N, :]), rtol = 0.1)
  @test isapprox(reshape(parent(weighted), :, 2), real(xw[1:N, :]), rtol = 1e-2)

  @test_throws "Kaczmarz" reconstruct(algorithm(; solver = CGNRSpec()), b)
end
