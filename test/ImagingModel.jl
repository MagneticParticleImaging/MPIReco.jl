using LinearAlgebra, Random

# The system matrix of a calibration with the rows multiplied by a factor, as a package with its own operators would add it
@parameter struct ScaledModelParameters <: AbstractImagingModelParameters
  sf::MPIFile
  factor::Float32
end
MPIReco.frequencies(params::ScaledModelParameters, algoT) = filterFrequencies(params.sf; SNRThresh = 5, minFreq = 80e3)
function (params::ScaledModelParameters)(::Type{<:AbstractMPIRecoAlgorithm}, freqs, solver)
  S, grid = getSF(params.sf, freqs, nothing, solver)
  return ImagingModel(params.factor * S; grid, space = MPICalibration(uuid(params.sf)), frequencies = freqs)
end

# A penalty whose dimensions are those of the grid
@parameter struct VoxelPenalty <: AbstractPenaltyParameters
  lambda::Float32
end
(params::VoxelPenalty)(::Type{<:AbstractMPIRecoAlgorithm}, model::ImagingModel) =
  isnothing(model.geometry) ? MPIReco.AbstractPenalty[] : [L2(params.lambda)]

@testset "Imaging Models" begin
  bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
  b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))
  params = (; frames = 1:1, iterations = 3, penalties = [L2(0.1f0)], spectralLeakageCorrection = true)
  c = reconstruct("SinglePatch", b; params..., sf = bSF, SNRThresh = 5, minFreq = 80e3)

  @testset "Problem of arrays" begin
    Random.seed!(1)
    S, x = randn(ComplexF32, 60, 24), rand(Float32, 24, 2)
    u = S * x
    solution = solve(MPIProblem(S, u), CGNRSpec(; iterations = 50))
    @test parent(solution) ≈ x
    # With a grid: the images in their domain
    grid = RegularGridPositions([3, 4, 1], [0.03, 0.04, 0.001], [0.0, 0.0, 0.0])
    model = ImagingModel(S; grid, space = MPIScanner())
    solution = solve(MPIProblem(model, u; frametime = 0.5), CGNRSpec(; iterations = 50))
    @test Tomograms.dims(solution) == (:x, :y, :z, :contrast, :time)
    @test size(solution) == (3, 4, 1, 2, 2)
    @test Tomograms.space(solution) == MPIScanner()
    @test Tomograms.axis(solution, :time) == [0.0, 0.5]
    @test reshape(parent(solution), :, 2) ≈ x
    @test MPIReco.project(model, parent(solution)) ≈ u

    @test_throws DimensionMismatch MPIProblem(S, u[1:end-1, :])
    @test_throws DimensionMismatch MPIProblem(S, u; weights = ones(Float32, 3))
    @test_throws DimensionMismatch ImagingModel(S[:, 1:13]; grid)
  end

  @testset "Model of another package" begin
    for solver in ("Kaczmarz", "CGNR")
      reference = reconstruct("SinglePatch", b; params..., sf = bSF, SNRThresh = 5, minFreq = 80e3, solver)
      scaled = reconstruct("SinglePatch", b; params..., model = ScaledModelParameters(bSF, 2.0f0), solver)
      @test 2 .* parent(scaled) ≈ parent(reference)
      @test geometry(scaled) == geometry(reference)
    end
  end

  @testset "Given system matrix" begin
    algo = build(MPIRecoPlan("SinglePatch"; params..., sf = bSF, SNRThresh = 5, minFreq = 80e3))
    (; operator, geometry, frequencies) = algo.imaging
    model = CustomSystemMatrixParameters(; S = operator, grid = geometry, freqs = frequencies)
    @test parent(reconstruct("SinglePatch", b; params..., model)) == parent(c)
    # The measurement as an array
    u = algo.pre(typeof(algo), b, frequencies).data
    @test parent(reconstruct(algo, u)) == parent(c)
  end

  @testset "Solvers without access to rows" begin
    S = randn(ComplexF32, 20, 10)
    op = ScaledMatrix(S, ones(Float32, 20))
    @test_throws "single rows" reconstruct("LowLevel", S * ones(ComplexF32, 10, 1); S = op)
  end

  @testset "Constraints" begin
    reco(; kwargs...) = parent(reconstruct("SinglePatch", b; params..., sf = bSF, SNRThresh = 5, minFreq = 80e3, kwargs...))
    @test all(>=(0), reco())
    @test any(<(0), reco(enforcePositive = false))
    @test reco(constraints = [PositiveProjection()]) == reco()
    @test reco(constraints = MPIReco.ConstraintTerm[]) == reco(enforceReal = false, enforcePositive = false)
    # Terms that depend on the model
    @test reco(penalties = VoxelPenalty(0.1f0)) == reco()
  end

  @testset "Arguments" begin
    algo = build(MPIRecoPlan("SinglePatch"; params..., sf = bSF, SNRThresh = 5, minFreq = 80e3))
    @test_throws "takes an MPIFile" reconstruct(algo, "1.mdf")
    @test_throws "takes an MPIFile" reconstruct(algo, [b, b])
    multi = MultiMPIFile([bSF])
    @test_throws "value per patch" reconstruct("MultiPatch", b; sf = multi, SNRThresh = 5, minFreq = 80e3,
                                               pre = CommonPreProcessingParameters(; frames = 1:1))
  end

  @testset "Interpolated background" begin
    empty = MPIFile(joinpath(datadir, "measurements", "20211226_204133_Background", "2.mdf"))
    freqs = [CartesianIndex(k, 1) for k in 100:120]
    corrected(; kwargs...) = CommonPreProcessingParameters(; tfCorrection = false, kwargs...)(IterativeReconstruction, empty, freqs).data
    bg = LinearInterpolatedExternalBackgroundCorrectionParameters(; emptyMeas = empty, bgFrames = 1:1, bgFramesPost = 5:5)
    reference = getMeasurementsFD(empty, false; frames = 1:5, frequencies = freqs, bgCorrection = false, tfCorrection = false)
    # The components are small compared with the strongest of the spectrum, which the rounding errors are relative to
    atol = 1e-6 * maximum(abs, getMeasurementsFD(empty, false; frames = 1:1, bgCorrection = false, tfCorrection = false))
    background = stack([(1 - a) .* reference[:, :, 1] .+ a .* reference[:, :, 5] for a in 0:0.25:1])
    @test corrected(; frames = 1:5, measBGCorrection = bg) ≈ reference .- background atol = atol
    # Averages of two frames lie between them
    averaged = cat(sum(reference[:, :, 1:2] .- background[:, :, 1:2], dims = 3), sum(reference[:, :, 3:4] .- background[:, :, 3:4], dims = 3); dims = 3) ./ 2
    @test corrected(; frames = 1:4, numAverages = 2, measBGCorrection = bg) ≈ averaged atol = atol
    # One background for all frames
    bg = SimpleExternalBackgroundCorrectionParameters(; emptyMeas = empty, bgFrames = 4:5)
    @test corrected(; frames = 1:5, measBGCorrection = bg) ≈ reference .- sum(reference[:, :, 4:5], dims = 3) ./ 2 atol = atol
  end

  @testset "Hands-free" begin
    handsfree = (; frames = 1:1, spectralLeakageCorrection = true, sf = bSF, SNRThresh = 5, minFreq = 80e3)
    x = reconstruct("SinglePatchHandsFree", b; handsfree...)
    @test size(x) == size(c)
    @test geometry(x) == geometry(c)
    @test maximum(x) > 0
    weighted = reconstruct("SinglePatchHandsFree", b; handsfree..., weighting = WhiteningWeightingParameters(whiteningMeas = bSF))
    @test all(isfinite, weighted)
    @test !(parent(weighted) ≈ parent(x))
  end

  @testset "Whitening" begin
    algo(sf, weighting; kwargs...) = build(MPIRecoPlan("SinglePatch"; params..., sf, SNRThresh = 5, minFreq = 80e3, weighting, kwargs...))
    # The background measurements of the calibration are also the background frames of its file
    whitening = algo(bSF, WhiteningWeightingParameters(; whiteningMeas = bSF, tfCorrection = false))
    fromsf = algo(bSF, SystemMatrixWhiteningWeightingParameters(; tfCorrection = false))
    @test length(fromsf.weights) == size(fromsf.imaging.operator, 1)
    @test maximum(fromsf.weights) == 1
    @test fromsf.weights ≈ whitening.weights rtol = 1e-3
    @test parent(reconstruct(fromsf, b)) ≈ parent(reconstruct(whitening, b)) rtol = 1e-2

    # The weights of each patch are those of its frequency components
    files = MultiMPIFile(joinpath.(datadir, "measurements", "20211226_203916_MultiPatch", ["1.mdf", "2.mdf", "3.mdf", "4.mdf"]))
    multi = build(MPIRecoPlan("MultiPatch"; frames = [1], iterations = 1, penalties = [L2(0.1f0)], sf = MultiMPIFile([bSF]), SNRThresh = 5, minFreq = 80e3,
                              tfCorrection = false, weighting = SystemMatrixWhiteningWeightingParameters(; tfCorrection = false)))
    measurement = multi.pre(multi, files)
    @test multi.weighting(multi, multi.model(multi, measurement), measurement) == repeat(vec(fromsf.weights), 4)
  end

  @testset "Background frames" begin
    # A file with 10 background frames before 10 foreground frames
    file = MPIFile(joinpath(datadir, "measurements", "20211226_203850_HeadScanner", "1.mdf"))
    freqs = [CartesianIndex(k, 1) for k in 1:20]
    load(; kwargs...) = CommonPreProcessingParameters(; tfCorrection = false, numPeriodAverages = 65, kwargs...)(IterativeReconstruction, file, freqs).data
    all = load(; neglectBGFrames = false)
    @test size(all, 3) == 20
    @test load() == all[:, :, 11:20]
    @test load(; frames = 1:1) == all[:, :, 11:11]
    @test load(; frames = 1:1, neglectBGFrames = false) == all[:, :, 1:1]
  end

  @testset "Real and imaginary parts" begin
    # The image is real, so both forms have the same solution
    for (plan, kwargs) in (("SinglePatch", (;)), ("SinglePatchSparse", (; sparseTrafo = "DCT-IV", redFactor = 0.3))),
        weighting in (NoWeightingParameters(), WhiteningWeightingParameters(whiteningMeas = bSF))
      reco(; kwargs2...) = parent(reconstruct(plan, b; params..., kwargs..., sf = bSF, SNRThresh = 5, minFreq = 80e3, weighting, kwargs2...))
      fista = (; solver = "FISTA", iterations = 2000, penalties = [L2(1f0)])
      @test reco(; fista..., loadasreal = true) ≈ reco(; fista...) rtol = 1e-2
      # Without constraints, both solvers reach the minimum of the same problem
      tikhonov = (; loadasreal = true, penalties = [L2(1f0)], constraints = MPIReco.ConstraintTerm[])
      @test reco(; tikhonov..., solver = "Kaczmarz", iterations = 500) ≈ reco(; tikhonov..., solver = "CGNR", iterations = 500) rtol = 1e-2
    end
  end

  @testset "Frequency selection" begin
    select(freqIndices) = DirectSelectionFrequencyFilterParameters(; freqIndices)(IterativeReconstruction, bSF)
    @test select([100, 101]) == [CartesianIndex(k, channel) for channel in 1:rxNumChannels(bSF) for k in (100, 101)]
    @test select([CartesianIndex(100, 2)]) == [CartesianIndex(100, 2)]
  end

  @testset "Period grouping" begin
    # The mean of every 65 periods, and the resulting 100 periods as one period
    file = MPIFile(joinpath(datadir, "measurements", "20211226_203850_HeadScanner", "1.mdf"))
    pre = CommonPreProcessingParameters(; frames = 1:1, numPeriodGrouping = 100, numPeriodAverages = 65, tfCorrection = false)
    grouped = pre(IterativeReconstruction, file).data
    periods = getMeasurements(file; frames = 1:1, bgCorrection = false, tfCorrection = false)
    samples, channels = size(periods, 1), size(periods, 2)
    averaged = sum(reshape(periods, samples, channels, 65, 100), dims = 3) ./ 65
    long = reshape(permutedims(averaged, (1, 4, 2, 3)), samples * 100, channels)
    @test size(grouped) == (div(samples * 100, 2) + 1, channels, 1, 1)
    @test reshape(grouped, :, channels) ≈ MPIReco.rfft(long, 1)
  end
end
