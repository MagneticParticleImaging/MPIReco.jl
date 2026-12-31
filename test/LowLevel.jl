@testset "LowLevel" begin
  
  @testset "Single-Patch" begin
    bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
    b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))
    params = Dict{Symbol, Any}()
    params[:SNRThresh] = 5
    params[:frames] = 1:1
    params[:minFreq] = 80e3
    params[:recChannels] = 1:2
    params[:iterations] = 1
    params[:spectralLeakageCorrection] = true
    params[:sf] = bSF
    params[:penalties] = [L2(0.0f0)]
    params[:solver] = "Kaczmarz"

    # No weighting
    high = build(MPIRecoForm("SinglePatch"; params...))
    cHigh = reconstruct(high, b)
    
    S = high.imaging.operator
    u = high.pre(typeof(high), b, high.frequencies).data
    cLow = reconstruct("LowLevel", u; S = S, iterations = params[:iterations], penalties = params[:penalties], solver = params[:solver])
    
    cLow = reshape(cLow, size(cHigh))
    @test isapprox(parent(cHigh), cLow)

    # Weighted
    params[:weighting] = WhiteningWeightingParameters(whiteningMeas = bSF)
    high = build(MPIRecoForm("SinglePatch"; params...))
    cHigh = reconstruct(high, b)
    
    S = high.imaging.operator
    u = high.pre(typeof(high), b, high.frequencies).data
    weights = high.weights
    cLow = reconstruct("LowLevel", u; S = S, iterations = params[:iterations], penalties = params[:penalties], solver = params[:solver], weights = weights)
    
    cLow = reshape(cLow, size(cHigh))
    @test isapprox(parent(cHigh), cLow)
  end

    @testset "Single-Patch Sparse" begin
    bSF = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
    b = MPIFile(joinpath(datadir, "measurements","20211226_204612_Dice", "1.mdf"))
    redFactor = 0.01
    params = Dict{Symbol, Any}()
    params[:SNRThresh] = 2
    params[:frames] = 1:100
    params[:minFreq] = 80e3
    params[:recChannels] = 1:2
    params[:iterations] = 3
    params[:spectralLeakageCorrection] = false
    params[:sf] = bSF
    params[:penalties] = [L2(0.1f0)]
    params[:numAverages] = 100
    params[:solver] = "Kaczmarz"
    params[:redFactor] = redFactor

    # No weighting
    high = build(MPIRecoForm("SinglePatchSparse"; params..., sparseTrafo = "FFT", useDFFoV = false))
    cHigh = reconstruct(high, b)
    
    S = high.imaging.operator
    u = high.pre(typeof(high), b, high.frequencies).data
    op = high.imaging.basis
    cLow = reconstruct("LowLevel", u; S = S, op = op, iterations = params[:iterations], penalties = params[:penalties], solver = params[:solver])
    
    cLow = reshape(cLow, size(cHigh))
    @test isapprox(parent(cHigh), cLow)

    # Weighted
    params[:weighting] = WhiteningWeightingParameters(whiteningMeas = bSF)
    high = build(MPIRecoForm("SinglePatchSparse"; params..., sparseTrafo = "FFT", useDFFoV = false))
    cHigh = reconstruct(high, b)
    
    S = high.imaging.operator
    u = high.pre(typeof(high), b, high.frequencies).data
    op = high.imaging.basis
    weights = high.weights
    cLow = reconstruct("LowLevel", u; S = S, op = op, iterations = params[:iterations], penalties = params[:penalties], solver = params[:solver], weights = weights)
    
    cLow = reshape(cLow, size(cHigh))
    @test isapprox(parent(cHigh), cLow)
  end

  @testset "Multi-Patch" begin
    bSF = MultiMPIFile([joinpath(datadir, "calibrations", "12.mdf")])
    dirs = ["1.mdf", "2.mdf", "3.mdf", "4.mdf"]
    b = MultiMPIFile(joinpath.(datadir, "measurements", "20211226_203916_MultiPatch", dirs))
    params = Dict{Symbol, Any}()
    params[:SNRThresh] = 5
    params[:frames] = [1]
    params[:minFreq] = 80e3
    params[:recChannels] = 1:2
    params[:iterations] = 1
    params[:spectralLeakageCorrection] = false
    params[:sf] = bSF
    params[:penalties] = [L2(0.0f0)]
    params[:tfCorrection] = false
    params[:solver] = "Kaczmarz"

    # No weighting
    high = build(MPIRecoForm("MultiPatch"; params...))
    cHigh = reconstruct(high, b)
    
    # The model of several patches depends on the measurement and is built in each run
    S = copy(high.model(high, high.pre(high, b)).operator)
    u = high.pre(typeof(high), b, high.frequencies).data
    cLow = reconstruct("LowLevel", u; S = S, iterations = params[:iterations], penalties = params[:penalties], solver = params[:solver])
    
    cLow = reshape(cLow, size(cHigh))
    @test isapprox(parent(cHigh), cLow)

    # Weighted
    params[:weighting] = RowNormWeightingParameters()
    high = build(MPIRecoForm("MultiPatch"; params...))
    cHigh = reconstruct(high, b)
    
    measurement = high.pre(high, b)
    model = high.model(high, measurement)
    S = copy(model.operator)
    u = high.pre(typeof(high), b, high.frequencies).data
    weights = high.weighting(high, model, measurement)
    cLow = reconstruct("LowLevel", u; S = S, iterations = params[:iterations], penalties = params[:penalties], solver = params[:solver], weights = weights)
    
    cLow = reshape(cLow, size(cHigh))
    @test isapprox(parent(cHigh), cLow)
  end

end