@testset "single- and multi-channel in-memory reconstruction" begin
  bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
  b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))
  names = (:contrast, :x, :y, :z, :time)
  values = (1:1,
	    -27.375u"mm":1.25u"mm":11.375u"mm",
	    -11.375u"mm":1.25u"mm":27.375u"mm",
	    0.0u"mm":1.0u"mm":0.0u"mm",
	    0.0u"ms":0.6528u"ms":0.0u"ms")

  # standard reconstruction
  params = Dict{Symbol, Any}()
  params[:SNRThresh] = 5
  params[:frames] = 1:1
  params[:minFreq] = 80e3
  params[:recChannels] = 1:2
  params[:iterations] = 1
  params[:spectralLeakageCorrection] = true
  params[:sf] = bSF
  params[:reg] = [L2Regularization(0.0f0)]
  params[:solver] = Kaczmarz

  c1 = reconstruct("SinglePatch", b; params...)
  @test keys(TomoImages.dims(c1)) == names
  @test scanneraxes(c1, bSF, b) == values
  # the image lies in the space of its calibration, on the calibration grid
  @test TomoImages.space(c1) == MPICalibration(uuid(bSF))
  @test fov_center(geometry(c1)) ≈ 1000 .* calibFovCenter(bSF) && fov(geometry(c1)) ≈ 1000 .* calibFov(bSF)
  exportImage(joinpath(imgdir, "Reconstruction1.png"), Array(c1[1,:,:,1,1]))
  @test compareImg("Reconstruction1.png")

  if testDistributed
    db = DMPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"), worker = 1)
    c2 = reconstruct("SinglePatch", db; params...)
    @test isapprox(parent(c1), parent(c2))
  end
  
  # with interpolation
  params[:gridding] = SystemMatrixGriddingParameter(;gridsize=[100,100,1], fov = calibFov(bSF))
  c3 = reconstruct("SinglePatch", b; params...)
  @test keys(TomoImages.dims(c3)) == names
  @test scanneraxes(c3, bSF, b) == (values[1], -27.8u"mm":0.4u"mm":11.8u"mm", -11.8u"mm":0.4u"mm":27.8u"mm", values[4:5]...)
  exportImage(joinpath(imgdir, "Reconstruction3.png"), Array(c3[1,:,:,1,1]))
  @test compareImg("Reconstruction3.png")

  # with fov adpation and center shift
  params[:gridding] = SystemMatrixGriddingParameter(;gridsize=[50,50,1], fov = [0.04,0.04,1], center = [0.0,-0.01,0])
  c4 = reconstruct("SinglePatch", b; params...)
  @test keys(TomoImages.dims(c4)) == names
  # the grid is centered at `center` in the calibration (y shifted by -10 mm, z at 0); the scanner
  # adds the focus field position
  @test scanneraxes(c4, bSF, b) == (values[1], -27.6u"mm":0.8u"mm":11.6u"mm", -21.6u"mm":0.8u"mm":17.6u"mm", 0.0u"mm":1000.0u"mm":0.0u"mm", values[5])
  exportImage(joinpath(imgdir, "Reconstruction4.png"), Array(c4[1,:,:,1,1]))
  @test compareImg("Reconstruction4.png")

  params[:gridding] = SystemMatrixGriddingParameter(;gridsize=calibSize(bSF), fov = calibFov(bSF))

  # multi colored reconstruction (new interface)
  params[:sf] = MultiContrastFile([bSF,bSF])
  c5 = reconstruct("SinglePatch", b; params...)
  @test keys(TomoImages.dims(c5)) == names
  @test scanneraxes(c5, bSF, b) == (1:2,values[2:end]...)
  exportImage(joinpath(imgdir, "Reconstruction5a.png"), Array(c5[1,:,:,1,1]))
  @test compareImg("Reconstruction5a.png")
  exportImage(joinpath(imgdir, "Reconstruction5b.png"), Array(c5[2,:,:,1,1]))
  @test compareImg("Reconstruction5b.png")
#=
  # dict based reco
  r = defaultRecoParams()
  r[:measPath] = filepath(b)
  r[:SFPath] = filepath(bSF)
  r[:frames] =  1
  r[:minFreq] = 80e3
  r[:SNRThresh] = 4
  r[:lambd] = 0.001
  r[:iterations] = 1
  c6 = reconstruction(r)
  @test keys(TomoImages.dims(c6)) == names
  @test scanneraxes(c6, bSF, b) == values
  exportImage(joinpath(imgdir, "Reconstruction6.png"), Array(c6[1,:,:,1,1]))
  @test compareImg("Reconstruction6.png")
  =#

  params[:sf] = bSF
  params[:reg] = [L2Regularization(0.1f0)]
  params[:gridding] = SystemMatrixGriddingParameter(;gridsize=calibSize(bSF), fov = calibFov(bSF))
  # channel weighting
  params[:weightingParams] = ChannelWeightingParameters(channelWeights = [1.0, 1.0, 1.0])
  c7a = reconstruct("SinglePatch", b; params...)
  exportImage(joinpath(imgdir, "Reconstruction7a.png"), Array(c7a[1,:,:,1,1]))
  @test compareImg("Reconstruction7a.png")

  params[:weightingParams] = ChannelWeightingParameters(channelWeights = [1.0,0.001,1.0])
  c7b = reconstruct("SinglePatch", b; params...)
  exportImage(joinpath(imgdir, "Reconstruction7b.png"), Array(c7b[1,:,:,1,1]))
  @test compareImg("Reconstruction7b.png")

  params[:weightingParams] = ChannelWeightingParameters(channelWeights = [0.001,1.0,1.0])
  c7c = reconstruct("SinglePatch", b; params...)
  exportImage(joinpath(imgdir, "Reconstruction7c.png"), Array(c7c[1,:,:,1,1]))
  @test compareImg("Reconstruction7c.png")
  
  
  params[:weightingParams] = ChannelWeightingParameters(channelWeights = [1.0, 0.0, 1.0])
  c7d = reconstruct("SinglePatch", b; params...)
  params[:weightingParams] = NoWeightingParameters()
  params[:recChannels] = 1:1
  c7e = reconstruct("SinglePatch", b; params...)
  params[:recChannels] = 1:2
  @test isapprox(parent(c7d), parent(c7e))

  params[:weightingParams] = ChannelWeightingParameters(channelWeights = [0.0, 1.0, 1.0])
  c7f = reconstruct("SinglePatch", b; params...)
  params[:weightingParams] = NoWeightingParameters()
  params[:recChannels] = 2:2
  c7g = reconstruct("SinglePatch", b; params...)
  params[:recChannels] = 1:2
  @test isapprox(parent(c7f), parent(c7g))

  params[:weightingParams] = WhiteningWeightingParameters(whiteningMeas = bSF)
  c8 = reconstruct("SinglePatch", b; params...)
  exportImage(joinpath(imgdir, "Reconstruction8.png"), Array(c8[1,:,:,1,1]))
  @test compareImg("Reconstruction8.png")

  c9a = reconstruct("SinglePatch", b; params..., reg = [L2Regularization(0.0)], weightingParams = NoWeightingParameters())
  c9b = reconstruct("SinglePatch", b; params..., reg = [L2Regularization(0.0)], weightingParams = RowNormWeightingParameters())
  @test isapprox(parent(c9a), parent(c9b))

  c10a = reconstruct("SinglePatch", b; params..., reg = [L2Regularization(0.0)], weightingParams = WhiteningWeightingParameters(whiteningMeas = bSF))
  c10b = reconstruct("SinglePatch", b; params..., reg = [L2Regularization(0.0)], weightingParams = CompositeWeightingParameters([WhiteningWeightingParameters(whiteningMeas = bSF), RowNormWeightingParameters()]))
  c10c = reconstruct("SinglePatch", b; params..., reg = [L2Regularization(0.0)], weightingParams = CompositeWeightingParameters(map(ProcessResultCache, [WhiteningWeightingParameters(whiteningMeas = bSF), RowNormWeightingParameters()])))
  @test isapprox(parent(c9a), parent(c9b))
  @test isapprox(parent(c10b), parent(c10c))

  # Frequency Filtering
  params = Dict{Symbol, Any}()
  params[:SNRThresh] = 5
  params[:frames] = 1:1
  params[:minFreq] = 80e3
  params[:recChannels] = 1:2
  params[:iterations] = 1
  params[:spectralLeakageCorrection] = true
  params[:sf] = bSF
  params[:reg] = [L2Regularization(0.0f0)]
  params[:solver] = Kaczmarz

  freqs = filterFrequencies(bSF; minFreq = params[:minFreq], recChannels = params[:recChannels], SNRThresh = params[:SNRThresh])
  c11a = reconstruct("SinglePatch", b; params...)
  c11b = reconstruct("SinglePatch", b; params..., freqFilter = DirectSelectionFrequencyFilterParameters(freqIndices = freqs))
  @test isapprox(parent(c11a), parent(c11b))

  freq_components = map(f -> f[1], freqs)
  custom_freqs = vec([CartesianIndex{2}(i, j) for i in freq_components, j in rxNumChannels(bSF)])
  c11c = reconstruct("SinglePatch", b; params..., freqFilter = DirectSelectionFrequencyFilterParameters(freqIndices = custom_freqs))
  c11d = reconstruct("SinglePatch", b; params..., freqFilter = DirectSelectionFrequencyFilterParameters(freqIndices = freq_components))
  @test isapprox(parent(c11c), parent(c11d))

  # No given freqs should be same as normal SNR thresh
  freqFilter = CompositeFrequencyFilterParameters([
    DirectSelectionFrequencyFilterParameters(),
    SNRThresholdFrequencyFilterParameter(minFreq = params[:minFreq], SNRThresh = params[:SNRThresh], recChannels = params[:recChannels])
  ])
  c11e = reconstruct("SinglePatch", b; params..., freqFilter = freqFilter)
  @test isapprox(parent(c11a), parent(c11e))

  # Custom freqs should remove one channel
  custom_freqs = filter(f -> f[2] == 2, freqs)
  freqFilter = CompositeFrequencyFilterParameters([
    DirectSelectionFrequencyFilterParameters(freqIndices = custom_freqs),
    SNRThresholdFrequencyFilterParameter(minFreq = params[:minFreq], SNRThresh = params[:SNRThresh], recChannels = params[:recChannels])
  ])
  c11f = reconstruct("SinglePatch", b; params..., freqFilter = freqFilter)
  c11g = reconstruct("SinglePatch", b; params..., recChannels = 2:2)
  @test isapprox(parent(c11f), parent(c11g))
  
end
