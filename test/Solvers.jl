using MPIReco

@testset "Different Solver Reconstructions" begin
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
  params[:spectralLeakageCorrection] = true
  params[:sf] = bSF
  params[:gridding] = SystemMatrixGriddingParameter(;gridsize=calibSize(bSF), fov = calibFov(bSF))
  params[:weighting] = WhiteningWeightingParameters(whiteningMeas = bSF)


  params[:iterations] = 100

  for solver in ["Kaczmarz", "CGNR", "FISTA", "OptISTA", "POGM"] # , "ADMM", "SplitBregman"]
    params[:solver] = solver
    # The reference images of the proximal gradient methods were made with twice the weight
    params[:penalties] = [L2(solver in ("FISTA", "OptISTA", "POGM") ? 0.2f0 : 0.1f0)]
    c = reconstruct("SinglePatch", b; params...)
    @test Tomograms.dims(c) == names
    @test sameaxes(scanneraxes(c, bSF, b), values)
    exportImage(joinpath(imgdir, "Solver_$solver.png"), Array(c[1,:,:,1,1]))
    @test compareImg("Solver_$solver.png")
  end

  # The direct solvers against a converged iterative one
  params[:penalties] = [L2(0.1f0)]
  params[:enforceReal] = false
  params[:enforcePositive] = false
  params[:iterations] = 500
  reference = parent(reconstruct("SinglePatch", b; params..., solver = "CGNR"))
  @test isapprox(parent(reconstruct("SinglePatch", b; params..., solver = "PseudoInverse")), reference, rtol = 0.01)
end
