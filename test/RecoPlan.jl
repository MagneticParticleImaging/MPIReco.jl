@testset "RecoPlan" begin
  @testset "Construction" begin
    bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
    b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))
    
    # standard reconstruction
    params = Dict{Symbol, Any}()
    params[:SNRThresh] = 5
    params[:frames] = 1:1
    params[:minFreq] = 80e3
    params[:recChannels] = 1:2
    params[:iterations] = 1
    params[:spectralLeakageCorrection] = true
    params[:sf] = bSF
    params[:penalties] = [L2(0.0f0)]
    params[:solver] = Kaczmarz

    plan = MPIRecoPlan("SinglePatch"; params...)
    algo = build(plan)
    @test algo isa SinglePatchReconstructionAlgorithm
    @test isapprox(parent(reconstruct(algo, b)), parent(reconstruct("SinglePatch", b; params...)))

    setAll!(plan, :weightingParams, WhiteningWeightingParameters(bSF, false))
    algo = build(plan)
    reconstruct(algo, b)
    @test !isnothing(algo.weights)
  end

  @testset "Storing Penalties and Constraints" begin
    function storeload(plan)
      io = IOBuffer()
      savePlan(io, plan; field_style = MPIRecoStyle())
      seekstart(io)
      return MPIReco.loadRecoPlan(io, getRecoPlanModules())
    end
    penalties = [L2(0.5), L1(0.1), TV(0.1), TV(0.2; dims = (:x, :y), iterationsTV = 5), L21(0.3; dims = :contrast),
                 Nuclear(0.1; dims = :contrast), LLR(0.1; block = (x = 4, y = 2), randshift = false), OnPart(:particles, L2(0.1)),
                 L2Regularization(0.5)]
    constraints = [RealProjection(), PositiveProjection(), OnPart((:particles, :background), PositiveProjection()), Projection(abs)]
    plan = MPIRecoPlan("SinglePatch"; penalties, constraints)
    loaded = storeload(plan)
    @test loaded.parameter.reco.penalties == penalties
    @test loaded.parameter.reco.constraints == constraints

    # Without constraints, which differs from the default
    setAll!(plan, :constraints, [])
    @test isempty(storeload(plan).parameter.reco.constraints)

    # An operator can't be stored
    setAll!(plan, :penalties, [Transformed(ones(2, 2), L1(0.1))])
    @test_throws ArgumentError storeload(plan)
  end

  @testset "Renamed Regularization Parameters" begin
    @test_throws "penalties" MPIRecoPlan("SinglePatch"; reg = [L2Regularization(0.1f0)])
    @test_throws "constraints" MPIRecoPlan("SinglePatch"; enforcePositive = false)
    # The hands-free reconstruction has this parameter
    @test MPIRecoPlan("SinglePatchHandsFree"; enforcePositive = false) isa RecoPlan
  end
end
