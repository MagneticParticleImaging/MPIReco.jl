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
    @test algo isa IterativeReconstruction
    @test isapprox(parent(reconstruct(algo, b)), parent(reconstruct("SinglePatch", b; params...)))

    setAll!(plan, :weighting, WhiteningWeightingParameters(bSF, false))
    algo = build(plan)
    reconstruct(algo, b)
    @test !isnothing(algo.weights)
  end

  @testset "Order of solver options" begin
    bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
    b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))
    plan = MPIRecoPlan("SinglePatch"; sf = bSF, SNRThresh = 5, minFreq = 80e3, frames = 1:1, penalties = L2(0.1f0))
    function reco(options...)
      foreach(option -> setAll!(plan, option...), options)
      return parent(reconstruct(build(plan), b))
    end
    options = [:solver => CGNR, :iterations => 4, :relTol => 0.5f0]
    expected = reco(options...)
    @test expected == reco(reverse(options)...)
    # The option has an effect
    @test expected != reco(:relTol => 1f-6)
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
    terms = [RealProjection(), PositiveProjection(), OnPart((:particles, :background), PositiveProjection()), Projection(abs)]
    regularization(plan) = storeload(plan).parameter.solverParams.regParams
    plan = MPIRecoPlan("SinglePatch"; penalties, constraints = CustomConstraintParameters(terms))
    @test regularization(plan).penalties == penalties
    @test regularization(plan).constraints.terms == terms

    # A single penalty, and the constraints by their names
    plan = MPIRecoPlan("SinglePatch"; penalties = L2(0.5), enforcePositive = false)
    @test regularization(plan).penalties == L2(0.5)
    @test regularization(plan).constraints.enforcePositive == false
    plan = MPIRecoPlan("SinglePatch"; penalties = [])
    @test isempty(regularization(plan).penalties)

    # An operator can't be stored
    setAll!(plan, :penalties, [Transformed(ones(2, 2), L1(0.1))])
    @test_throws ArgumentError storeload(plan)
  end

  @testset "Plans" begin
    for name in getRecoPlanList()
      @test MPIRecoPlan(replace(name, ".toml" => "")) isa RecoPlan
    end
  end
end
