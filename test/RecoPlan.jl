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

  @testset "Grid of the calibration" begin
    sf = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
    plan = MPIRecoPlan("SinglePatch"; sf, SNRThresh = 5, minFreq = 80e3)
    model(gridding) = build(setAll!(plan, :gridding, gridding)).imaging
    reference = model(NoGridding())
    for gridding in (SystemMatrixGriddingParameter(), RecoPlan(SystemMatrixGriddingParameter),
                     SystemMatrixGriddingParameter(sf))
      @test model(gridding).geometry == reference.geometry
      @test model(gridding).operator == reference.operator
    end
    # a value that is set, the others are those of the calibration
    coarse = model(SystemMatrixGriddingParameter(; gridsize = [22, 22, 1])).geometry
    @test size(coarse) == (22, 22, 1)
    @test collect(size(coarse) .* spacing(coarse)) ≈ collect(size(reference.geometry) .* spacing(reference.geometry))
    # stored and loaded
    plan = MPIRecoPlan("SinglePatch"; gridsize = [22, 22, 1])
    loaded = loadPlan(IOBuffer(sprint(savePlan, plan)), MPI())
    @test loaded.model.gridding.gridsize == [22, 22, 1]
  end

  @testset "Storing Penalties and Constraints" begin
    function storeload(plan)
      io = IOBuffer()
      savePlan(io, plan)
      seekstart(io)
      return loadPlan(io, MPI())
    end
    penalties = [L2(0.5), L1(0.1), TV(0.1), TV(0.2; dims = (:x, :y), iterationsTV = 5), L21(0.3; dims = :contrast),
                 Nuclear(0.1; dims = :contrast), LLR(0.1; block = (x = 4, y = 2), randshift = false), OnPart(:particles, L2(0.1))]
    terms = [RealProjection(), PositiveProjection(), OnPart((:particles, :background), PositiveProjection())]
    regularization(plan) = storeload(plan).reco.regParams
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
    # Nor a regularization of RegularizedLeastSquares
    setAll!(plan, :penalties, [L2Regularization(0.5)])
    @test_throws ArgumentError storeload(plan)
  end

  @testset "Plans" begin
    for name in MPIRecoPlans()
      @test MPIRecoPlan(name) isa RecoPlan
    end
    @test testplans(MPI())
    # the shorthands for forms
    mktempdir() do dir
      form = RecoForm(MPIRecoPlan("SinglePatch"), [FormEntry(:iterations, "reco.iterations")]; label = "Own")
      saveForm(joinpath(dir, "ownform.toml"), form, MPI())
      addplans!(MPI(), dir)
      @test "ownform" in getproperty.(MPIRecoForms(), :name)
      @test MPIRecoForm("ownform"; iterations = 3).iterations == 3
      filter!(!=(normpath(dir)), AbstractImageReconstruction.registry(MPI()).paths)
    end
    @test occursin("version = \"0.1.0\"", sprint(savePlan, MPIRecoPlan("SinglePatch")))
  end
end
