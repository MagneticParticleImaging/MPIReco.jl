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
    params[:solver] = KaczmarzSpec(; normalizeReg = SystemMatrixBasedNormalization())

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
    plan = MPIRecoPlan("SinglePatch"; sf = bSF, SNRThresh = 5, minFreq = 80e3, frames = 1:1, penalties = [L2(0.1f0)])
    function reco(options...)
      setAll!(plan; options...)
      return parent(reconstruct(build(plan), b))
    end
    options = [:solver => CGNRSpec(), :iterations => 4, :relTol => 0.5f0]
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
    penalties = MPIReco.PenaltyTerm[L2(0.5), L1(0.1), TV(0.1), TV(0.2; dims = (:x, :y), iterationsTV = 5), L21(0.3; dims = :contrast),
                 Nuclear(0.1; dims = :contrast), LLR(0.1; block = (x = 4, y = 2), randshift = false), OnPart(:particles, L2(0.1))]
    terms = [RealProjection(), PositiveProjection(), OnPart((:particles, :background), PositiveProjection())]
    regularization(plan) = storeload(plan).reco.regParams
    plan = MPIRecoPlan("SinglePatch"; penalties, constraints = MPIReco.ConstraintTerm[terms...])
    @test regularization(plan).penalties == penalties
    @test regularization(plan).constraints == terms

    # The constraints by their names
    plan = MPIRecoPlan("SinglePatch"; penalties = [L2(0.5)], enforcePositive = false)
    @test regularization(plan).penalties == [L2(0.5)]
    @test regularization(plan).constraints.enforcePositive == false
    plan = MPIRecoPlan("SinglePatch"; penalties = MPIReco.AbstractPenalty[])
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
    # every plan of MPIReco has a form, and its settings with choices start with one of them
    names = first.(splitext.(filter(endswith(".toml"), readdir(MPIReco.DEFAULT_PLANS_PATH))))
    @test issubset(names, getproperty.(MPIRecoForms(), :name))
    for name in names
      form = MPIRecoForm(name)
      @test all(e -> isempty(e.choices) || e.key == :sparseTrafo || !isnothing(AbstractImageReconstruction.choice(form, e.key)), form)
      @test all(e -> !isnothing(e.help), form)
    end
    form = MPIRecoForm("SinglePatch"; solver = "ADMM", iterations = 7, rho = 0.2, weighting = "channels", tfCorrection = true)
    @test RecoPlan(form).reco.solver.normalizeReg isa SystemMatrixBasedNormalization
    @test build(RecoPlan(form).reco.solver) == ADMMSpec(; iterations = 7, rho = 0.2, normalizeReg = SystemMatrixBasedNormalization())
    @test RecoPlan(form).pre.tfCorrection == RecoPlan(form).model.tfCorrection == true
    form = MPIRecoForm("SinglePatchTwoStep"; highIterations = 3, lowPenalties = [L2(0.1)], SNRThresh = 2)
    @test RecoPlan(form).high.reco.solver.iterations == 3 && ismissing(RecoPlan(form).low.reco.solver.iterations)
    @test RecoPlan(form).high.model.freqFilter.SNRThresh == RecoPlan(form).low.model.freqFilter.SNRThresh == 2
    @test occursin("Solver", sprint(show, MIME"text/plain"(), MPIReco.help("SinglePatch", :solver)))
    @test testplans(MPI())
    # the shorthands for forms
    mktempdir() do dir
      form = RecoForm(MPIRecoPlan("SinglePatch"), [FormEntry(:iterations, "reco.solver.iterations")]; label = "Own")
      saveForm(joinpath(dir, "ownform.toml"), form, MPI())
      addplans!(MPI(), dir)
      @test "ownform" in getproperty.(MPIRecoForms(), :name)
      @test MPIRecoForm("ownform"; iterations = 3).iterations == 3
      filter!(!=(normpath(dir)), AbstractImageReconstruction.registry(MPI()).paths)
    end
    @test occursin("version = \"0.1.0\"", sprint(savePlan, MPIRecoPlan("SinglePatch")))
  end
end
