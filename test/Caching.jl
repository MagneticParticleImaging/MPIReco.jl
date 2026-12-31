@testset "Plan Caching" begin
  emptycaches!(MPI())
  @test isempty(MPIReco.PLANS.plans)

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
  params[:penalties] = [L2(0.0f0)]
  params[:solver] = "Kaczmarz"

  # No caching
  reconstruct("SinglePatch", b; cache = false, params...)
  @test isempty(MPIReco.PLANS.plans)

  # Default is caching
  reconstruct("SinglePatch", b; params...)
  @test !isempty(MPIReco.PLANS.plans)

  # Cache clearing (Kinda hacky because the testset depends on this already)
  emptycaches!(MPI())
  @test isempty(MPIReco.PLANS.plans)

  # Test that repeated reconstructions result in same result
  c1 = reconstruct("SinglePatch", b; params...)
  c2 = reconstruct("SinglePatch", b; params...)
  @test isapprox(parent(c1), parent(c2))
  # Test changed reconstructions don't result in same result
  c1 = reconstruct("SinglePatch", b; params..., SNRThresh = 5)
  c2 = reconstruct("SinglePatch", b; params..., SNRThresh = 2)
  @test !isapprox(parent(c1), parent(c2))
  # Including weights
  plan = RecoPlan(MPIRecoForm("SinglePatch"; params...))
  setAll!(plan, :weighting, ChannelWeightingParameters([0.4, 0.2]))
  algo = build(plan)
  c1 = reconstruct(algo, b)
  c2 = reconstruct(algo, b)
  @test isapprox(parent(c1), parent(c2))
end

# Counts the steps that a reconstruction runs by their debug messages
struct StepCounter <: AbstractLogger
  counts::Dict{String, Int}
end
Logging.min_enabled_level(::StepCounter) = Logging.Debug
Logging.shouldlog(::StepCounter, level, _module, group, id) = parentmodule(_module) === MPIReco || _module === MPIReco
function Logging.handle_message(logger::StepCounter, level, message, args...; kwargs...)
  logger.counts[string(message)] = get(logger.counts, string(message), 0) + 1
  return nothing
end
function countsteps(f)
  logger = StepCounter(Dict{String, Int}())
  result = with_logger(f, logger)
  return result, step -> sum(n for (message, n) in logger.counts if startswith(message, step); init = 0)
end

@testset "Reuse of steps between algorithms of a plan" begin
  sf = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
  files = joinpath.(datadir, "measurements", "20211226_203916_MultiPatch", ["1.mdf", "2.mdf", "3.mdf", "4.mdf"])
  b = MPIFile(first(files))
  params = (; sf, SNRThresh = 5, frames = [1], minFreq = 80e3, recChannels = 1:2, iterations = 1,
              penalties = [L2(0.1f0)])

  @testset "Solver parameters" begin
    plan = MPIRecoPlan("SinglePatch"; params...)
    run() = countsteps(() -> reconstruct(build(plan), b))
    c1, steps = run()
    @test steps("Loading the measurement") == 1
    @test steps("Loading the system matrix") == 1

    # The options of a solver are set with it. Kaczmarz has another layout of the system matrix than CGNR, and CGNR the same as FISTA
    changes = (:penalties => [L2(0.5f0)], :iterations => 3, :enforcePositive => false,
               :solver => CGNRSpec(; iterations = 3, normalizeReg = SystemMatrixBasedNormalization()), :solver => FISTASpec(; iterations = 3, normalizeReg = SystemMatrixBasedNormalization()))
    for (name, value) in changes
      setAll!(plan, name, value)
      c2, steps = run()
      @test steps("Solving") == 1
      @test steps("Loading the measurement") == 0
      @test steps("Loading the system matrix") == (value isa CGNRSpec)
      # a reused step gives the same image as a new plan
      fresh = MPIRecoPlan("SinglePatch"; params..., Iterators.takewhile(!=(name => value), changes)..., name => value)
      @test parent(c2) ≈ parent(reconstruct(build(fresh), b))
    end
  end

  @testset "Parameters of a step" begin
    plan = MPIRecoPlan("SinglePatch"; params...)
    reconstruct(build(plan), b)
    setAll!(plan, :SNRThresh, 2)
    _, steps = countsteps(() -> reconstruct(build(plan), b))
    @test steps("Loading the measurement") == 1
    @test steps("Loading the system matrix") == 1
    # another measurement
    _, steps = countsteps(() -> reconstruct(build(plan), MPIFile(files[2])))
    @test steps("Loading the measurement") == 1
    @test steps("Loading the system matrix") == 0
  end

  @testset "Other frequencies of the same number" begin
    plan = MPIRecoPlan("SinglePatch"; params..., solver = CGNRSpec(; normalizeReg = SystemMatrixBasedNormalization()), arrayType = JLArray)
    frequencies = build(plan).frequencies
    halves = (frequencies[1:end÷2], frequencies[end-end÷2+1:end])
    first_, second = map(halves) do freqIndices
      setAll!(plan, :freqFilter, DirectSelectionFrequencyFilterParameters(; freqIndices))
      build(plan).imaging
    end
    @test size(first_.operator) == size(second.operator)
    @test Array(first_.operator) != Array(second.operator)
    @test second.frequencies == halves[2]
  end

  @testset "Multi-patch" begin
    plan = MPIRecoPlan("MultiPatch"; params..., sf = MultiMPIFile([filepath(sf)]), tfCorrection = false)
    data = MultiMPIFile(files)
    reconstruct(build(plan), data)
    setAll!(plan, :penalties, [L2(0.5f0)])
    _, steps = countsteps(() -> reconstruct(build(plan), data))
    @test steps("Solving") == 1
    @test steps("Loading the multi-patch measurement") == 0
    @test steps("Building the multi-patch operator") == 0
  end

  @testset "Copy on a device" begin
    plan = MPIRecoPlan("SinglePatch"; params..., solver = CGNRSpec(; normalizeReg = SystemMatrixBasedNormalization()), arrayType = JLArray)
    algo, steps = countsteps(() -> build(plan))
    @test steps("Moving the system matrix") == 1
    setAll!(plan, :penalties, [L2(0.5f0)])
    algo2, steps = countsteps(() -> build(plan))
    @test steps("Moving the system matrix") == 0
    @test algo2.imaging.operator === algo.imaging.operator
    setAll!(plan, :SNRThresh, 2)
    algo3, steps = countsteps(() -> build(plan))
    @test steps("Moving the system matrix") == 1
    @test size(algo3.imaging.operator) != size(algo.imaging.operator)
    # an algorithm in host memory takes the matrix of the host, and the copy stays
    setAll!(plan, :arrayType, Array)
    algo4, steps = countsteps(() -> build(plan))
    @test steps("Moving the system matrix") == steps("Loading the system matrix") == 0
    @test algo4.imaging.operator isa Array
    @test Array(algo3.imaging.operator) == algo4.imaging.operator
  end
end
