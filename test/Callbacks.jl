@testset "Callbacks" begin

  bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
  b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf"))
  params = Dict{Symbol, Any}()
  params[:SNRThresh] = 5
  params[:frames] = 1:1
  params[:minFreq] = 80e3
  params[:recChannels] = 1:2
  params[:iterations] = 2
  params[:spectralLeakageCorrection] = true
  params[:sf] = bSF
  params[:penalties] = [L2(0.0f0)]
  params[:solver] = Kaczmarz
  
    
  reconstruct("SinglePatch", b; params...) do solver, frame, iteration
    @test solver isa params[:solver]
    @test frame == 1
  end

  params[:frames] = [1, 1, 1]
  cb = StoreSolutionPerFrameCallback()
  c = reconstruct(cb, "SinglePatch", b; params...)
  @test length(cb.solutions) == length(params[:frames])
  @test map(length, cb.solutions) == fill(params[:iterations], 3) .+ 1
  @test all(map(solutions -> iszero(solutions[1]), cb.solutions))
  @test all(map(solutions -> isapprox(solutions[end], vec(c[1, :, :, :, 1])), cb.solutions))

  ref = reshape(parent(c[1, :, :, :, :]), :, 3)
  cb = CompareSolutionPerFrameCallback(ref)
  c2 = reconstruct(cb, "SinglePatch", b; params...)
  @test length(cb.results) == length(params[:frames])

  # A vector of callbacks, with the index of the frame
  frames = Int64[]
  cb = StoreSolutionPerFrameCallback()
  c3 = reconstruct("SinglePatch", b; params..., callbacks = [cb, (solver, frame, iteration) -> push!(frames, frame)])
  @test length(cb.solutions) == length(params[:frames])
  @test frames == repeat(1:3, inner = params[:iterations] + 1)

  # All frames share one solver
  solvers = Set{UInt64}()
  reconstruct((solver, frame, iteration) -> push!(solvers, objectid(solver)), "SinglePatch", b; params...)
  @test length(solvers) == 1
end
