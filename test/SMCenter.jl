@testset "System Matrix Center" begin
  # The centers of the drive field in the grid. 8.mdf has its background subtracted twice.
  for (file, center) in (("9.mdf", [9, 10, 1]), ("10.mdf", [22, 23, 1]), ("11.mdf", [22, 10, 1]))
    @test findCenterOfDfFov(MPIFile(joinpath(datadir, "calibrations", file))) == center
  end
end
