# # Add a Reconstruction Algorithm
#
# A new algorithm is needed if the steps run in a different order than in
# [`IterativeReconstruction`](@ref), or if new steps are added before or after them. As an example,
# this guide adds a step after the reconstruction. The values of an image are relative to the
# concentration of the calibration sample, and the step converts them to a concentration.

using MPIReco
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Writing the algorithm
#
# The algorithm holds an iterative reconstruction and the concentration of the sample. The types
# are defined in a module, as they would be in a package, because stored plans refer to types by
# their module:

module ConcentrationReconstructions

using MPIReco
using MPIReco.Tomograms: Tomogram, meta
export ConcentrationReconstruction

@reconstruction struct ConcentrationReconstruction{R<:IterativeReconstruction} <: AbstractMPIRecoAlgorithm
  reconstruction::R
  concentration::Float64
end

function AbstractImageReconstruction.perform(algo::ConcentrationReconstruction, data::MPIFile)
  x = reconstruct(algo.reconstruction, data)
  return Tomogram(Float32(algo.concentration) .* parent(x), x.domain; meta=meta(x))
end

end
using .ConcentrationReconstructions

# The two parts are
#
# - **the algorithm**, declared with `@reconstruction` of AbstractImageReconstruction.jl. Its fields
#   are its steps and settings, here the inner reconstruction, which reads the system matrix once
#   when it is constructed, and the concentration.
# - **the method `perform`**, which runs the steps for a measurement and returns the image.
#   `reconstruct(algo, data)` calls it.
#
# ## Reconstructing with the algorithm
#
# The calibration stores the concentration of its sample in mol/L. The conversion assumes that the
# sample filled one voxel:

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
concentration = only(tracerConcentration(sf))
freqFilter = SNRThresholdFrequencyFilterParameter(; minFreq=80e3, recChannels=1:2, SNRThresh=2)
reconstruction = IterativeReconstruction(; pre=CommonPreProcessingParameters(; frames=1:10, numAverages=10),
                                         model=DenseSystemMatrixParameters(; sf, freqFilter),
                                         reco=LeastSquaresSolverParameter(;
                                           solver=KaczmarzSpec(; iterations=3, normalizeReg=SystemMatrixBasedNormalization()),
                                           regParams=RegularizationParameters(; penalties=[L2(0.1f0)])))
algo = ConcentrationReconstruction(; reconstruction, concentration)
x = reconstruct(algo, measurement)

fig = images_figure([("concentration", x)]; label="concentration (mol/L)", size_per=320) #hide
save("own_algorithm.png", fig) #hide
nothing #hide
# ![Reconstruction in units of a concentration](own_algorithm.png)

# The image shows the dots of the phantom, with values in mol/L.
#
# ## Calling the algorithm by name
#
# A plan contains the structure of the algorithm. `RecoPlan(T)` creates an empty plan for the type
# `T`, and the inner reconstruction is taken from the plan `"SinglePatch"`. To call the algorithm by
# name, register the module, so that plan files can name its types, then store the plan in a folder
# and register the folder:

plan = RecoPlan(ConcentrationReconstruction; reconstruction=MPIRecoPlan("SinglePatch"))

addmodule!(MPI(), ConcentrationReconstructions)
dir = mktempdir()
savePlan(joinpath(dir, "Concentration.toml"), plan)
addplans!(MPI(), dir)
x2 = reconstruct("Concentration", measurement; sf, concentration, minFreq=80e3, recChannels=1:2, SNRThresh=2,
                 frames=1:10, numAverages=10, iterations=3, penalties=[L2(0.1f0)])
parent(x2) ≈ parent(x)

filter!(!=(normpath(abspath(dir))), MPIReco.PLANS.paths) #hide
nothing #hide

# [Provide Plans in a Package](@ref) shows how a package registers its plans.
