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
# The parameters contain those of an iterative reconstruction and the concentration of the sample.
# The types are defined in a module, as they would be in a package, because stored plans refer to
# types by their module:

module ConcentrationReconstructions

using MPIReco
using MPIReco.Tomograms: Tomogram, meta
export ConcentrationParameters, ConcentrationReconstruction

@parameter struct ConcentrationParameters{P<:IterativeParameters} <: AbstractMPIRecoParameters
  reco::P
  concentration::Float64
end

@reconstruction constructor = false mutable struct ConcentrationReconstruction{P<:ConcentrationParameters,I} <: AbstractMPIRecoAlgorithm
  @parameter params::P
  reco::IterativeReconstruction{I}
end

function ConcentrationReconstruction(params::ConcentrationParameters{P}) where {P}
  reco = IterativeReconstruction(params.reco)
  return ConcentrationReconstruction{typeof(params),P}(params, reco, @reconstruction_internals ConcentrationReconstruction)
end

function (params::ConcentrationParameters)(algo::ConcentrationReconstruction, data::MPIFile)
  x = reconstruct(algo.reco, data)
  return Tomogram(Float32(params.concentration) .* parent(x), x.domain; meta=meta(x))
end

end
using .ConcentrationReconstructions

# The three parts are
#
# - **the parameters**, a subtype of `AbstractMPIRecoParameters`. A field can hold other parameters.
# - **the algorithm**, declared with `@reconstruction` of AbstractImageReconstruction.jl, which also
#   defines `reconstruct` for it. The field `reco` holds the inner reconstruction, so that the system
#   matrix is read once. `constructor = false` means that we write the constructor, because it
#   has to build this field. `@reconstruction_internals` creates the fields that `@reconstruction` adds.
# - **the method of the parameters**, which runs the steps for a measurement. It receives the
#   algorithm and returns the image.
#
# ## Reconstructing with the algorithm
#
# The calibration stores the concentration of its sample in mol/L. The conversion assumes that the
# sample filled one voxel:

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
concentration = only(tracerConcentration(sf))
freqFilter = SNRThresholdFrequencyFilterParameter(; minFreq=80e3, recChannels=1:2, SNRThresh=2)
reco = IterativeParameters(; pre=CommonPreProcessingParameters(; frames=1:10, numAverages=10),
                           model=DenseSystemMatrixParameters(; sf, freqFilter),
                           solverParams=LeastSquaresSolverParameter(; iterations=3, regParams=RegularizationParameters(; penalties=L2(0.1f0))))
algo = ConcentrationReconstruction(ConcentrationParameters(; reco, concentration))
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
# `T`. The inner reconstruction is taken from the plan `"SinglePatch"`, with its caches. To call the
# algorithm by name, store the plan in a folder, and register the folder and the module:

plan = RecoPlan(ConcentrationReconstruction)
plan.parameter = RecoPlan(ConcentrationParameters)
plan.parameter.reco = MPIRecoPlan("SinglePatch").parameter

dir = mktempdir()
savePlan(joinpath(dir, "Concentration.toml"), plan)
addRecoPlanPath(dir)
addRecoPlanModule(ConcentrationReconstructions)
x2 = reconstruct("Concentration", measurement; sf, concentration, minFreq=80e3, recChannels=1:2, SNRThresh=2,
                 frames=1:10, numAverages=10, iterations=3, penalties=L2(0.1f0))
parent(x2) ≈ parent(x)

filter!(!=(dir), MPIReco.recoPlanPaths) #hide
nothing #hide

# [Provide Plans in a Package](@ref) shows how a package registers its plans.
