module MPIReco
  using Reexport
  @reexport using RegularizedLeastSquares
  @reexport using Tomograph
  using RegularizedLeastSquares.LinearOperators
  using RegularizedLeastSquares: dot_with_matrix_row, kaczmarz_update!
  @reexport using ImageUtils
  @reexport using MPIFiles
  import Tomograms
  using Tomograms: Tomogram, ImageDomain, GridGeometry, GridAxis, NumericAxis, geometry, meta
  const shape = MPIFiles.shape
  @reexport using AbstractImageReconstruction
  using AbstractImageReconstruction.AbstractTrees
  using AbstractImageReconstruction.StructUtils
  using LRUCache
  using Adapt
  @reexport using DSP
  using ProgressMeter
  using Unitful
  using Statistics

  using LinearAlgebra
  using SparseArrays
  using Distributed
  using DistributedArrays
  # using TensorDecompositions
  using IniFile
  import LinearAlgebra: ldiv!, \, mul!
  # TODO sort out import for Base and AbstractImageReconstruction to avoid boiler plate
  import Base: put!, take!
  import AbstractImageReconstruction: process, parameter, reconstruct
  using FFTW
  using LinearOperatorCollection
  using RelocatableFolders


  include("MPIOperators/MPIOperators.jl")
  @reexport using .MPIOperators
  using .MPIOperators: TemporalRegularizationOperator, adaptSF, dfFov, ffPos, fov, getSizes, gridSize, gridSizeCommon, measPath,
                       numReceivers, prepareNormalSF, prepareSF, sfGradient, voxelSize
  import .MPIOperators: calculateTraceOfNormalMatrix, rowEnergy
  import MPIFiles: calibSize, calibFov, filterFrequencies

  include("AlgorithmInterface.jl")
  include("Background.jl")
  include("PreProcessing/PreProcessing.jl")
  include("LeastSquares.jl")
  include("Utils.jl")
  include("RecoParameters.jl")
  include("SystemMatrixParameters.jl")
  include("Weighting.jl")
  include("TemporalRegularization/TemporalRegularization.jl")
  include("Reconstruction.jl")
  include("MultiPatch.jl")
  include("MultiPatchParameters.jl")
  include("MotionCompensation/MotionCompensation.jl")
  include("Algorithms/Algorithms.jl")
  include("Serialisation.jl")
  include("Callbacks.jl")

  function __init__()
    if haskey(ENV, "MPIRECO_PLAN_DIRS")
      dirs = ENV["MPIRECO_PLAN_DIRS"]
      for dir in filter(!isempty, split(dirs, ","))
        @debug "Adding RecoPlan directory $dir"
        addRecoPlanPath(dir)
      end
    end
  end
  
end # module
