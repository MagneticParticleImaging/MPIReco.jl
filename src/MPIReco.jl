module MPIReco
  using Reexport
  @reexport using RegularizedLeastSquares
  @reexport using Tomograph
  using Tomograph: AbstractPenalty
  using RegularizedLeastSquares.LinearOperators
  using RegularizedLeastSquares: dot_with_matrix_row, kaczmarz_update!
  @reexport using ImageUtils
  @reexport using MPIFiles
  import Tomograms
  using Tomograms: Tomogram, GridGeometry, GridAxis, NumericAxis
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
  # The functions that are not exported are in reach as well, such as `MPIReco.converttoreal`
  for name in names(MPIOperators; all = true)
    if !startswith(string(name), "#") && !(name in (:MPIOperators, :eval, :include, :shape))
      @eval import .MPIOperators: $name
    end
  end
  import MPIFiles: calibSize, calibFov, filterFrequencies

  include("Utils.jl")
  include("Core/Core.jl")
  @reexport using .Iterative
  include("MotionCompensation/MotionCompensation.jl")
  include("Algorithms/Algorithms.jl")
  include("Callbacks.jl")
  include("Deprecated/Deprecated.jl")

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
