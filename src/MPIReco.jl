module MPIReco
  using Reexport
  @reexport using RegularizedLeastSquares
  @reexport using TomographicProblems
  using TomographicProblems: AbstractPenalty
  using RegularizedLeastSquares: dot_with_matrix_row, kaczmarz_update!
  @reexport using ImageUtils
  @reexport using MPIFiles
  import Tomograms
  using Tomograms: Tomogram, GridGeometry, GridAxis, NumericAxis
  const shape = MPIFiles.shape
  @reexport using AbstractImageReconstruction
  using AbstractImageReconstruction.StructUtils
  using Adapt
  @reexport using DSP
  using Statistics

  using LinearAlgebra
  using SparseArrays
  import AbstractImageReconstruction: reconstruct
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
  include("Images.jl")
  include("Core/Core.jl")
  @reexport using .Iterative
  include("Measurements/Measurements.jl")
  include("Algorithms/Algorithms.jl")
  include("Callbacks.jl")

  __init__() = addplandirs()

end # module
