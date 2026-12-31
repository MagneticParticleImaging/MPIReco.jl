# Code layout: `MPIOperators/` (module `MPIOperators`, system matrices and other operators), `Core/` (module `Iterative`, the
# problem for TomographicProblems without files and plans), `Measurements/` (processing of measurements beyond MPIFiles) and
# `Algorithms/` (the reconstruction steps and plans that connect them with the files).

"""
Reconstruction of magnetic particle imaging (MPI) data on CPUs and GPUs with measured system matrices.

`MPIFile` opens measurements and calibrations, and [`reconstruct`](@ref) computes the image, for example
`reconstruct("SinglePatch", measurement; sf = calibration, SNRThresh = 2, iterations = 3, penalties = [L2(0.1)])`.
[`MPIRecoForms`](@ref) lists the reconstructions, and [`MPIReco.help`](@ref) describes their settings.
"""
module MPIReco
  using Reexport
  @reexport using RegularizedLeastSquares
  @reexport using TomographicProblems
  using TomographicProblems: AbstractLinearSolverSpec, AbstractPenalty, AbstractConstraint, PenaltyTerm, ConstraintTerm
  using RegularizedLeastSquares: dot_with_matrix_row, kaczmarz_update!
  @reexport using MPIFiles
  import Tomograms
  using Tomograms: Tomogram, GridGeometry, GridAxis, NumericAxis
  const shape = MPIFiles.shape
  @reexport using AbstractImageReconstruction
  using AbstractImageReconstruction.StructUtils
  using Adapt
  using Compat: @compat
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
