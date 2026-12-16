# # Change and Configure Solvers
include("../../download.jl") #hide
using MPIReco #hide
bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf")) #hide
b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf")); #hide
# MPIReco states its reconstruction problems with [Tomograph.jl](https://github.com/JuliaImageRecon/Tomograph.jl), which solves them with
# [RegularizedLeastSquares.jl](https://github.com/JuliaImageRecon/RegularizedLeastSquares.jl). For every frame, it solves a problem of the form:
# ```math
# \begin{equation}
#   \underset{\mathbf{c} \in C}{argmin} \vert\vert \mathbf{S}\mathbf{c}-\mathbf{u} \vert\vert_2^2 + \mathbf{R(c)}
# \end{equation}
# ```
# where $\mathbf{S}$ is a system matrix operator and $\mathbf{u}$ is the measurement vector. Both are provided by MPIReco and constructed based on the
# specific parameters and processing steps of a given reconstruction algorithm. The (optional) penalties $\mathbf{R(c)}$ and constraints $C$ encode additional prior information about the concentration.
# Different solvers can work with different penalties. For example, the Kaczmarz and CGNR solver are defined for the $l^2_2$-norm.
# More information on the available solvers, penalties and constraints can be found in the Tomograph documentation.

# ## Solver and Solver Parameters
# MPIReco offers different ways to configure the used solvers, similar to how it for example offers different weighting strategies.
# If we take a look at the default solver parameters from the single-patch reconstruction:
plan = MPIRecoPlan("SinglePatch")
solverParams = plan.parameter.reco.solverParams
# We see that the default parameters are of type `ElaborateSolverParameters`. These are a special set of parameters, because they contain the union of the options of all
# solvers. The current selection of parameters changes based on the selected solver:
solverParams.solver = Kaczmarz
solverParams
# or:
solverParams.solver = FISTA
solverParams
# The options are those of the solver in Tomograph, for example `KaczmarzSpec` and `FISTASpec`.

# It is also possible to add new solvers, such as variants of existing solvers specialised for MPI.
# In MPIReco a solver is named by a type, which also selects how the system matrix is prepared. Our new solver only needs the name:
using MPIReco.RegularizedLeastSquares
struct OurSolver <: RegularizedLeastSquares.AbstractLinearSolver end

# The solver itself is added to Tomograph. Its options are the fields of a spec, and we tell Tomograph which spec belongs to the name:
using MPIReco.Tomograph
Base.@kwdef struct OurSpec <: Tomograph.AbstractLinearSolverSpec
  notification::String = "Test"
end
Tomograph.solverspec(::Type{OurSolver}; options...) = Tomograph.solverspec(OurSpec; options...)

# For each problem, Tomograph first checks whether the solver supports its penalties and constraints. Ours supports none:
function Tomograph.check(problem::TomographicProblem, ::OurSpec)
  if !isempty(problem.penalties) || !isempty(problem.constraints)
    throw(ArgumentError("OurSolver takes neither penalties nor constraints"))
  end
end
# Then it initializes the solver for a frame and solves it. The state can be anything, here we only keep what we need:
struct OurState{OP, vecT}
  S::OP
  u::vecT
  notification::String
end
Tomograph.init(frame::Tomograph.Subproblem, spec::OurSpec; ctx) = OurState(frame.term.A, frame.term.b, spec.notification)
function Tomograph.solve!(state::OurState; callbacks = nothing)
  @info state.notification
  return state.S \ state.u
end

# Afterwards, we can just use the solver type as usual:
params = Dict{Symbol, Any}()
params[:SNRThresh] = 5
params[:frames] = 1:1
params[:minFreq] = 80e3
params[:recChannels] = 1:2
params[:spectralLeakageCorrection] = true
params[:sf] = bSF
params[:constraints] = [];

c = reconstruct("SinglePatch", b; params..., solver = OurSolver)
using CairoMakie #hide
fig = heatmap(c[1, :, :, 1, 1].data.data)
hidedecorations!(fig.axis)
fig

# If our custom solver requires custom parameters, we could implement custom solver parameters in MPIReco:
@parameter struct OurSolverParameters <: MPIReco.AbstractSolverParameters{OurSolver}
  notification::String
end
reconstruct("SinglePatch", b; params..., solverParams = OurSolverParameters(notification = "Custom"));
# More on custom parameters for MPIReco can be found in [Custom Data Processing and Algorithms](@ref).

# ## Penalties and Constraints
# The regularization consists of a vector of penalties and a vector of constraints. Both can be configured similar to the solver:
setAll!(plan, :penalties, [L2(0.1)])
# Because MPI often constrains its solutions to positive, real numbers, this is the default. The constraint can be replaced or removed:
setAll!(plan, :constraints, [RealProjection()])
setAll!(plan, :constraints, [])
# Penalties such as the total variation act along dimensions of the concentration. Those of a frame are named `:x`, `:y`, `:z` and `:contrast`:
setAll!(plan, :penalties, [TV(0.01; dims = (:x, :y))])
# Besides the penalties and constraints of Tomograph, the vectors can also contain regularization terms of RegularizedLeastSquares. For more complex examples,
# take a look at the Tomograph documentation.

# To implement a custom regularization we have to implement a proximal mapping:
# ```math
# \begin{equation}
#   prox_g (\mathbf{x}) = \underset{\mathbf{u}}{argmin} \frac{1}{2}\vert\vert \mathbf{u}-\mathbf{x} \vert {\vert}^2 + g(\mathbf{x}).
# \end{equation}
# ```
# For many regularizers, the proximal map can be computed efficiently in a closed form.

# In order to implement these proximal mappings, we have to defines the following type functions for our new proximal map:
# ```julia
# abstract type AbstractRegularization
# prox!(reg::AbstractRegularization, x)
# norm(reg::AbstractRegularization, x)
# ```
# Here `prox!(reg, x)` is an in-place function which computes the proximal map on the input-vector `x`. The function `norm` computes the value of the corresponding term in the inverse problem. RegularizedLeastSquares.jl provides `AbstractParameterizedRegularization` and `AbstractProjectionRegularization` as core regularization types.
