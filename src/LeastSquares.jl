"""
    AbstractSolverParameters{SL}

The options of the solver type `SL` of RegularizedLeastSquares. Fields with the name of an option of the solver's spec
in Tomograph are passed to it, see `Tomograph.solverspec`.
"""
abstract type AbstractSolverParameters{AbstractLinearSolver} <: AbstractMPIRecoParameters end

"""
    solverspec(params::AbstractSolverParameters; options...)

The solver of `params` with its options as a spec of Tomograph; `options` replace those of `params`.
"""
function Tomograph.solverspec(params::AbstractSolverParameters{SL}; options...) where SL
  fields = (; (field => getfield(params, field) for field in fieldnames(typeof(params)) if field != :solver)...)
  return Tomograph.solverspec(SL; fields..., options...)
end

export SimpleSolverParameters
@parameter struct SimpleSolverParameters <: AbstractSolverParameters{Kaczmarz}
  iterations::Int64=10
  normalizeReg::AbstractRegularizationNormalization = SystemMatrixBasedNormalization()
end

export ElaborateSolverParameters
@parameter mutable struct ElaborateSolverParameters{SL} <: AbstractSolverParameters{SL}
  solver::Type{SL} = Kaczmarz
  iterations::Int64 = 10
  # Union of the options of all solvers
  normalizeReg::AbstractRegularizationNormalization = SystemMatrixBasedNormalization()
  randomized::Union{Nothing, Bool} = nothing
  greedy_randomized::Union{Nothing, Bool} = nothing
  subMatrixFraction::Union{Nothing, Float64} = nothing
  seed::Union{Nothing, Int64} = nothing
  shuffleRows::Union{Nothing, Bool} = false
  rho::Union{Nothing, Float64} = nothing
  vary_rho::Union{Nothing, Symbol} = nothing
  theta::Union{Nothing, Float64} = nothing
  restart::Union{Nothing, Symbol} = nothing
  relTol::Union{Nothing, Float64} = nothing
  absTol::Union{Nothing, Float64} = nothing
  tolInner::Union{Nothing, Float64} = nothing
  iterationsCG::Union{Nothing, Int64} = nothing
  iterationsInner::Union{Nothing, Int64} = nothing
  callbacks::Union{Nothing, Any} = nothing
end
Base.propertynames(params::ElaborateSolverParameters{SL}) where SL = union([:solver, :iterations, :callbacks], getSolverKwargs(SL))
Base.propertynames(params::RecoPlan{ElaborateSolverParameters}) = union([:solver, :iterations, :callbacks], ismissing(params.solver) ? getSolverKwargs(Kaczmarz) : getSolverKwargs(params.solver))

# the options of a solver that the parameters have
getSolverKwargs(::Type{SL}) where SL <: AbstractLinearSolver =
  collect(intersect(fieldnames(typeof(Tomograph.solverspec(SL))), fieldnames(ElaborateSolverParameters)))

"""
    solveframes(solverParams, S, u, xdomain; basis, weights, penalties, constraints, spec)

Solves `min ||S x_l - u_l||^2 + penalties(x_l)` subject to the constraints for every frame `l` of the measurement `u`
(the last dimension), with the rows of `S` and `u` scaled by `weights`. `xdomain` is the domain of the unknown with the
dimension `:frame`. With a `basis`, `S` acts on the coefficients of the image in the basis. All frames share the
operator and one solver. Returns the solution on `xdomain`, with the element type of `u`.
"""
function solveframes(solverParams::AbstractSolverParameters{SL}, S, u::AbstractArray, xdomain; basis = nothing,
                     weights = nothing, penalties = [], constraints = [],
                     spec = Tomograph.solverspec(solverParams)) where SL
  u = reshape(u, size(S, 1), size(u)[end])
  if !isnothing(weights)
    S = weightrows(SL, weights, S)
    u = weights .* u
  end
  SHS = prepareNormalSF(SL, S)
  frames = Separable(:frame, [DataTerm(; A = S, AHA = SHS, b = view(u, :, l), basis) for l in axes(u, 2)])
  problem = TomographicProblem(xdomain, frames; penalties, constraints)
  return solve(problem, spec; callbacks = framecallbacks(solverParams))
end

# S with its rows scaled by the weights, as an operator that keeps S, or as a matrix for the solvers that factorize it
weightrows(::Type{<:AbstractLinearSolver}, weights, S) = ProdOp(WeightingOp(weights), S)
weightrows(::Type{<:Union{DirectSolver, PseudoInverse}}, weights, S::AbstractMatrix) = weights .* S

# the callbacks f(solver, frame, iteration) of the parameters as Tomograph takes them: a function of the index of a
# frame that gives its callbacks f(solver, iteration)
framecallbacks(params::AbstractSolverParameters) = nothing
framecallbacks(params::ElaborateSolverParameters) = framecallbacks(params.callbacks)
framecallbacks(::Nothing) = nothing
framecallbacks(f) = index -> (solver, iteration) -> f(solver, index.frame, iteration)
framecallbacks(fs::AbstractVector) = index -> [framecallbacks(f)(index) for f in fs]

"""
    framedomain(grid, S, u)

The domain of the images on `grid` that `S` maps to the frames of `u`, with the dimensions x, y, z, contrast and frame.
"""
function framedomain(grid::RegularGridPositions, S, u)
  numcontrasts = div(size(S, 2), length(grid))
  axes = (x = GridAxis(1), y = GridAxis(2), z = GridAxis(3), contrast = Base.OneTo(numcontrasts),
          frame = Base.OneTo(size(u)[end]))
  return ImageDomain(GridGeometry(grid); axes)
end

"""
    VoxelDomain(numvoxels, numframes)

The domain of an unknown without a grid: one value per column of a system matrix and frame.
"""
struct VoxelDomain <: Tomograms.AbstractDomain
  numvoxels::Int64
  numframes::Int64
end
Tomograms.dims(::VoxelDomain) = (:voxel, :frame)
Base.size(domain::VoxelDomain) = (domain.numvoxels, domain.numframes)

export LeastSquaresParameters
"""
    LeastSquaresParameters(; S, solverParams, op = nothing, penalties = [], constraints = [PositiveProjection()],
                           weights = nothing)

A reconstruction from a system matrix `S` and a measurement without a grid. Gives a matrix with one column per frame.
`op` is the basis of the image in which `S` is given, and `weights` scale the rows of `S` and the measurement.
"""
@parameter struct LeastSquaresParameters{O, M, P<:AbstractVector, C<:AbstractVector, SP<:AbstractSolverParameters, W} <: AbstractMPIRecoParameters
  op::O = nothing
  S::M
  penalties::P = []
  constraints::C = [PositiveProjection()]
  solverParams::SP
  weights::W = nothing
end

function (params::LeastSquaresParameters)(t::Type{<:AbstractMPIRecoAlgorithm}, u::AbstractArray)
  xdomain = VoxelDomain(size(params.S, 2), size(u)[end])
  return real(solveframes(params.solverParams, params.S, u, xdomain; basis = params.op, params.weights,
                          params.penalties, params.constraints))
end
