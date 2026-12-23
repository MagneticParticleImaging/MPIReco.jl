export LeastSquaresSolverParameter
"""
    LeastSquaresSolverParameter(; solver = Kaczmarz, iterations = 10, normalizeReg = SystemMatrixBasedNormalization(),
                                regParams = RegularizationParameters(), callbacks = nothing, options...)

The solver of a reconstruction, its options and its [`RegularizationParameters`](@ref). `solver` is a solver type of
RegularizedLeastSquares.jl. Options that are `nothing` and options the solver does not have are left out, so that the
solver can be changed without changing the options.

* `iterations`: the iterations, for `SplitBregman` the outer iterations
* `normalizeReg`: the scaling of the weights of the penalties, `NoNormalization()`, `MeasurementBasedNormalization()` or
  `SystemMatrixBasedNormalization()`
* `callbacks`: a function `f(solver, frame, iteration)`, or a vector of them
* `randomized`, `greedy_randomized`, `subMatrixFraction`, `shuffleRows`, `seed`: the order of the rows of `Kaczmarz`
* `rho`: the penalty parameter of `ADMM` and `SplitBregman`, the step size of `FISTA`, `POGM` and `OptISTA`
* `vary_rho`: the adaptation of `rho` in `ADMM`, `:none`, `:balance` or `:PnP`
* `theta`, `restart`: the parameter and the restart (`:none` or `:gradient`) of `FISTA` and `POGM`
* `relTol`, `absTol`, `tolInner`: the tolerances
* `iterationsCG`, `iterationsInner`: the inner iterations of `ADMM` and `SplitBregman`
"""
@parameter struct LeastSquaresSolverParameter{SL <: AbstractLinearSolver, R <: RegularizationParameters} <: AbstractSolverParameters{SL}
  solver::Type{SL} = Kaczmarz
  regParams::R = RegularizationParameters()
  iterations::Int64 = 10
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

  @validate begin
    @assert iterations > 0 "iterations must be positive"
  end
end

# the solver and its options as a spec of TomographicProblems
function TomographicProblems.solverspec(params::LeastSquaresSolverParameter{SL}; options...) where SL
  fields = (; (field => getfield(params, field) for field in fieldnames(typeof(params)) if !(field in (:solver, :regParams, :callbacks)))...)
  return TomographicProblems.solverspec(SL; fields..., options...)
end

function (params::LeastSquaresSolverParameter{SL})(algoT::Type{<:AbstractMPIRecoAlgorithm}, model::ImagingModel,
                                                   measurement::MPIMeasurement, weights, background) where SL
  (; frametime) = measurement
  u = framematrix(model, measurement)
  @debug "Solving" solver = SL params.iterations size = size(model.operator) frames = size(u, 2)
  if SL === Kaczmarz && !hasrowaccess(model.operator, similar(u, 0))
    throw(ArgumentError("Kaczmarz needs access to single rows, and $(nameof(typeof(model.operator))) has no methods of " *
                        "`dot_with_matrix_row` and `kaczmarz_update!`. Solvers such as CGNR and FISTA need only products."))
  end
  (; penalties) = params.regParams
  penalties = penalties isa AbstractVector ? penalties : [penalties]
  constraints = params.regParams.constraints(algoT, model)
  spec = TomographicProblems.solverspec(params)

  if !isnothing(background)
    SL === Kaczmarz || throw(ArgumentError("the estimation of the background needs the solver Kaczmarz, got $SL"))
    isnothing(model.basis) || throw(ArgumentError("the estimation of the background needs a system matrix without a basis"))
    dictionary = convert(AbstractMatrix{eltype(model.operator)}, background.dictionary)
    background = BackgroundModel(dictionary, background.weight)
    # The normalization concerns the system matrix alone, not the operator with the background
    (; normalizeReg) = params
    if !(normalizeReg isa Union{NoNormalization, SystemMatrixBasedNormalization})
      throw(ArgumentError("the estimation of the background does not support $(nameof(typeof(normalizeReg)))"))
    end
    factor = normalizeReg isa NoNormalization ? 1 : RegularizedLeastSquares.normalize(normalizeReg, model.operator, nothing)
    penalties = [scaledterm(penalty, factor) for penalty in penalties]
    spec = TomographicProblems.solverspec(params; normalizeReg = NoNormalization())
  end

  # The direct solvers factorize the matrix
  if SL <: Union{DirectSolver, PseudoInverse} && !isnothing(weights)
    model = ImagingModel(weights .* model.operator, model.geometry, model.basis, model.frequencies)
    u, weights = weights .* u, nothing
  end

  problem = MPIProblem(model, u; frametime, weights, background, penalties, constraints)
  x = solve(problem, spec; callbacks = framecallbacks(params.callbacks))
  return isnothing(background) ? x : x.particles
end

"""
    MPIReco.scaledterm(term, factor)

The penalty `term` with its weight multiplied by `factor`, for the estimation of the background: `L2` and `L1`, also
on a part or of a transform, and the regularizations of RegularizedLeastSquares.jl.
"""
scaledterm(term::L2, factor) = L2(oftype(term.lambda, term.lambda * factor))
scaledterm(term::L1, factor) = L1(oftype(term.lambda, term.lambda * factor))
scaledterm(term, factor) =
  throw(ArgumentError("the estimation of the background supports the penalties L2 and L1, got $(nameof(typeof(term)))"))
scaledterm(term::OnPart, factor) = OnPart(term.part, scaledterm(term.term, factor))
scaledterm(term::Transformed, factor) = Transformed(term.transform, scaledterm(term.term, factor); term.domain)
scaledterm(term::AbstractRegularization, factor) = RegularizedLeastSquares.normalize(term, factor)

"""
    MPIReco.framecallbacks(callbacks)

The callbacks `f(solver, frame, iteration)` of the solver parameters, `nothing`, a function or a vector of them, as
TomographicProblems.jl takes them: a function of the index of a frame that gives its callbacks `f(solver, iteration)`.
"""
framecallbacks(::Nothing) = nothing
framecallbacks(f) = index -> (solver, iteration) -> f(solver, index.time, iteration)
framecallbacks(fs::AbstractVector) = index -> [framecallbacks(f)(index) for f in fs]
