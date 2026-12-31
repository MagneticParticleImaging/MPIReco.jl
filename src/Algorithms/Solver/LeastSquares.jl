export LeastSquaresSolverParameter
"""
    LeastSquaresSolverParameter(; solver = KaczmarzSpec(normalizeReg = SystemMatrixBasedNormalization()),
                                regParams = RegularizationParameters(), callbacks = nothing)

The solver of a reconstruction and its [`RegularizationParameters`](@ref). `solver` is a solver spec of
TomographicProblems.jl with the options of the solver, such as `CGNRSpec(iterations = 20)`, or a subtype of
`TomographicProblems.AbstractLinearSolverSpec` of your own. `callbacks` is a function `f(solver, frame, iteration)`, or a
vector of them.
"""
@parameter struct LeastSquaresSolverParameter{S <: AbstractLinearSolverSpec, R <: RegularizationParameters, C} <:
                  AbstractSolverParameters
  "The method that computes the image, with its options."
  solver::S = KaczmarzSpec(; normalizeReg = SystemMatrixBasedNormalization())
  regParams::R = RegularizationParameters()
  "Functions that are called in every iteration."
  callbacks::C = nothing
end
solvertype(params::LeastSquaresSolverParameter) = typeof(params.solver)

function (params::LeastSquaresSolverParameter)(algoT::Type{<:AbstractMPIRecoAlgorithm}, model::ImagingModel,
                                               measurement::MPIMeasurement, weights, background)
  (; solver) = params
  (; frametime) = measurement
  u = framematrix(model, measurement)
  @debug "Solving" solver size = size(model.operator) frames = size(u, 2)
  if solver isa KaczmarzSpec && !hasrowaccess(model.operator, similar(u, 0))
    throw(ArgumentError("Kaczmarz needs access to single rows, and $(nameof(typeof(model.operator))) has no methods of " *
                        "`dot_with_matrix_row` and `kaczmarz_update!`. Solvers such as CGNR and FISTA need only products."))
  end
  penalties = regularizers(params.regParams.penalties, algoT, model)
  constraints = regularizers(params.regParams.constraints, algoT, model)

  if !isnothing(background)
    solver isa KaczmarzSpec ||
      throw(ArgumentError("the estimation of the background needs the solver KaczmarzSpec, got $(nameof(typeof(solver)))"))
    isnothing(model.basis) || throw(ArgumentError("the estimation of the background needs a system matrix without a basis"))
    dictionary = convert(AbstractMatrix{eltype(model.operator)}, background.dictionary)
    background = BackgroundModel(dictionary, background.weight)
    # The normalization concerns the system matrix alone, not the operator with the background
    (; normalizeReg) = solver
    if !(normalizeReg isa Union{NoNormalization, SystemMatrixBasedNormalization})
      throw(ArgumentError("the estimation of the background does not support $(nameof(typeof(normalizeReg)))"))
    end
    factor = normalizeReg isa NoNormalization ? 1 : RegularizedLeastSquares.normalize(normalizeReg, model.operator, nothing)
    penalties = [scaledterm(penalty, factor) for penalty in penalties]
    solver = fromKwargs(KaczmarzSpec; toKwargs(solver)..., normalizeReg = NoNormalization())
  end

  # The direct solvers factorize the matrix
  if solver isa Union{DirectSolverSpec, PseudoInverseSpec} && !isnothing(weights)
    model = ImagingModel(weights .* model.operator, model.geometry, model.basis, model.frequencies)
    u, weights = weights .* u, nothing
  end

  problem = MPIProblem(model, u; frametime, weights, background, penalties, constraints)
  x = solve(problem, solver; callbacks = framecallbacks(params.callbacks))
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
