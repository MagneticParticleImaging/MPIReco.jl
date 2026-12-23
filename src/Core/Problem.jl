export BackgroundModel
"""
    BackgroundModel(dictionary, weight)

A background signal that is estimated with the image: a combination of the columns of `dictionary`, which have the rows of
the operator. `weight` is the weight of the squared norm of their coefficients, it must be positive.
"""
struct BackgroundModel{D <: AbstractMatrix, T <: Real}
  dictionary::D
  weight::T
end
Adapt.adapt_structure(to, background::BackgroundModel) =
  BackgroundModel(adapt(to, background.dictionary), background.weight)

"""
    BackgroundDomain(numcoefficients, numframes)

The domain of the background: the coefficients of the vectors of a dictionary for each frame.
"""
struct BackgroundDomain <: Tomograms.AbstractDomain
  numcoefficients::Int64
  numframes::Int64
end
Tomograms.dims(::BackgroundDomain) = (:coefficient, :time)
Base.size(domain::BackgroundDomain) = (domain.numcoefficients, domain.numframes)

export MPIProblem
"""
    MPIProblem(model::ImagingModel, u; frametime = 1.0, weights = nothing, background = nothing, penalties = [],
               constraints = [])
    MPIProblem(operator, u; kwargs...)

The problem `min ||A x_l - u_l||^2 + penalties(x_l)` subject to the constraints for every frame `l`, as a
`TomographicProblem` of TomographicProblems.jl. `A` is the operator of the [`ImagingModel`](@ref), or `operator` for images without
a grid. All frames share the operator and one solver.

* `u`: the measurement, with the frames as its last dimension. The other dimensions, such as frequency components and
  patches, are the rows of the operator in memory order.
* `frametime`: the time from a frame to the next in seconds
* `weights`: a factor for each row of the operator and the measurement
* `background`: a [`BackgroundModel`](@ref). The solution then has the parts `particles` and `background`, and `penalties`
  and `constraints` apply to the particles unless they name a part with `OnPart`. It needs a solver with a weight per
  column, `Kaczmarz`, and a model without basis.
* `penalties`, `constraints`: terms of TomographicProblems.jl

```julia
x = solve(MPIProblem(S, u; penalties = [L2(0.1f0)], constraints = [PositiveProjection()]), KaczmarzSpec(; iterations = 10))
```
"""
MPIProblem(operator, u::AbstractArray; kwargs...) = MPIProblem(ImagingModel(operator), u; kwargs...)
function MPIProblem(model::ImagingModel, u::AbstractArray; frametime = 1.0, weights = nothing, background = nothing,
                    penalties = [], constraints = [])
  A, basis = model.operator, model.basis
  numrows = size(A, 1)
  if length(u) % numrows != 0
    throw(DimensionMismatch("the measurement of size $(size(u)) does not fit the $numrows rows of the operator"))
  end
  u = reshape(u, numrows, :)
  domain = imagedomain(model, size(u, 2); frametime)

  if !isnothing(weights)
    if length(weights) != numrows
      throw(DimensionMismatch("$(length(weights)) weights for the $numrows rows of the operator"))
    end
    u = weights .* u
  end

  if !isnothing(background)
    (; dictionary, weight) = background
    isnothing(basis) || throw(ArgumentError("the background can't be estimated for a model with a basis"))
    if size(dictionary, 1) != numrows
      throw(DimensionMismatch("the dictionary of the background has $(size(dictionary, 1)) rows, the operator $numrows"))
    end
    # The solver works on the rows of the joint operator, which are the columns in memory
    joint = vcat(transpose(A), transpose(dictionary))
    if !isnothing(weights)
      joint .*= transpose(weights)
    end
    A = transpose(joint)
    domain = JointDomain(particles = domain, background = BackgroundDomain(size(dictionary, 2), size(u, 2)))
    penalties = [onparticles.(penalties); OnPart(:background, L2(weight))]
    constraints = onparticles.(constraints)
  elseif !isnothing(weights)
    A = ProdOp(WeightingOp(weights), A)
  end

  # A joint operator is for solvers on rows only
  AHA = isnothing(background) ? normalOperator(A) : nothing
  frames = Separable(:time, [DataTerm(; A, AHA, b = view(u, :, l), basis) for l in axes(u, 2)])
  return TomographicProblem(domain, frames; penalties, constraints)
end

"""
    MPIReco.Iterative.onparticles(term)

The penalty or constraint `term` on the particles of a joint estimation of particles and background: on the part
`:particles`, unless it names a part itself.
"""
onparticles(term) = OnPart(:particles, term)
onparticles(term::OnPart) = term

export recoimage
"""
    recoimage(x::Tomogram; meta = NamedTuple())

The real part of the images `x` in host memory, with the dimensions contrast, x, y, z and time and the metadata `meta`.
"""
recoimage(x::Tomogram; meta = NamedTuple()) =
  permutedims(Tomogram(Array(real.(parent(x))), x.domain; meta), (4, 1, 2, 3, 5))
recoimage(x; meta = nothing) = Array(real.(parent(x)))
