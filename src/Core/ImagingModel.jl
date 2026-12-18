export ImagingModel
"""
    ImagingModel(operator; grid = nothing, space = nothing, basis = nothing, frequencies = nothing)

The linear model of a measurement: `operator` maps the image to the data of a frame.

* `operator`: a matrix, such as a system matrix, or an operator with the functions of [`AbstractMPIOperator`](@ref)
* `grid`: the grid of the image, `RegularGridPositions` in `space` or a `GridGeometry`. The columns of the operator are
  its voxels, then the contrasts. Without a grid the image is a vector.
* `space`: the space of the grid, such as `MPIScanner()` or the `MPICalibration` of a system matrix
* `basis`: an operator `B`. With it, `operator` acts on the coefficients of the image `B * coefficients`.
* `frequencies`: the frequency components of the rows of one patch
"""
struct ImagingModel{A, G <: Union{Nothing, GridGeometry}, B, F}
  operator::A
  geometry::G
  basis::B
  frequencies::F
  function ImagingModel(operator::A, geometry::G, basis::B, frequencies::F) where {A, G, B, F}
    if !isnothing(geometry)
      ndims(geometry) == 3 || throw(ArgumentError("the grid of the image needs 3 dimensions, got $(ndims(geometry))"))
      if size(operator, 2) % prod(size(geometry)) != 0
        throw(DimensionMismatch("the operator has $(size(operator, 2)) columns, which is no multiple of the " *
                                "$(prod(size(geometry))) voxels of the grid $(size(geometry))"))
      end
    end
    return new{A, G, B, F}(operator, geometry, basis, frequencies)
  end
end
ImagingModel(operator; grid = nothing, space = nothing, basis = nothing, frequencies = nothing) =
  ImagingModel(operator, gridgeometry(grid, space), basis, frequencies)

# So that a cache finds the copy of a model on a device, although every algorithm wraps the cached operator in a new model:
# the operator by identity, as its contents are large. The basis is left out, it can be a new operator each time.
Base.hash(model::ImagingModel, h::UInt) =
  hash(objectid(model.operator), hash(model.geometry, hash(model.frequencies, hash(:ImagingModel, h))))

gridgeometry(::Nothing, space) = nothing
gridgeometry(grid::RegularGridPositions, space) = GridGeometry(grid; space)
gridgeometry(grid::RegularGridPositions, ::Nothing) = GridGeometry(grid)
gridgeometry(grid::GridGeometry, ::Nothing) = grid
gridgeometry(grid::GridGeometry, space) = throw(ArgumentError("a GridGeometry has a space, give the grid without `space`"))

"""
    VoxelDomain(numvoxels, numframes)

The domain of images without a grid: one value per column of the operator and frame.
"""
struct VoxelDomain <: Tomograms.AbstractDomain
  numvoxels::Int64
  numframes::Int64
end
Tomograms.dims(::VoxelDomain) = (:voxel, :time)
Base.size(domain::VoxelDomain) = (domain.numvoxels, domain.numframes)

export imagedomain
"""
    imagedomain(model::ImagingModel, numframes; frametime = 1.0)

The domain of the images of `model` for `numframes` frames, `frametime` seconds apart: the dimensions x, y, z, contrast
and time, or voxel and time for a model without a grid.
"""
imagedomain(model::ImagingModel, numframes; frametime = 1.0) = imagedomain(model, model.geometry, numframes, frametime)
imagedomain(model, ::Nothing, numframes, frametime) = VoxelDomain(size(model.operator, 2), numframes)
function imagedomain(model, geometry::GridGeometry, numframes, frametime)
  numcontrasts = div(size(model.operator, 2), prod(size(geometry)))
  time = NumericAxis(range(0.0, step = Float64(frametime), length = numframes); unit = "s")
  return ImageDomain(geometry; axes = (x = GridAxis(1), y = GridAxis(2), z = GridAxis(3),
                                       contrast = Base.OneTo(numcontrasts), time = time))
end

export project
"""
    project(model::ImagingModel, x)

The measurement of the images `x` with the dimensions of [`imagedomain`](@ref): a matrix with a column per frame.
"""
function project(model::ImagingModel, x::AbstractArray)
  x = reshape(x, size(model.operator, 2), :)
  coefficients(image) = isnothing(model.basis) ? image : adjoint(model.basis) * image
  return reduce(hcat, [model.operator * coefficients(x[:, l]) for l in axes(x, 2)])
end
