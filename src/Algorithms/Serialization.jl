# The values of plan files that AbstractImageReconstruction.jl does not write itself, for the modalities of MPI

# The version of the parameters in plan files, raised when a saved type or property is renamed or removed
AbstractImageReconstruction.planversion(::AbstractMPIModality) = v"0.1"

# Files by their paths
StructUtils.lower(::AbstractMPIModality, file::MPIFile) = filepath(file)
StructUtils.lift(::AbstractMPIModality, ::Type{<:MPIFile}, source::AbstractString) = MPIFile(source), source
StructUtils.lower(::AbstractMPIModality, file::Union{MultiMPIFile, MultiContrastFile}) = [filepath(f) for f in file]
function StructUtils.lift(::AbstractMPIModality, ::Type{T},
                          source::AbstractVector) where {T <: Union{MultiMPIFile, MultiContrastFile}}
  return T([MPIFile(path) for path in source]), source
end

# A file enters the keys of caches by its path and the time of its last change. A file without a path, such as one in
# memory, has no key: the default rules of AbstractImageReconstruction apply.
function AbstractImageReconstruction.cachekey(::AbstractMPIModality, file::MPIFile)
  path = filepath(file)
  return isnothing(path) ? AbstractImageReconstruction.cachekey(file) : (path, mtime(path))
end
AbstractImageReconstruction.cachekey(m::AbstractMPIModality, file::Union{MultiMPIFile, MultiContrastFile}) =
  [AbstractImageReconstruction.cachekey(m, f) for f in file]

# The normalizations of RegularizedLeastSquares that the solver parameters offer. Penalties and constraints are those of
# TomographicProblems, written by its extension for AbstractImageReconstruction; for regularizations of
# RegularizedLeastSquares, users define `lower` and `lift`.
for T in (NoNormalization, MeasurementBasedNormalization, SystemMatrixBasedNormalization)
  @eval StructUtils.lower(::AbstractMPIModality, ::$T) = Dict{String, Any}()
  @eval StructUtils.lift(::AbstractMPIModality, ::Type{$T}, source::AbstractDict) = $T(), source
end
