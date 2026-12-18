# MultiPatchOperator is a type that acts as the MPI system matrix but exploits
# its sparse structure.
# Its very important to keep this type typestable
export AbstractMultiPatchOperator, MultiPatchOperator, DenseMultiPatchOperator
"""
    AbstractMultiPatchOperator{T, V} <: AbstractMPIOperator{T}

Supertype of the operators for several patches with the element type `T` and system matrices of type `V`.
"""
abstract type AbstractMultiPatchOperator{T, V} <: AbstractMPIOperator{T} end
"""
    MultiPatchOperator(sf::MultiMPIFile, frequencies; bgCorrection, FFPos, FFPosSF, gradient, kwargs...)

The operator of a measurement with several patches, from the system matrices `sf`. It stores each system matrix once and
the voxels that each patch sees, and not the joint matrix. `FFPos` and `FFPosSF` are the focus field positions of the
patches and of the system matrices as columns in meters, and `gradient` are the gradients of the patches. `op.grid` is the
grid that covers all patches. [`MultiPatchParameters`](@ref MPIReco.MultiPatchParameters) builds it for a measurement.
"""
mutable struct MultiPatchOperator{T, V <: AbstractMatrix{T}, U<:Positions, I <: Integer, vecI <: AbstractVector{I}, matI <: AbstractMatrix{I}} <: AbstractMultiPatchOperator{T, V}
  S::Vector{V}
  grid::U
  N::Int64
  M::Int64
  RowToPatch::vecI
  xcc::Vector{vecI}
  xss::Vector{vecI}
  sign::matI
  nPatches::I
  patchToSMIdx::vecI
end

"""
    DenseMultiPatchOperator

A [`MultiPatchOperator`](@ref) whose system matrices have the same size and are stored in one array, for kernels on a GPU.
`convert(DenseMultiPatchOperator, op)` gives it.
"""
mutable struct DenseMultiPatchOperator{T, V <: AbstractArray{T, 3}, U<:Positions, I <: Integer, vecI <: AbstractVector{I}, matI <: AbstractMatrix{I}} <: AbstractMultiPatchOperator{T, V}
  S::V
  grid::U
  N::Int64
  M::Int64
  RowToPatch::vecI
  xcc::matI
  xss::matI
  sign::matI
  nPatches::I
  patchToSMIdx::vecI
end
Adapt.adapt_structure(::Type{arrT}, op::MultiPatchOperator{T, <:arrT}) where {T, arrT} = op
function Adapt.adapt_structure(arr, op::MultiPatchOperator)
  S = adapt.(arr, op.S)
  grid = op.grid
  N = op.N
  M = op.M
  RowToPatch = adapt(arr, op.RowToPatch)
  xcc = adapt.(arr, op.xcc)
  xss = adapt.(arr, op.xss)
  sign = adapt(arr, op.sign)
  nPatches = op.nPatches
  patchToSMIdx = adapt(arr, op.patchToSMIdx)
  return MultiPatchOperator(S, grid, N, M, RowToPatch, xcc, xss, sign, nPatches, patchToSMIdx)
end
LinearOperators.storage_type(op::MultiPatchOperator) = LinearOperators.storage_type(first(op.S))
LinearOperators.storage_type(op::DenseMultiPatchOperator) = typeof(similar(op.S, 0))

function Base.hash(op::AbstractMultiPatchOperator, h::UInt64)
  h = hash(typeof(op), h)
  for field in fieldnames(typeof(op))
    h = hash(getfield(op, field), h)
  end
  return h
end

function Base.convert(::Type{DenseMultiPatchOperator}, op::MultiPatchOperator)
  S = stack(op.S)
  xcc = stack(op.xcc)
  xss = stack(op.xss)
  return DenseMultiPatchOperator(S, op.grid, op.N, op.M, op.RowToPatch, xcc, xss, op.sign, op.nPatches, op.patchToSMIdx)
end

eltype(FFOp::MultiPatchOperator) = eltype(FFOp.S[1])
eltype(FFOp::DenseMultiPatchOperator) = eltype(FFOp.S)

function MultiPatchOperator(SF::MPIFile, freq, bgCorrection::Bool; kargs...)
  return MultiPatchOperator(MultiMPIFile([SF]), freq; bgCorrection, kargs...)
end

MultiPatchOperator(SFs, meas, freq, bgCorr; kwargs...) = MultiPatchOperator(SFs, freq; kwargs..., bgCorrection = bgCorr)
function MultiPatchOperator(SFs::MultiMPIFile, freq;
        mapping=zeros(0),fov=hcat(calibFov.(SFs)...), gridsize=hcat(calibSize.(SFs)...), center = hcat(calibFovCenter.(SFs)...), kargs...)
  if length(mapping) > 0
    return MultiPatchOperatorExpliciteMapping(SFs,freq; mapping=mapping, gridsize=gridsize, fov=fov, SFGridCenter=center, kargs...)
  else
    if any(fov .> hcat(calibFov.(SFs)...))      
        mapping=collect(1:length(SFs))
        @warn "You try to performe a system matrix extrapolation on multi-patch data without giving an explicit mapping.
Thus, the mapping is automatically set to $mapping."
        return MultiPatchOperatorExpliciteMapping(SFs,freq; mapping=mapping, gridsize=gridsize, fov=fov, SFGridCenter=center, kargs...)
    else
      return MultiPatchOperatorRegular(SFs,freq; kargs...)
    end
  end
end

function calculateLUT(grids, recoGrid)
  xss = Vector{Int}[]
  xcc = Vector{Int}[]
  for k=1:length(grids)
    N = length(grids[k])
    push!(xss, collect(1:N))
    xc = zeros(Int64,N)
    for n=1:N
      xc[n] = posToLinIdx(recoGrid,grids[k][n])
    end
    push!(xcc, xc)
  end
  return xcc, xss
end

function size(FFOp::MultiPatchOperator,i::Int)
  if i==2
    return FFOp.N
  elseif i==1
    return FFOp.M
  else
    error("bounds error")
  end
end

size(FFOp::MultiPatchOperator) = (FFOp.M,FFOp.N)
size(FFTOp::DenseMultiPatchOperator) = (FFTOp.M,FFTOp.N)

length(FFOp::MultiPatchOperator) = size(FFOp,1)*size(FFOp,2)
function getindex(op::MultiPatchOperator, i::I, j::I) where I <: Integer
  p = op.RowToPatch[i]
  xs = op.xss[p]
  xc = op.xcc[p]
  row = mod1(i,div(op.M,op.nPatches))
  A = op.S[op.patchToSMIdx[p]]
  sign = op.sign[row,op.patchToSMIdx[p]]
  index = findfirst(isequal(j), xc)
  if !isnothing(index)
    return sign*A[row,xs[index]]
  else
    return zero(eltype(op))
  end
end

function LinearAlgebra.mul!(b::AbstractVector{T}, op::MultiPatchOperator{T}, x::AbstractVector{T}) where T
  for i in 1:size(op, 1)
    b[i] = dot_with_matrix_row(op, x, i)
  end
  return b
end

function LinearAlgebra.mul!(res::AbstractVector{T}, adj::Adjoint{T, OP}, t::AbstractVector{T}) where {T, V <: AbstractArray, OP <: MultiPatchOperator{T, V}}
  op = adj.parent
  res .= zero(T)

  for i in 1:size(op, 1)
    val = t[i]

    p = op.RowToPatch[i]
    xs = op.xss[p]
    xc = op.xcc[p]
    row = mod1(i,div(op.M,op.nPatches))
    A = op.S[op.patchToSMIdx[p]]
    sign = op.sign[row,op.patchToSMIdx[p]]
  
    for j in 1:length(xs)
      res[xc[j]] += adjoint(sign*A[row,xs[j]]) * val
    end
  end
  return res
end

### The following is intended to use the standard kaczmarz method ###
function RegularizedLeastSquares.normalize(norm::SystemMatrixBasedNormalization, op::MultiPatchOperator, b)
  if length(op.S) == 1
    trace = RegularizedLeastSquares.normalize(norm, op.S[1], b)
    trace *= op.nPatches #*prod(Op.PixelSizeSF)/prod(Op.PixelSizeC)
  else
    trace = sum([RegularizedLeastSquares.normalize(norm, S, b)*size(S, 2) for S in op.S])
    trace/=size(op, 2)
  end
  return trace
end

function RegularizedLeastSquares.normalize(norm::SystemMatrixBasedNormalization, op::DenseMultiPatchOperator, b)
  trace = sum([RegularizedLeastSquares.normalize(norm, view(op.S, :, :, i), b)*size(op.S, 2) for i in axes(op.S, 3)])
  trace/=size(op, 2)
  return trace
end

function calculateTraceOfNormalMatrix(Op::MultiPatchOperator, weights)
  if length(Op.S) == 1
    trace = calculateTraceOfNormalMatrix(Op.S[1],weights)
    trace *= Op.nPatches #*prod(Op.PixelSizeSF)/prod(Op.PixelSizeC)
  else
    trace = sum([calculateTraceOfNormalMatrix(S,weights) for S in Op.S])
  end
  return trace
end


function dot_with_matrix_row(Op::MultiPatchOperator, x::AbstractArray{T}, k::Integer) where T
  p = Op.RowToPatch[k]
  xs = Op.xss[p]
  xc = Op.xcc[p]

  j = mod1(k,div(Op.M,Op.nPatches))
  A = Op.S[Op.patchToSMIdx[p]]
  sign = Op.sign[j,Op.patchToSMIdx[p]]

  return dot_with_matrix_row_(A,x,xs,xc,j,sign)
end

function dot_with_matrix_row_(A::AbstractArray{T},x,xs,xc,j,sign) where T
  tmp = zero(T)
  @simd  for i = 1:length(xs)
     @inbounds tmp += sign*A[j,xs[i]]*x[xc[i]]
  end
  tmp
end

function kaczmarz_update!(Op::MultiPatchOperator, x::AbstractArray, k::Integer, beta)
  p = Op.RowToPatch[k]
  xs = Op.xss[p]
  xc = Op.xcc[p]

  j = mod1(k,div(Op.M,Op.nPatches))
  A = Op.S[Op.patchToSMIdx[p]]
  sign = Op.sign[j,Op.patchToSMIdx[p]]

  kaczmarz_update_!(A,x,beta,xs,xc,j,sign)
end

function kaczmarz_update_!(A,x,beta,xs,xc,j,sign)
  @simd for i = 1:length(xs)
    @inbounds x[xc[i]] += beta* conj(sign*A[j,xs[i]])
  end
end

function RegularizedLeastSquares.rownorm²(op::MultiPatchOperator, row::Int64)
  p = op.RowToPatch[row]
  xs = op.xss[p]

  j = mod1(row,div(op.M,op.nPatches))
  A = op.S[op.patchToSMIdx[p]]
  sign = op.sign[j,op.patchToSMIdx[p]]

  return mapreduce(x -> abs2(sign*A[j,x]), +, xs)
end

include("Regular.jl")
include("HighLevel.jl")
include("Explicit.jl")
