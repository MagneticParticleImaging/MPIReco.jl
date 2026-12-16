export AbstractMultiPatchOperatorParameter
abstract type AbstractMultiPatchOperatorParameter <: AbstractMPIRecoParameters end
function (params::AbstractMultiPatchOperatorParameter)(::Type{<:AbstractMPIRecoAlgorithm}, bSF::MultiMPIFile, freq, gradient, FFPos, FFPosSF)
  @info "Loading Multi Patch operator"
  return MultiPatchOperator(bSF, freq; toKwargs(params)..., FFPos = FFPos, FFPosSF = FFPosSF, gradient = gradient)
end 
function (params::AbstractMultiPatchOperatorParameter)(::Type{<:AbstractMPIRecoAlgorithm}, op::AbstractMultiPatchOperator, arrayType::Type{<:AbstractArray})
  return adapt(arrayType, op)
end

export ExplicitMultiPatchParameter
@parameter struct ExplicitMultiPatchParameter <: AbstractMultiPatchOperatorParameter
  bgCorrection::Bool = false
  tfCorrection::Bool = true
  SFGridCenter::AbstractArray = zeros(0,0)
  systemMatrices::Union{Nothing, AbstractArray} = nothing
  mapping::Vector{Int64}
  gridsize::Union{Nothing, AbstractArray} = nothing
  fov::Union{Nothing, AbstractArray} = nothing
  grid::Union{Nothing, RegularGridPositions} = nothing
end
export RegularMultiPatchOperatorParameter
@parameter struct RegularMultiPatchOperatorParameter <: AbstractMultiPatchOperatorParameter
  bgCorrection::Bool = false
  denoiseWeight::Float64=0.0
  roundPatches::Bool = false
  tfCorrection::Bool = true
end
