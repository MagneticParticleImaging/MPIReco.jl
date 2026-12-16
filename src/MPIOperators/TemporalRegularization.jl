"""
    TemporalRegularizationOperator(S, Φ, L; interpMeth = :linear, idxFG = 1:L, idxBG = 1:L)

The operator of all `L` frames of a measurement at once, for images and backgrounds that change slowly. The unknown has an
image for each of the frames `idxFG` and the coefficients of the background for each of the frames `idxBG`, which are
interpolated linearly for the frames between them. Both contain the first and the last frame. `S` is the system matrix, and
the columns of `Φ` are the vectors of the background. It has the functions for `Kaczmarz`.
"""
mutable struct TemporalRegularizationOperator{T, V<:AbstractMatrix{T}} <: AbstractMPIOperator{T}
  S::V
  Φ::V
  N::Int
  M::Int
  L::Int # Number of all raw data frames
  idxFG::Vector{Int} # Sampling indices of foreground (sorted)
  idxBG::Vector{Int} # Sampling indices of background (sorted)
  idxCoeffsFG::Vector{Vector{Int}}
  idxCoeffsBG::Vector{Vector{Int}}
  coeffsFG::Vector{Vector{Float32}}
  coeffsBG::Vector{Vector{Float32}}
end



getSizes(Op::TemporalRegularizationOperator) = 
      Op.M÷Op.L, size(Op.S,2), size(Op.Φ,2), length(Op.idxFG), length(Op.idxBG) 
 
function size(TempOp::TemporalRegularizationOperator, i::Int)
  if i==2
    return TempOp.N
  elseif i==1
    return TempOp.M
  else
    error("bounds error")
  end
end
size(TempOp::TemporalRegularizationOperator) = (TempOp.M,TempOp.N)
length(TempOp::TemporalRegularizationOperator) = TempOp.M*TempOp.N

function TemporalRegularizationOperator(S, Φ, L; interpMeth=:linear, idxFG=1:L, idxBG=1:L )

  # check if first and last frame are sampled
  if idxFG[1] != 1 || idxFG[end] != L ||
    idxBG[1] != 1 || idxBG[end] != L
    error("idxFG or idxBG do not contain first and last frame!")
  end

  idxCoeffsFG, idxCoeffsBG, coeffsFG, coeffsBG = 
       calculateInterpolatingCoefficients(L, idxFG, idxBG, interpMeth)

  N = size(S,2)*length(idxFG)+size(Φ,2)*length(idxBG)
  M = size(S,1)*L

  return TemporalRegularizationOperator(S, Φ, N, M, L, idxFG, idxBG, 
                           idxCoeffsFG, idxCoeffsBG, coeffsFG, coeffsBG)
end


function calculateInterpolatingCoefficients(L, idxFG, idxBG, interpMeth)
  idxCoeffsFG = Vector{Vector{Int}}(undef,0)
  idxCoeffsBG = Vector{Vector{Int}}(undef,0)
  coeffsFG = Vector{Vector{Float32}}(undef,0)
  coeffsBG = Vector{Vector{Float32}}(undef,0)

  if interpMeth==:linear
    function help(idx, idxCoeffs, coeffs)
      l = 1
      for j=1:length(idx)
        r = idx[j]:idx[min(j+1,end)]
        #push!(idxCoeffs, [idx[j]])
        push!(idxCoeffs, [j])
        push!(coeffs, [1.0])
        l += 1
        for q=2:length(r)-1
          α = (q-1)/(length(r)-1)
          #push!(idxCoeffs, [idx[j],idx[j+1]] )
          push!(idxCoeffs, [j,j+1] )
          push!(coeffs, [1-α,α] )
          l += 1
        end
      end
    end
    help(idxFG, idxCoeffsFG, coeffsFG)
    help(idxBG, idxCoeffsBG, coeffsBG)
  else
    error("Interpolation method $(interpMeth) is right now not supported")
  end
  return idxCoeffsFG, idxCoeffsBG, coeffsFG, coeffsBG
end


### The following is intended to use the standard kaczmarz method ###

function calculateTraceOfNormalMatrix(Op::TemporalRegularizationOperator, weights)
  return calculateTraceOfNormalMatrix(Op.S, weights)
end

setlambda(::TemporalRegularizationOperator, ::Any) = nothing

getSubIdxRows(k,M) = mod1(k,M), (k-1)÷M+1

function RegularizedLeastSquares.dot_with_matrix_row(Op::TemporalRegularizationOperator, 
                                                     x::AbstractArray{T}, k::Integer) where T
  
  MSub, NSub, Q, J, Γ = getSizes(Op)

  i,l = getSubIdxRows(k, MSub)
  xFG = reshape( view(x, 1:NSub*J), NSub, J)
  xBG = reshape( view(x, (NSub*J+1):(NSub*J+Q*Γ)), Q, Γ)
  
  tmpFG = Op.coeffsFG[l][1] * xFG[:, Op.idxCoeffsFG[l][1]]
  for κ=2:length(Op.idxCoeffsFG[l])
    tmpFG .+= Op.coeffsFG[l][κ] * xFG[:, Op.idxCoeffsFG[l][κ]]
  end

  tmpBG = Op.coeffsBG[l][1] * xBG[:, Op.idxCoeffsBG[l][1]]
  for κ=2:length(Op.idxCoeffsBG[l])
    tmpBG .+= Op.coeffsBG[l][κ] * xBG[:, Op.idxCoeffsBG[l][κ]]
  end

  tmp = zero(T)
  @simd  for n = 1:NSub
    @inbounds tmp += Op.S[i,n]*tmpFG[n] 
  end
  @simd  for q = 1:Q
    @inbounds tmp += Op.Φ[i,q]*tmpBG[q]  
  end
  return tmp
end


function RegularizedLeastSquares.kaczmarz_update!(Op::TemporalRegularizationOperator, 
                                                  x::AbstractArray, k::Integer, β)
  MSub, NSub, Q, J, Γ = getSizes(Op)
  i, l = getSubIdxRows(k, MSub)
  xFG = reshape( view(x, 1:NSub*J), NSub, J)
  xBG = reshape( view(x, (NSub*J+1):(NSub*J+Q*Γ)), Q, Γ)
  
  for κ=1:length(Op.idxCoeffsFG[l])
    α = β * conj(Op.coeffsFG[l][κ])
    #@simd 
    for n = 1:NSub
      #@inbounds 
      xFG[n,Op.idxCoeffsFG[l][κ]] += α * conj(Op.S[i,n])
    end
  end


  for κ=1:length(Op.idxCoeffsBG[l])
    α = β * conj(Op.coeffsBG[l][κ])
    #@simd 
    for q = 1:Q
     # @info q Q
      #@inbounds 
      xBG[q,Op.idxCoeffsBG[l][κ]] += α * conj(Op.Φ[i,q])
    end
  end
  return
end

function RegularizedLeastSquares.rownorm²(Op::TemporalRegularizationOperator, k::Int64)
  i, l = getSubIdxRows(k, size(Op.S, 1))
  return rownorm²(Op.S, i) * sum(abs2, Op.coeffsFG[l]) + rownorm²(Op.Φ, i) * sum(abs2, Op.coeffsBG[l])
end
