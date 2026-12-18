export SparseSystemMatrixParameters
"""
    SparseSystemMatrixParameters(; sf, sparseTrafo, freqFilter = SNRThresholdFrequencyFilterParameter(), thresh = 0.0,
                                 redFactor = 0.1, calibBGCorrection = false, tfCorrection = nothing, loadasreal = false,
                                 useDFFoV = false)

The system matrix of the calibration `sf`, compressed in the basis of `sparseTrafo`, such as `"FFT"`, `"DCT-IV"` or
`"DST"`. Each row keeps the fraction `redFactor` of its coefficients, or those above `thresh`. For a
[`MultiContrastFile`](@ref), both can be vectors with a value per contrast. `useDFFoV` uses the field of view of the
drive field in place of that of the calibration. The other fields are those of [`DenseSystemMatrixParameters`](@ref).
"""
@parameter struct SparseSystemMatrixParameters{F <: AbstractFrequencyFilterParameter} <: AbstractSystemMatrixParameters
  sf::MPIFile
  freqFilter::F = SNRThresholdFrequencyFilterParameter()
  sparseTrafo::String
  thresh::Union{Float64, Vector{Float64}} = 0.0
  redFactor::Union{Float64, Vector{Float64}} = 0.1
  calibBGCorrection::Bool = false
  tfCorrection::Union{Bool, Nothing} = nothing
  loadasreal::Bool = false
  useDFFoV::Bool = false
end

function (params::SparseSystemMatrixParameters)(::Type{<:AbstractMPIRecoAlgorithm}, freqs::AbstractVector)
  @debug "Loading the system matrix" file = filepath(params.sf) frequencies = length(freqs) params.sparseTrafo
  return getSF(params.sf, freqs, params.sparseTrafo; loadingkwargs(params)...)
end

function systembasis(params::SparseSystemMatrixParameters, T, arrayType, shape)
  trafo() = createLinearOperator(params.sparseTrafo, T; shape, S = typeof(arrayType{T}(undef, 0)))
  return params.sf isa MultiContrastFile ? DiagOp([trafo() for _ in 1:length(params.sf)]) : trafo()
end
