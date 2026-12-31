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
@parameter struct SparseSystemMatrixParameters{F <: AbstractFrequencyFilterParameter, SF <: MPIFile} <: AbstractSystemMatrixParameters
  "Calibration with the system matrix, an `MPIFile` or a `MultiContrastFile` with one per tracer."
  sf::SF
  "Selection of the frequency components."
  freqFilter::F = SNRThresholdFrequencyFilterParameter()
  "Transform that compresses the system matrix."
  sparseTrafo::String
  "Keep the coefficients of a row above this fraction of the largest one, instead of a fixed number."
  thresh::Union{Float64, Vector{Float64}} = 0.0
  "Fraction of the coefficients of a row to keep. Smaller values need less memory."
  redFactor::Union{Float64, Vector{Float64}} = 0.1
  "Subtract the background measurements of the calibration."
  calibBGCorrection::Bool = false
  "Correct the transfer function of the receiver. By default if the file has one."
  tfCorrection::Union{Bool, Nothing} = nothing
  "Load the real and imaginary parts as real numbers."
  loadasreal::Bool = false
  "Use the field of view of the drive field, not that of the calibration."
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
