export AbstractSystemMatrixGriddingParameter
"""
    AbstractSystemMatrixGriddingParameter <: AbstractMPIRecoParameters

Supertype of the parameters for the grid of a system matrix, [`NoGridding`](@ref) and
[`SystemMatrixGriddingParameter`](@ref).
"""
abstract type AbstractSystemMatrixGriddingParameter <: AbstractMPIRecoParameters end

export NoGridding
"""
    NoGridding()

Keeps the grid of the calibration.
"""
struct NoGridding <: AbstractSystemMatrixGriddingParameter end

export SystemMatrixGriddingParameter
"""
    SystemMatrixGriddingParameter(; gridsize = nothing, fov = nothing, center = nothing, deadPixels = nothing)
    SystemMatrixGriddingParameter(file::MPIFile)

Interpolates the system matrix to a grid with `gridsize` voxels and the field of view `fov` around `center`, both in
meters. Values that are `nothing` are those of the calibration. `deadPixels` are the indices of positions whose
calibration failed, they are interpolated from their neighbors.
"""
@parameter struct SystemMatrixGriddingParameter <: AbstractSystemMatrixGriddingParameter
  gridsize::Union{Nothing, Vector{Int64}} = nothing
  fov::Union{Nothing, Vector{Float64}} = nothing
  center::Union{Nothing, Vector{Float64}} = nothing
  deadPixels::Union{Nothing, Vector{Int64}} = nothing
end

SystemMatrixGriddingParameter(file::MPIFile) = SystemMatrixGriddingParameter(
  gridsize = calibSize(file),
  fov = calibFov(file),
  center = calibFovCenter(file)
)

export defaultParameterTfCorrection, defaultParameterGridSize, defaultParameterCalibCenter, defaultParameterCalibFov
defaultParameterTfCorrection(new::MPIFile) = rxHasTransferFunction(new)
defaultParameterGridSize(new::MPIFile) = gridSizeCommon(new)
defaultParameterCalibCenter(new::MPIFile) = calibFovCenter(new)
defaultParameterCalibFov(new::MPIFile) = calibFov(new)


export DenseSystemMatrixParameters
"""
    DenseSystemMatrixParameters(; sf, freqFilter = SNRThresholdFrequencyFilterParameter(), gridding = NoGridding(),
                                calibBGCorrection = false, tfCorrection = nothing, loadasreal = false)

The system matrix of the calibration `sf`.

* `freqFilter` chooses the frequency components.
* `gridding` interpolates to another grid, [`NoGridding`](@ref) keeps the grid of the calibration.
* `calibBGCorrection` subtracts the background measurements of the calibration.
* `tfCorrection` applies the transfer function, by default if the file has one.
* `loadasreal` loads the real and imaginary parts as real numbers.

For a calibration with several periods per frame, `numPeriodGrouping` of the frequency filter and the preprocessing chooses
how they are read: with 1, each period is a patch, and the rows are the frequency components of every patch. With the
number of patches, all periods form one long period, and the data is reconstructed as a single patch.
"""
@parameter struct DenseSystemMatrixParameters{F <: AbstractFrequencyFilterParameter, G <: AbstractSystemMatrixGriddingParameter} <: AbstractSystemMatrixParameters
  sf::MPIFile
  freqFilter::F = SNRThresholdFrequencyFilterParameter()
  gridding::G = NoGridding()
  calibBGCorrection::Bool = false
  tfCorrection::Union{Bool, Nothing} = nothing
  loadasreal::Bool = false
end

function (params::DenseSystemMatrixParameters)(::Type{<:AbstractMPIRecoAlgorithm}, freqs::AbstractVector)
  @debug "Loading the system matrix" file = filepath(params.sf) frequencies = length(freqs)
  return getSF(params.sf, freqs, nothing; loadingkwargs(params)...)
end
