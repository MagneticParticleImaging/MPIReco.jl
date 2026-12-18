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
    SystemMatrixGriddingParameter(; gridsize = [1, 1, 1], fov = [0.0, 0.0, 0.0], center = [0.0, 0.0, 0.0], deadPixels = nothing)
    SystemMatrixGriddingParameter(file::MPIFile)

Interpolates the system matrix to a grid with `gridsize` voxels and the field of view `fov` around `center`, both in
meters. The grid of the calibration `file` gives the values of its file. `deadPixels` are the indices of positions whose
calibration failed, they are interpolated from their neighbors.
"""
@parameter struct SystemMatrixGriddingParameter <: AbstractSystemMatrixGriddingParameter
  gridsize::Vector{Int64} = [1, 1, 1]
  fov::Vector{Float64} = [0.0, 0.0, 0.0]
  center::Vector{Float64} = [0.0,0.0,0.0]
  deadPixels::Union{Nothing, Vector{Int64}} = nothing
end

SystemMatrixGriddingParameter(file::MPIFile) = SystemMatrixGriddingParameter(
  gridsize = calibSize(file),
  fov = calibFov(file),
  center = calibFovCenter(file)
)

export defaultParameterTfCorrection, defaultParameterGridSize, defaultParameterCalibCenter, defaultParameterCalibFov
defaultParameterTfCorrection(new::MPIFile) = rxHasTransferFunction(new)
defaultParameterTfCorrection(new::Missing) = missing
defaultParameterGridSize(new::MPIFile) = gridSizeCommon(new)
defaultParameterGridSize(new::Missing) = missing
defaultParameterCalibCenter(new::MPIFile) = calibFovCenter(new)
defaultParameterCalibCenter(new::Missing) = missing
defaultParameterCalibFov(new::MPIFile) = calibFov(new)
defaultParameterCalibFov(new::Missing) = missing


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
