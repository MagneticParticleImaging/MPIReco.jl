export AbstractFocusFieldPositions, DefaultFocusFieldPositions, CustomFocusFieldPositions, PatchFocusFieldPositions
"""
    AbstractFocusFieldPositions <: AbstractMPIRecoParameters

Supertype of the parameters for focus field positions: [`DefaultFocusFieldPositions`](@ref),
[`CustomFocusFieldPositions`](@ref) and [`PatchFocusFieldPositions`](@ref).
"""
abstract type AbstractFocusFieldPositions <: AbstractMPIRecoParameters end
"""
    DefaultFocusFieldPositions()

The positions stored in the files.
"""
struct DefaultFocusFieldPositions <: AbstractFocusFieldPositions end
"""
    CustomFocusFieldPositions(positions)

Given positions, a matrix with a column for each patch or system matrix in meters.
"""
@parameter struct CustomFocusFieldPositions{T<:AbstractArray} <: AbstractFocusFieldPositions
  positions::T
end
"""
    PatchFocusFieldPositions()

For system matrices: each was calibrated at the position of its patch of the measurement.
"""
struct PatchFocusFieldPositions <: AbstractFocusFieldPositions end

# the positions of the patches, and of the system matrices
patchpositions(::DefaultFocusFieldPositions, patches::PatchGeometry) = patches.positions
patchpositions(ffPos::CustomFocusFieldPositions, patches::PatchGeometry) = ffPos.positions
calibpositions(::DefaultFocusFieldPositions, sf::MultiMPIFile, positions) = reduce(hcat, [vec(ffPos(file)) for file in sf])
calibpositions(ffPos::CustomFocusFieldPositions, sf::MultiMPIFile, positions) = ffPos.positions
calibpositions(::PatchFocusFieldPositions, sf::MultiMPIFile, positions) = positions

export AbstractMultiPatchOperatorParameter
"""
    AbstractMultiPatchOperatorParameter <: AbstractMPIRecoParameters

Supertype of the parameters that assign the system matrices to the patches of a [`MultiPatchOperator`](@ref).
"""
abstract type AbstractMultiPatchOperatorParameter <: AbstractMPIRecoParameters end

export ExplicitMultiPatchParameter
"""
    ExplicitMultiPatchParameter(; mapping = nothing, calibBGCorrection = false, tfCorrection = true,
                                SFGridCenter = zeros(0, 0), systemMatrices = nothing, gridsize = nothing, fov = nothing,
                                grid = nothing)

Assigns the system matrix `mapping[k]` to the patch `k`. Without a mapping, each patch has its own system matrix in the
order of the files. `systemMatrices` are used in place of those of the files, and `SFGridCenter`, `gridsize` and `fov`,
with a column per system matrix, replace the grids of the files. `grid` is the grid of the image.
"""
@parameter struct ExplicitMultiPatchParameter <: AbstractMultiPatchOperatorParameter
  mapping::Union{Nothing, Vector{Int64}} = nothing
  calibBGCorrection::Bool = false
  tfCorrection::Bool = true
  SFGridCenter::AbstractArray = zeros(0,0)
  systemMatrices::Union{Nothing, AbstractArray} = nothing
  gridsize::Union{Nothing, AbstractArray} = nothing
  fov::Union{Nothing, AbstractArray} = nothing
  grid::Union{Nothing, RegularGridPositions} = nothing
end
operatorkwargs(params::ExplicitMultiPatchParameter, patches) =
  (; toKwargs(params; ignore = [:calibBGCorrection])..., bgCorrection = params.calibBGCorrection,
     mapping = something(params.mapping, collect(1:length(patches))))

export RegularMultiPatchOperatorParameter
"""
    RegularMultiPatchOperatorParameter(; calibBGCorrection = false, roundPatches = false, tfCorrection = true)

Assigns to each patch the system matrix of the same gradient with the nearest position. `roundPatches` moves the patches
to the nearest voxel of the grid, which saves system matrices that are interpolated to the positions between them.
"""
@parameter struct RegularMultiPatchOperatorParameter <: AbstractMultiPatchOperatorParameter
  calibBGCorrection::Bool = false
  roundPatches::Bool = false
  tfCorrection::Bool = true
end
operatorkwargs(params::RegularMultiPatchOperatorParameter, patches) =
  (; toKwargs(params; ignore = [:calibBGCorrection])..., bgCorrection = params.calibBGCorrection)

export MultiPatchParameters
"""
    MultiPatchParameters(; sf, freqFilter = SNRThresholdFrequencyFilterParameter(),
                         opParams = RegularMultiPatchOperatorParameter(), ffPos = DefaultFocusFieldPositions(),
                         ffPosSF = DefaultFocusFieldPositions())

The [`MultiPatchOperator`](@ref) for a measurement with several focus field positions, from the system matrices `sf`.
`opParams` assigns the system matrices to the patches. `ffPos` and `ffPosSF` are the positions of the patches and of the
system matrices. The image lies in the space of the scanner. The preprocessing has to give a value per patch, see
[`PatchPreProcessingParameters`](@ref) and [`PeriodicMotionPreProcessing`](@ref).
"""
@parameter struct MultiPatchParameters{F <: AbstractFrequencyFilterParameter, O <: AbstractMultiPatchOperatorParameter,
                                       FF <: AbstractFocusFieldPositions, FFSF <: AbstractFocusFieldPositions} <: AbstractImagingModelParameters
  sf::MultiMPIFile
  freqFilter::F = SNRThresholdFrequencyFilterParameter()
  opParams::O = RegularMultiPatchOperatorParameter()
  ffPos::FF = DefaultFocusFieldPositions()
  ffPosSF::FFSF = DefaultFocusFieldPositions()
end
frequencies(params::MultiPatchParameters, algoT) = params.freqFilter(algoT, params.sf)
needsmeasurement(::MultiPatchParameters) = true

function (params::MultiPatchParameters)(::Type{<:AbstractMPIRecoAlgorithm}, freqs::AbstractVector,
                                        solver::Type{<:AbstractLinearSolver}, patches::PatchGeometry)
  @debug "Building the multi-patch operator" patches = length(patches) systemmatrices = length(params.sf)
  positions = patchpositions(params.ffPos, patches)
  op = MultiPatchOperator(params.sf, freqs; operatorkwargs(params.opParams, patches)..., FFPos = positions,
                          FFPosSF = calibpositions(params.ffPosSF, params.sf, positions), gradient = patches.gradients)
  return ImagingModel(op; grid = scannergrid(op.grid, params.sf, patches), frequencies = freqs)
end

# The grid of the operator in the scanner in meters. The voxels of a system matrix scale with the gradient.
function scannergrid(grid::RegularGridPositions, sf::MPIFile, patches::PatchGeometry)
  spacing_ = voxelSize(sf) .* gradientRatio(sf, patches.gradients)
  origin = fieldOfViewCenter(grid) .- 0.5 .* fieldOfView(grid) .+ 0.5 .* spacing(grid)
  return GridGeometry(Tuple(shape(grid)); spacing = Tuple(spacing_), origin = Tuple(origin), space = MPIScanner())
end
