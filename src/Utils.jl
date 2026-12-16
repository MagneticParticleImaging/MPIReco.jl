export consistenceCheck, generateHeaderDictOnline
import Base: ndims
import MPIFiles: calibSize, calibFov, filterFrequencies
if VERSION >= v"1.0.0"
  export squeeze
else
  import Base: squeeze
end
squeeze(A) = dropdims(A, dims=tuple(findall(([size(A)...].==1))...))

gridresult(result::Array, grid, ::MPIFile) = gridresult(result, grid, 1)
gridresult(result::Array, grid, sf::AbstractVector{MPIFile}) = gridresult(result, grid, length(sf))
gridresult(result::Array, grid::RegularGridPositions, numcolors::Int64) = gridresult(result, shape(grid), numcolors)
function gridresult(result::Array, shp::AbstractVector{Int64}, numcolors::Int64)
  cArray = Array{Float32}(undef, numcolors, shp..., size(result)[end])
  result = reshape(result, reduce(*, shp), numcolors, :)
  result = permutedims(result, [2, 1, 3])
  cArray[:] = result[:]
  return cArray
end

"""
    gridresult(result::Tomogram)

The real part of a solution with the dimensions (x, y, z, contrast, frame) as an array with the dimensions (contrast,
x, y, z, frame).
"""
gridresult(result::Tomogram) = permutedims(Float32.(real.(parent(result))), (4, 1, 2, 3, 5))

function generateHeaderDict(bSF::MPIFile, b::MPIFile)
  #header["spatialorder"] TODO
  header = loadMetadata(b)
  header[:datatype] = "MPI"
  header[:dim] = ndims(b)
  header[:size] = calibSize(bSF)
  return header
end


const onlineParams = [:version, :uuid, :time, :dfStrength, :acqGradient,
  :scannerFacility, :scannerOperator, :scannerManufacturer, :scannerName,
  :scannerTopology, :acqFramePeriod, :acqNumPeriodsPerFrame, :acqNumAverages,
  :acqStartTime, :acqOffsetField, :acqOffsetFieldShift,
  :dfNumChannels, :dfPhase, :dfBaseFrequency, :dfDivider,
  :dfCycle, :dfWaveform, :rxNumChannels, :rxBandwidth,
  :rxNumSamplingPoints, :rxTransferFunction] # needs to be extended
  # :tracerName, :tracerBatch, :tracerVendor, :tracerVolume, :tracerConcentration,
  # :tracerSolute, :tracerInjectionTime,
function generateHeaderDictOnline(bSF::MPIFile, b::MPIFile)
   header = loadMetadata(b, onlineParams)
   header["datatype"] = "MPI"
   header["dim"] = ndims(b)
   header["size"] = calibSize(bSF)
  return header
end

# multi patch fallback
generateHeaderDict(bSF::MPIFile, b::Vector) = generateHeaderDict(bSF,b[1])

function consistenceCheck(bSF::MPIFile, bMeas::MPIFile)
  if !(isnothing(acqGradient(bSF)) || isnothing(acqGradient(bMeas))) # /acquisition/gradient is optional
    gSF = acqGradient(bSF)[:,:,1,1]
    gMeas = acqGradient(bMeas)[:,:,1,1]
    if gSF != gMeas
      @warn("The gradient strength of the system matrix ($gSF T/m) does not fit to the measurements ($gMeas T/m)!")
    end
  end

  dfSF = dfStrength(bSF)
  dfMeas = dfStrength(bMeas)
  if dfSF[:,1] != dfMeas[:,1]
    @warn("The drive-field strength of the system matrix ($dfSF mT) does not fit to the measurements ($dfMeas mT)!")
  end

  hasTransSF = rxHasTransferFunction(bSF)
  hasTransMeas = rxHasTransferFunction(bMeas)
  if (hasTransSF == hasTransMeas) && (hasTransSF == true)
    if (rxTransferFunctionFileName(bSF) == rxTransferFunctionFileName(bMeas)) && !isnothing(rxTransferFunctionFileName(bSF))
      if (rxTransferFunction(bSF) != rxTransferFunction(bMeas))
        @warn("Transfer functions of system matrix and measurement have the same file name but the actual transfer function data is different!!!")
      end
    elseif (rxTransferFunctionFileName(bSF) != rxTransferFunctionFileName(bMeas))
      @warn("Sytem matrix and measurement has been corrected with different transfer functions!!!.
      SF correction: $(rxTransferFunctionFileName(bSF)), Meas correction: $(rxTransferFunctionFileName(bMeas))")
    end
  elseif (hasTransSF != hasTransMeas)
    @warn("Check transfer function correction: SF corrected: $(hasTransSF), Meas corrected: $(hasTransMeas) .")
  end

end

function consistenceCheck(bSFs::Vector{T}, bMeas::MPIFile) where {T<:MPIFile}
  for bSF in bSFs
    consistenceCheck(bSF,bMeas)
  end
end

function consistenceCheck(bSF::MPIFile, bMeass::Vector{T}) where {T<:MPIFile}
  for bMeas in bMeass
    consistenceCheck(bSF,bMeas)
  end
end
function consistenceCheck(bSFs::Vector{T}, bMeass::Vector{T}) where {T<:MPIFile}
  for i = 1:length(bMeass)
    bMeas=bMeass[i]
    bSF=bSFs[i]
    consistenceCheck(bSF,bMeas)
  end
end

### deprecated function names
acqDate(b) = acqStartTime(b)
subjectName(b) = experimentSubject(b)
scanName(b) = experimentName(b)
expno(b) = experimentNumber(b)
numAverages(b) = acqNumAverages(b)
frequencies(b) = rxFrequencies(b)
operator(b) = scannerOperator(b)
numReceivers(b) = rxNumChannels(b)
bandwidth(b) = rxBandwidth(b)
tracer(b) = tracerName(b)
description(b) = experimentDescription(b)
getSNRAllFrequencies(b) = calibSNR(b)[:,:,1]
measPath(b::BrukerFile) = b.path
measPath(b::MDFFile) = b.filename
gridSize(b::MPIFile) = squeeze(calibSize(b))
gridSizeCommon(bs::MPIFile) = gridSize(bs)
fov(b::MPIFile) = calibFov(b)
sfGradient(b::MPIFile) = diag(acqGradient(b)[:,:,1,1])
sfGradient(b::MPIFile,dim) = sfGradient(b)[dim]
numFreq(b::MPIFile) = rxNumFrequencies(b)
ffPos(b::MPIFile; kargs...) = squeeze(acqOffsetFieldShift(b))
function ffPos(b::Vector{T}; alpha=[0,0,0]) where {T<:BrukerFile} # this seems to be wrong
  fovCenter = zeros(3,length(b))
  for l=1:length(b)
    fovCenter[:,l] = ffPos(b[l], alpha=alpha)
  end
  return fovCenter
end
numScans(b) = acqNumFrames(b)
dfcycle(b::MPIFile) = dfCycle(b)
ndims(b::MPIFile) = sum( (dfStrength(b) .> 0.00001) )
numPatches(b) = acqNumPeriodsPerFrame(b)
voxelSize(b::MPIFile) = fov(b) ./ gridSize(b)
voxelVolume(b::MPIFile) = prod( voxelSize(b) ) * 1000 #in Liter
dfFov(b) = squeeze(acqFov(b))
numTimePoints(b::MPIFile) = rxNumSamplingPoints(b)
MPIFiles.rxNumSamplingPoints(f::Vector{<:MPIFile}) = rxNumSamplingPoints(f[1])
MPIFiles.acqNumPeriodsPerFrame(f::Vector{<:MPIFile}) = acqNumPeriodsPerFrame(f[1])


# Multi-Patch setting
function filterFrequencies(bSFs::MultiMPIFile; kargs...)
  return union([filterFrequencies(bSF; kargs...) for bSF in bSFs]...)
end

function rowEnergy(A::AbstractMatrix{Complex{T}}) where T
  M = size(A,1)
  energy = zeros(T, M)
  for m=1:M
    energy[m] = sqrt(rownorm²(A,m))
  end

  return energy
end

function rowEnergy(A::AbstractMatrix{T}) where {T<:Real}
  M = size(A,1)
  energy = zeros(T, M)
  for m=1:M
    energy[m] = sqrt(rownorm²(A,m))
  end

  return energy
end

function normalizeRows!(A::AbstractMatrix, u)
  energy = rowEnergy(A)
  for m=1:length(energy)
    if energy[m] > 0
      A[:,m] /= energy[m]
      u[m,:] /= energy[m]
    end
  end

  return energy
end

function calculateNoise(x; sizeRegion = 5)
  xHat = fft(x)

  multIdx = UnitRange{Int64}[]
  for d=1:ndims(x)
    sr = floor(Int, min(size(xHat,d)/2-1, sizeRegion) )
    push!(multIdx, floor(Int,size(xHat,d)/2-sr):floor(Int,size(xHat,d)/2+sr))
  end

  xHatSub = (xHat[multIdx...])[:]

  noise = norm(xHatSub, 2) / sqrt(length(xHatSub)*length(xHat) )

  # sigma = weight*sqrt(1/(N-1))*norm(S,2); from Alex code

  return noise
end


function calculateSNR(x)
  signal = norm(x[:],Inf)
  noise = calculateNoise(x)

  if noise == 0 || signal == 0
    SNR = 0
  else
    SNR = signal/noise
  end
  return SNR
end


function calculateTraceOfNormalMatrix(A::AbstractMatrix, weights::Vector)
  energy = rowEnergy(A)

  trace = norm(weights[1:size(A)[1]] .* energy)^2
  return trace
end

function calculateTraceOfNormalMatrix(A::AbstractMatrix, weights::Nothing)
  energy = rowEnergy(A)
  return  norm(energy)^2
end

function constraint!(x, enforcePositive, enforceReal)
  enforceReal ? enfReal!(x) : nothing
  enforcePositive ? enfPos!(x) : nothing
end

softThreshold(x,sigma) = (abs(x) > sigma)*sign(x)*(abs(x)-sigma)

function gradientRatio(sf::MPIFile, data::MPIFile)
  if ismissing(acqGradient(sf)) || isnothing(acqGradient(sf)) || ismissing(acqGradient(data)) || isnothing(acqGradient(data))
    return 1.0
  elseif iszero(acqGradient(sf)[1]) || iszero(acqGradient(data)[1])
    throw(ArgumentError("a file stores a zero selection field gradient; placing patches by their focus field " *
                        "positions needs the gradients"))
  else 
    return acqGradient(sf)[1] / acqGradient(data)[1]
  end
end

"""
    recoImage(c, grid::RegularGridPositions, dt, meta; space)

The image of a reconstruction with one patch: the data `c` with the dimensions (contrast, x, y, z,
time) on the reconstruction grid `grid` of the system matrix, in the space of its calibration
(`MPICalibration(uuid(sf))`), frames `dt` apart, with the metadata `meta`. A voxel stands for a
column of the system matrix, so the grid is the calibration grid (or the grid the system matrix was
interpolated to) as it is. `transform_between(space, MPIScanner(), sf, meas)` places it in the
scanner where the fields allow it.
"""
function recoImage(c::AbstractArray{T,5}, grid::RegularGridPositions, dt, meta; space) where {T}
  axes = (contrast=Base.OneTo(size(c, 1)), x=GridAxis(1), y=GridAxis(2), z=GridAxis(3),
          time=NumericAxis(range(0.0, step=Float64(ustrip(u"s", dt)), length=size(c, 5)); unit="s"))
  return Tomogram(c, GridGeometry(grid; space); axes, meta)
end

"""
    recoImage(c, pixspacing, offset, dt, meta)

The image of a reconstruction: the data `c` with the dimensions (contrast, x, y, z, time) as a
`Tomogram` on a grid in `MPIScanner` coordinates (mm) with the spacing `pixspacing` and the first
voxel center `offset` (lengths with a unit), frames `dt` apart (a time with a unit), and the
metadata `meta`. Reconstructions that combine patches by their focus field positions use it.
"""
function recoImage(c::AbstractArray{T,5}, pixspacing, offset, dt, meta) where {T}
  # an axis with one voxel and no extent (a 2D grid) keeps the spacing 0
  g = GridGeometry(size(c)[2:4]; spacing=Tuple(ustrip.(u"mm", pixspacing)), origin=Tuple(ustrip.(u"mm", offset)),
                   space=MPIScanner())
  axes = (contrast=Base.OneTo(size(c, 1)), x=GridAxis(1), y=GridAxis(2), z=GridAxis(3),
          time=NumericAxis(range(0.0, step=Float64(ustrip(u"s", dt)), length=size(c, 5)); unit="s"))
  return Tomogram(c, g; axes, meta)
end
