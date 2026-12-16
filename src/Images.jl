export writePartToImage!, initImage

# The arrays and images of reconstructions, for scripts that solve without a plan
gridresult(result::Array, grid, ::MPIFile) = gridresult(result, grid, 1)
gridresult(result::Array, grid, sf::AbstractVector{MPIFile}) = gridresult(result, grid, length(sf))
gridresult(result::Array, grid, sf::MultiContrastFile) = gridresult(result, grid, length(sf))
gridresult(result::Array, grid::RegularGridPositions, numcolors::Int64) = gridresult(result, shape(grid), numcolors)
function gridresult(result::Array, shp::AbstractVector{Int64}, numcolors::Int64)
  cArray = Array{Float32}(undef, numcolors, shp..., size(result)[end])
  result = reshape(result, reduce(*, shp), numcolors, :)
  result = permutedims(result, [2, 1, 3])
  cArray[:] = result[:]
  return cArray
end

# the metadata of an image while the measurement is running
const onlineParams = [:version, :uuid, :time, :dfStrength, :acqGradient,
  :scannerFacility, :scannerOperator, :scannerManufacturer, :scannerName,
  :scannerTopology, :acqFramePeriod, :acqNumPeriodsPerFrame, :acqNumAverages,
  :acqStartTime, :acqOffsetField, :acqOffsetFieldShift,
  :dfNumChannels, :dfPhase, :dfBaseFrequency, :dfDivider,
  :dfCycle, :dfWaveform, :rxNumChannels, :rxBandwidth,
  :rxNumSamplingPoints, :rxTransferFunction]

function initImage(bSFs::Union{T,Vector{T}}, bMeas::S, L::Int, numAverages::Int,
                   grid::RegularGridPositions, loadOnlineParams=false) where {T,S<:MPIFile}

  # the number of channels is determined by the number of system matrices
  if isa(bSFs,AbstractVector) || isa(bSFs,MultiContrastFile)
    numcolors = length(bSFs)
    bSF = bSFs[1]
  else
    numcolors = 1
    bSF = bSFs
  end
  # calculate axis
  shp = shape(grid)
  dtframes = acqNumAverages(bMeas)*dfCycle(bMeas)*numAverages
  # initialize raw array
  array = Array{Float32}(undef, numcolors,shp...,L)
  # create image
  meta = loadOnlineParams ? MDFRecoMetadata(bMeas; params=onlineParams) : MDFRecoMetadata(bMeas)
  return recoImage(array, grid, dtframes, meta; space=MPICalibration(uuid(bSF)))
end

function writePartToImage!(image, c, currentIndex::Int, partframes, numAverages)
  # permute c's dimensions into image order
  colorsize = size(image,1)
  spatialsize = size(image,2)*size(image,3)*size(image,4)
  inc = -fld(-length(partframes),numAverages)
  c = reshape(c,spatialsize,colorsize,inc)
  c = permutedims(c,[2,1,3])
  # write c to image
  data = parent(image)
  data[:, :, :, :, currentIndex:currentIndex+inc-1] = reshape(c, size(data)[1:4]..., inc)
  currentIndex += inc
  return currentIndex
end

"""
    recoImage(c, grid::RegularGridPositions, dt, meta; space)

The image of a reconstruction with one patch: the data `c` with the dimensions (contrast, x, y, z,
time) on the reconstruction grid `grid` of the system matrix, in the space of its calibration
(`MPICalibration(uuid(sf))`), frames `dt` seconds apart, with the metadata `meta`. A voxel stands for a
column of the system matrix, so the grid is the calibration grid (or the grid the system matrix was
interpolated to) as it is. `transform_between(space, MPIScanner(), sf, meas)` places it in the
scanner where the fields allow it.
"""
function recoImage(c::AbstractArray{T,5}, grid::RegularGridPositions, dt, meta; space) where {T}
  axes = (contrast=Base.OneTo(size(c, 1)), x=GridAxis(1), y=GridAxis(2), z=GridAxis(3),
          time=NumericAxis(range(0.0, step=Float64(dt), length=size(c, 5)); unit="s"))
  return Tomogram(c, GridGeometry(grid; space); axes, meta)
end

# The noise of an image from its high frequencies, and the ratio of its maximum to it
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
