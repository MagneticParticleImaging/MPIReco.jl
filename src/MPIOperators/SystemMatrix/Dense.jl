# The columns of S are the frequency components. Each gives two columns, its real and its imaginary part, which is the order of
# `MPIFiles.returnasreal` for a measurement. The result is an array in memory, whose rows Kaczmarz can use.
function converttoreal(S::AbstractMatrix{Complex{T}}) where T
  result = Matrix{T}(undef, size(S, 1), 2 * size(S, 2))
  for l in axes(S, 2)
    @views result[:, 2l-1] .= real.(S[:, l])
    @views result[:, 2l] .= imag.(S[:, l])
  end
  return result
end
# the same values for the voxels of the calibration `f`, with the imaginary below the real part
function converttoreal(S::AbstractArray{Complex{T}}, f) where T
  N = prod(calibSize(f))
  return reshape(converttoreal(reshape(S, N, :)), 2 * N, :)
end

getSF(f::MPIFile; recChannels=1:numReceivers(f), kargs...) = getSF(f, filterFrequencies(f, recChannels=recChannels); kargs...)

function getSF(bSF::MPIFile,saveto::String;recChannels=1:numReceivers(bSF),kargs...)
  S,grid = getSF(bSF,filterFrequencies(bSF, recChannels=recChannels);bgCorrection=false,returnasmatrix=true,kargs...)
  if !isempty(saveto)
    @info "Saving transformed SystemMatrix..."
    params=MPIFiles.loadDataset(bSF)
    bG = params[:measData][acqNumFGFrames(bSF)+1:end,:,:,:]
    params[:measData]=vcat(reshape(S,size(S,1),Int(size(S,2)/3),3,1),bG)
    params[:acqNumFrames]=size(vcat(reshape(S,size(S,1),Int(size(S,2)/3),3,1),bG),1)
    # Turn SVectors to Vectors for HDF5 write
    params[:calibFov]=Vector(grid.fov)
    params[:calibSize]=Vector(grid.shape)
    params[:calibFovCenter]=Vector(grid.center)
    # Wann ist diese Zuordnung nicht einfach fortlaufend..dieser Fall ist so nicht abgedeckt
    params[:measIsBGFrame]=(i-> i in collect(size(S,1)+1:size(S,1)+size(bG,1))).(collect(1:size(S,1)+size(bG,1)))
    saveasMDF(saveto, params)
  end
  return S,grid
end

function getSF(bSF::MPIFile, frequencies; returnasmatrix = true, procno::Integer=1,
               bgcorrection=false, bgCorrection=bgcorrection, loadasreal=false,
	             gridsize=collect(calibSize(bSF)), numPeriodAverages=1,numPeriodGrouping=1,
	             fov=calibFov(bSF), center=calibFovCenter(bSF),deadPixels=nothing, kargs...)

  nFreq = rxNumFrequencies(bSF)

  numPeriods = div(acqNumPeriodsPerFrame(bSF),numPeriodGrouping*numPeriodAverages)

  S = getSystemMatrix(bSF, frequencies, bgCorrection=bgCorrection,
                      numPeriodAverages=numPeriodAverages,
                      numPeriodGrouping=numPeriodGrouping; kargs...)

  if deadPixels != nothing
    #repairDeadPixels(S,gridsize,deadPixels)
    @info "Repairing deadPixels..."
    S = repairSM(S,RegularGridPositions(calibSize(bSF),calibFov(bSF),calibFovCenter(bSF)),deadPixels)
  end

  if collect(gridsize) != collect(calibSize(bSF)) ||
    center != calibFovCenter(bSF) ||
    fov != calibFov(bSF)

    origin = RegularGridPositions(calibSize(bSF),calibFov(bSF),calibFovCenter(bSF))
    target = RegularGridPositions(gridsize,fov,center)

    if any(fov .> calibFov(bSF))
      #round.(Int,(fov .- origin.fov).*(origin.shape./(2 .* origin.fov)))
      if gridsize == collect(calibSize(bSF))
        gridsize_new = round.(Int, fov .* origin.shape ./ (2 * origin.fov),RoundNearestTiesUp) * 2
        @info "You selected a customized (bigger) FOV, without selecting a bigger grid. Thus, an Extrapolation to
the new FOV is followed by an Interpolation to the old grid-size, leading to a change in gridpoint-size. If you want
to roughly keep the original gridpoint-size, define the key-word gridsize = $gridsize_new,
alongside to your FOV-selection."
      end
      S,origin = extrapolateSM(S,origin,fov)
      # alternativ ginge direkt: extrapolateSM(SM, grid, fov)
    end

    @debug "Perform SF Interpolation..."

    SInterp = zeros(eltype(S),prod(gridsize),length(frequencies)*numPeriods)
    for k=1:length(frequencies)*numPeriods
      A = MPIFiles.interpolate(reshape(S[:,k],origin.shape...), origin, target)
      SInterp[:,k] = vec(A)
    end
    S = SInterp
    grid = target
  elseif !isnothing(fov)
    grid = RegularGridPositions(calibSize(bSF),calibFov(bSF),calibFovCenter(bSF))
  else
    grid = RegularGridPositions(calibSize(bSF),ones(Float64, length(calibSize(bSF))),zeros(Float64, length(calibSize(bSF))))
  end
  
  if loadasreal
    S = converttoreal(reshape(S, prod(gridsize), :))
    resSize = [gridsize..., 2*length(frequencies)*numPeriods]
  else
    resSize = [gridsize...,length(frequencies)*numPeriods]
  end

  if returnasmatrix
    return reshape(S,prod(resSize[1:end-1]),resSize[end]), grid
  else
    return squeeze(reshape(S,resSize...)), grid
  end
end

"""
This function reads the component belonging to the given mixing-factors und channel from the given MPIfile.\n
In the case of a 2D systemfunction, the third dimension is added.
"""
function getSF(bSF::MPIFile, mx::Int, my::Int, mz::Int, recChan::Int; bgcorrection=true)
  maxFreq  = rxNumFrequencies(bSF)
  freq = mixFactorToFreq(bSF, mx, my, mz)
  freq = clamp(freq,0,maxFreq-1)
  SF, grid = getSF(bSF, [CartesianIndex(freq + 1, recChan)]; returnasmatrix = true, bgcorrection)
  N = calibSize(bSF)
  SF = reshape(SF,N[1],N[2],N[3])

  return SF
end
