# Short names for the properties of files that the construction of the operators uses

export squeeze
squeeze(A) = dropdims(A, dims=tuple(findall(([size(A)...].==1))...))

numReceivers(b) = rxNumChannels(b)
measPath(b::BrukerFile) = b.path
measPath(b::MDFFile) = b.filename
gridSize(b::MPIFile) = squeeze(calibSize(b))
gridSizeCommon(bs::MPIFile) = gridSize(bs)
fov(b::MPIFile) = calibFov(b)
sfGradient(b::MPIFile) = diag(acqGradient(b)[:,:,1,1])
sfGradient(b::MPIFile,dim) = sfGradient(b)[dim]
ffPos(b::MPIFile; kargs...) = squeeze(acqOffsetFieldShift(b))
function ffPos(b::Vector{T}; alpha=[0,0,0]) where {T<:BrukerFile} # this seems to be wrong
  fovCenter = zeros(3,length(b))
  for l=1:length(b)
    fovCenter[:,l] = ffPos(b[l], alpha=alpha)
  end
  return fovCenter
end
voxelSize(b::MPIFile) = fov(b) ./ gridSize(b)
voxelSize(bSF::MultiMPIFile) = voxelSize(bSF[1])
sfGradient(bSF::MultiMPIFile,dim) = sfGradient(bSF[1],dim)
dfFov(b) = squeeze(acqFov(b))
MPIFiles.rxNumSamplingPoints(f::Vector{<:MPIFile}) = rxNumSamplingPoints(f[1])
MPIFiles.acqNumPeriodsPerFrame(f::Vector{<:MPIFile}) = acqNumPeriodsPerFrame(f[1])

function filterFrequencies(bSFs::MultiMPIFile; kargs...)
  return union([filterFrequencies(bSF; kargs...) for bSF in bSFs]...)
end
