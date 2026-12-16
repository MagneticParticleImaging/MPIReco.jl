##### Sparse getSF #########
function getSF(bSF::MPIFile, frequencies, sparseTrafo::AbstractString; thresh = 0.0, redFactor = 0.1, kargs...)
	return transformAndGetSparseSF(bSF, frequencies, sparseTrafo, thresh, redFactor; kargs...)
end


# transforms selected frequencies, do compression end return sparse matrix
# parameter globalComp: if true, each frequency gets the same number of non-zero entries
#						if false, the number of non-zero entries is determined by a changing threshold
function transformAndGetSparseSF(bSF::MPIFile,frequencies,sparseTrafo::String, thresh::Float64, redFactor::Float64; bgcorrection=false, bgCorrection=bgcorrection,
    loadasreal=false, compAna=nothing, combine=true, useCOM=false, depth=4, useDFFoV=false, kargs...)

    if loadasreal && sparseTrafo == "FFT"
      throw(ArgumentError("the coefficients of an FFT are complex, loadasreal needs a real transform such as DCT-IV"))
    end

    if useDFFoV
      #z = findCenterOfDfFov(bSF;dispRes=false,combine=combine,useCOM=useCOM,depth=depth)

      dfFovSize=dfFov(bSF)
      fovSize=calibFov(bSF)
      gridSF=calibSize(bSF)
      # adding one and floor afterwards to avoid zeros in the grid
      dfGridSize = floor.(Int, gridSF .* dfFovSize ./ fovSize .+ 1)

      origin = RegularGridPositions(calibSize(bSF),calibFov(bSF),[0.0,0.0,0.0])
      grid = RegularGridPositions(dfGridSize, dfFovSize, [0.0,0.0,0.0])
    else
      grid = RegularGridPositions(calibSize(bSF),calibFov(bSF),[0.0,0.0,0.0])
    end

    basisTrafo = createLinearOperator(sparseTrafo, ComplexF32; shape=tuple(shape(grid)...))

    nFreq = rxNumFrequencies(bSF)*rxNumChannels(bSF)
    N = length(grid)
    NRed = max(1,floor(Int,redFactor*N))
    l = length(frequencies)

    buffer = zeros(ComplexF32, N)
    indices = [zeros(Int32,1) for i=1:l]
    data = [zeros(ComplexF32,1) for i=1:l]
    numCoeff = zeros(Int32,l)

    for k = 1:l
        SF = vec(map(ComplexF32, systemMatrix(bSF, frequencies[k], bgCorrection) ))

        if useDFFoV
          A = MPIFiles.interpolate(reshape(SF,shape(origin)...), origin, grid)
          buffer = vec(A)
        else
          buffer = SF
        end

        buffer[:] = transpose(basisTrafo) * buffer
        # compression
        if thresh == 0.0
            # the rows of a sparse matrix have to be in order
            indices[k] = sort(partialsortperm(abs.(buffer), 1:NRed, rev = true))
        else
            max, = findmax(abs.(buffer))
            t = thresh*max
            indices[k] = findall(x->x>t,abs.(buffer))
        end
        numCoeff[k] = length(indices[k])
        data[k] = buffer[indices[k]]
        #calcSigmaStep(compAna,buffer,indices[k],k)
    end

    @info "compression factor = $(sum(numCoeff)/(N*l)) numCoeff = $(sum(numCoeff)/(l))" 

    sparse = loadsparsedata(bSF,data,indices,l,N,numCoeff,loadasreal)

    return sparse, grid
end

# The sparse matrix with the coefficients `data[k]` at the rows `indices[k]` of column `k`. With `loadasreal`, each column gives
# two, its real and its imaginary part, as in `converttoreal`.
function loadsparsedata(f,data,indices,l,nPos,numCoeff,loadasreal::Bool)
  if loadasreal
    data = [part.(column) for column in data for part in (real, imag)]
    indices, numCoeff = repeat(indices, inner = 2), repeat(numCoeff, inner = 2)
  end
  indptr = cumsum([1; Int64.(numCoeff)])
  return SparseMatrixCSC(nPos, length(data), indptr, Int64.(reduce(vcat, indices)), reduce(vcat, data))
end

# transforms selected frequencies, do compression end return sparse matrix for each contrast
# Either applies thresh or redFactor to all contrasts. Scalar values are applied for all, use vectors to control value of each
function transformAndGetSparseSF(bSF::MultiContrastFile,frequencies,sparseTrafo::String, thresh::Float64, redFactor::Float64; kwargs...)
  return transformAndGetSparseSF(bSF, frequencies, sparseTrafo, fill(thresh, length(bSF)), fill(redFactor, length(bSF)); kwargs...)
end
function transformAndGetSparseSF(bSF::MultiContrastFile,frequencies,sparseTrafo::String, thresh::Float64, redFactor::Vector{Float64}; kwargs...)
  return transformAndGetSparseSF(bSF, frequencies, sparseTrafo, fill(thresh, length(bSF)), redFactor; kwargs...)
end
function transformAndGetSparseSF(bSF::MultiContrastFile,frequencies,sparseTrafo::String, thresh::Vector{Float64}, redFactor::Float64; kwargs...)
  return transformAndGetSparseSF(bSF, frequencies, sparseTrafo, thresh, fill(redFactor, length(bSF)); kwargs...)
end

function transformAndGetSparseSF(bSF::MultiContrastFile,frequencies,sparseTrafo::String, thresh::Vector{Float64}, redFactor::Vector{Float64}; kwargs...)
  # Check thresh
  if !all(iszero, thresh)
    if length(thresh) != length(bSF)
      throw(ArgumentError("Multi-Contrast Compression via thresholding requires as many thresholds as system matrix, found $(length(thresh)), expected $(length(bSF))"))
    else
      # Set the "other" parameter to zero
      redFactor = zeros(Float64, length(thresh))
    end
  end

  # Check reduction factor
  if all(iszero, thresh) 
    if length(redFactor) != length(bSF)
      throw(ArgumentError("Multi-Contrast Compression via reduction factors requires as many thresholds as system matrix, found $(length(thresh)), expected $(length(bSF))"))
    else
      # Set the "other" parameter to zero
      thresh = zeros(Float64, length(redFactor))
    end
  end

  sparseSMsAndGrids = [transformAndGetSparseSF(bSF[i], frequencies, sparseTrafo, thresh[i], redFactor[i]; kwargs...) for i = 1:length(bSF)]
  sparseSMs = first.(sparseSMsAndGrids)
  return cat(sparseSMs..., dims = 1), first(sparseSMsAndGrids)[end]
end