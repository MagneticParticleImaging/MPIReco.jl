function MultiPatchOperatorExpliciteMapping(SFs::MultiMPIFile, freq; bgCorrection::Bool,
                    denoiseWeight=0, FFPos=zeros(0,0), FFPosSF=zeros(0,0),
                    gradient=zeros(0,0,0),
                    roundPatches = false,
                    SFGridCenter = hcat(calibFovCenter.(SFs)...),
                    systemMatrices = nothing,
                    mapping=zeros(0),
		                gridsize = hcat(calibSize.(SFs)...),
                    fov = hcat(calibFov.(SFs)...),
                    grid = nothing,
		                tfCorrection = rxHasTransferFunction(SFs),
		                kargs...)

                    
  @debug "Loading System matrix"
  numPatches = size(FFPos,2)
  M = length(freq)
  RowToPatch = kron(collect(1:numPatches), ones(Int,M))

  gridsize = isnothing(gridsize) ? hcat(calibSize.(SFs)...) : gridsize
  fov = isnothing(fov) ? hcat(calibFov.(SFs)...) : fov
  if length(SFGridCenter) == 0
    SFGridCenter = zeros(3,length(SFs))
    for l=1:length(SFs)
      SFGridCenter[:,l] = calibFovCenter(SFs[l])
    end
  end

  if systemMatrices == nothing
      S=AbstractMatrix[]; gridS=RegularGridPositions[];
      for i=1:length(SFs)
        SF_S,SF_gridS = getSF(SFs[i],freq,nothing,"Kaczmarz", bgCorrection=bgCorrection, tfCorrection=tfCorrection,gridsize=gridsize[:,i],fov=fov[:,i],center=SFGridCenter[:,i])
        push!(S,SF_S)
        push!(gridS,SF_gridS)
      end
  else
    if grid == nothing
      gridS = [getSF(SFs[i],freq,nothing,"Kaczmarz", bgCorrection=bgCorrection,tfCorrection=tfCorrection,gridsize=gridsize[:,i],fov=fov[:,i],center=SFGridCenter[:,i])[2] for i in 1:length(SFs)]
    else
      gridS = grid
    end
    S = systemMatrices
  end

  gradientSF = [acqGradient(SF) for SF in SFs]

  grids = RegularGridPositions[]
  patchToSMIdx = mapping


  sign = ones(Int, M, numPatches)

  # We first check which system matrix fits best to each patch. Here we use only
  # those system matrices where the gradient matches. If the gradient matches, we take
  # the system matrix with the closes focus field shift
  for k=1:numPatches
    idx = mapping[k]
    SF = (length(SFs) == 1) ? SFs[1] : SFs[idx] # systemMatrices can contain more system matrices than SFs

    diffFFPos = FFPosSF[:,idx] .- FFPos[:,k]

    # use the grid parameters of the SM or use given parameter
    calibsizeTmp = gridS[idx].shape
    calibfovTmp = gridS[idx].fov

    push!(grids, RegularGridPositions(calibsizeTmp,calibfovTmp,SFGridCenter[:,idx].-diffFFPos))
  end

  #if SMextrapolation != nothing
  #  for k=1:numPatches
  #    S[k],grids[k] = extrapolateSM(S[k],grids[k],SMextrapolation)
  #  end
  #end

  # We now know all the subgrids for each patch, if the corresponding system matrix would be taken as is
  # and if a possible focus field missmatch has been taken into account (by changing the center)
  @debug "Calculate Reconstruction Grid"
  if grid == nothing
    recoGrid = RegularGridPositions(grids)
  else
    recoGrid = grid
    # Test whether given grid covers all subgrids
    recoGridTest = RegularGridPositions(grids)
    testMin = round.(recoGridTest.center,digits=3) - round.(recoGridTest.fov./2,digits=3)
    testMax = round.(recoGridTest.center,digits=3) + round.(recoGridTest.fov./2,digits=3)
    gridMin = round.(recoGrid.center,digits=3) - round.(recoGrid.fov./2,digits=3)
    gridMax = round.(recoGrid.center,digits=3) + round.(recoGrid.fov./2,digits=3)
    if false in ((gridMin .<= testMin) .* (gridMax .>= testMax))
        @warn "A larger grid is used for reconstruction, since the given grid does not cover all subgrids: $recoGrid ⊅  $recoGridTest"
        recoGrid = recoGridTest
    end
  end


  # Within the next loop we will refine our grid since we now know our reconstruction grid
  for k=1:numPatches
    #idx = mapping[k]
    #SF = SFs[idx]

    issubgrid = isSubgrid(recoGrid,grids[k])
    if !issubgrid
      grids[k] = deriveSubgrid(recoGrid, grids[k])
    end
  end
  @debug "Use $(length(S)) patches"

  @debug "Calculate LUT"
  # now that we have all grids we can calculate the indices within the recoGrid
  xcc, xss = calculateLUT(grids, recoGrid)

  return MultiPatchOperator{eltype(first(S)), reduce(promote_type, typeof.(S)), typeof(recoGrid), eltype(patchToSMIdx), typeof(patchToSMIdx), typeof(sign)}(S, recoGrid, length(recoGrid), M*numPatches,
             RowToPatch, xcc, xss, sign, numPatches, patchToSMIdx)
end
