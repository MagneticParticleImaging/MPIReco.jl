# The operator for the patches of a measurement: the positions and gradients are those of its file
function MultiPatchOperatorHighLevel(SF::MPIFile, bMeas, freq, bgCorrection::Bool; kargs...)
  return MultiPatchOperatorHighLevel(MultiMPIFile([SF]), bMeas, freq, bgCorrection; kargs...)
end

function MultiPatchOperatorHighLevel(bSF::MultiMPIFile, bMeas, freq, bgCorrection::Bool;
        FFPos = zeros(0,0), FFPosSF = zeros(0,0), tfCorrection=rxHasTransferFunction(bSF), kargs...)

  FFPos_ = ffPos(bMeas)

  periodsSortedbyFFPos = unflattenOffsetFieldShift(FFPos_)
  idxFirstPeriod = getindex.(periodsSortedbyFFPos,1)
  FFPos_ = FFPos_[:,idxFirstPeriod]

  if length(FFPos) > 0
    FFPos_[:] = FFPos
  end

  if length(FFPosSF) == 0
    L = length(ffPos(bSF[1]))
    FFPosSF_ = [vec(ffPos(SF))[l] for l=1:L, SF in bSF] #[vec(ffPos(SF)) for SF in bSF]
  else
    FFPosSF_ = FFPosSF #[vec(FFPosSF[:,l]) for l=1:size(FFPosSF,2)]
  end

  gradient = acqGradient(bMeas)[:,:,1,idxFirstPeriod]

  # Use transfer function correction only if all system matrices and measurements have one
  if !rxHasTransferFunction(bSF) && !rxHasTransferFunction(bMeas) && tfCorrection
    @warn "One or multiple system matrices or the measurement don't have a transfer function. No transfer function correction will be applied."
    tfCorrection = false
  end
  FFOp = MultiPatchOperator(bSF, bMeas, freq, bgCorrection;
                  FFPos = FFPos_,
                  gradient = gradient,
                  FFPosSF = FFPosSF_,
                  tfCorrection = tfCorrection, kargs...)
  return FFOp
end
