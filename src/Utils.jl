# the ratio of the selection field gradients of a calibration and a measurement, given as a file or by its gradients
gradientRatio(sf::MPIFile, data::MPIFile) = gradientRatio(sf, acqGradient(data))
function gradientRatio(sf::MPIFile, gradients)
  if ismissing(acqGradient(sf)) || isnothing(acqGradient(sf)) || ismissing(gradients) || isnothing(gradients)
    return 1.0
  elseif iszero(acqGradient(sf)[1]) || iszero(gradients[1])
    throw(ArgumentError("a file stores a zero selection field gradient; placing patches by their focus field " *
                        "positions needs the gradients"))
  else 
    return acqGradient(sf)[1] / gradients[1]
  end
end

export consistenceCheck
# warn if the gradients, the drive fields or the transfer functions of a calibration and a measurement differ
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
