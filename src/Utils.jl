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
