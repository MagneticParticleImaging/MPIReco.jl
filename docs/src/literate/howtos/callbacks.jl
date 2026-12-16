# # Callbacks
include("../../download.jl") #hide
using MPIReco #hide
bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf")) #hide
b = MPIFile(joinpath(datadir, "measurements", "20211226_203916_MultiPatch", "1.mdf")); #hide
# Callbacks allow you to access and monitor the state of the solver during a reconstruction. They are invoked before the first and after each iteration
# and have the form f(solver, frame, iteration). Via the solver, you can access any internal property of the solver state.

# You can use do-syntax to pass a callback to the reconstruction:
parameters = Dict{Symbol, Any}() #hide
parameters[:SNRThresh] = 5 #hide
parameters[:sf] = bSF #hide
parameters[:frames] = 1:acqNumFrames(b) #hide
parameters[:minFreq] = 80e3 #hide
parameters[:recChannels] = 1:rxNumChannels(b) #hide
parameters[:iterations] = 3 #hide
parameters[:spectralLeakageCorrection] = true; #hide
c = reconstruct("SinglePatch", b; parameters...) do solver, frame, iteration
  tmp = sum(solversolution(solver))
  @info "Sum of concentration at frame $frame and iteration $iteration is $tmp"
end

# MPIReco also provides built-in callbacks that can store the solution in each iteration or compare the current solution with a reference:
cb = StoreSolutionPerFrameCallback()
reconstruct(cb, "SinglePatch", b; parameters...);
cb.solutions[1]

# You can also combine multiple callbacks, as a vector of callbacks given as the `callbacks` parameter:
cb1 = StoreSolutionPerFrameCallback()
ref = reshape(c[1, :, :, :, 1].data.data, :, 1)
cb2 = CompareSolutionPerFrameCallback(ref)
reconstruct("SinglePatch", b; parameters..., callbacks = [cb1, cb2])
cb2.results[1]

# Note that callbacks are used directly in the solver and thus reflect its value domain. 
# This means that in sparse reconstruction, the current solution approximation is not in the image domain. Likewise, the solution might still be a complex number.
