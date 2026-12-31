using Pkg, MPIReco

# Install required packages
for P in [:HTTP, :PyPlot]
 try
   @eval using $P
 catch
   Pkg.add(String(P))
   @eval using $P
 end
end

useCompressedMatrices = false
suffixSM = useCompressedMatrices ? "Small" : "Large"
useFastData = true
suffixMeas = useFastData ? "Fast" : "Slow"

# Download data
include("downloadData.jl")

################
## Parameters ##
################
alpha = 1.2

# Choose the peak number according to the expected approximate value. Be careful, if there are peaks not corresponding to object motion, division by choosePeak can be false.
# For experiments with different periodic motions it is used to pick one motion frequency (then don't divide by choosePeak)

choosePeak = 4
windowType = 1  # 1: Hann, 2: FT1A05, 3: Rectangle

# Measurement data
datadirMeas = "./data/"
bMeas = MPIFile(datadirMeas*"meas$(suffixMeas).mdf") # high frequency
bBG = MPIFile(datadirMeas*"measBG.mdf") # background measurement

# System matrices
datadirSF = "./data/"
SFall = ["SF$(d)$(suffixSM).mdf" for d=1:4]
bSF = MultiMPIFile(datadirSF.*SFall)

# Selected frames
frames = 1:2

####################
## Reconstruction ##
####################

params = (; sf = bSF, SNRThresh = 2, minFreq = 80e3, recChannels = 1:3, penalties = [L2(0.01f0)])

c = reconstruct("MultiPatchMotion", bMeas; params..., frames, alpha, choosePeak, windowType, higherHarmonic = choosePeak,
                iterations = 1, measBGCorrection = SimpleExternalBackgroundCorrectionParameters(; emptyMeas = bBG))

figure(2)
imshow( maximum(Array(c[1,:,:,:,1]),dims=3)[:,:,1] )



##################
### Static Data ##
##################

bStatic = MPIFile(datadirMeas*"measStatic.mdf") # static measurement

cStatic = reconstruct("MultiPatch", bStatic; params..., iterations = 5, tfCorrection = rxHasTransferFunction(bSF))

figure(3)
imshow( maximum(Array(cStatic[1,:,:,:,1]),dims=3)[:,:,1] )
