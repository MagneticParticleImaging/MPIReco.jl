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

# Download data
include("downloadData.jl")

################
## Parameters ##
################

# Measurement data
datadirMeas = "./data/"
f = MPIFile(datadirMeas*"meas.mdf")

# System matrices
datadirSF = "./data/"
fSF = MPIFile(datadirSF*"SF.mdf")

# Background frames
bgFrames = 51:55

# Selected frames
frames = 131  # 51:191

# Bounds for frequency selection
minFreq = 20e3 # change this to 40e3 to exclude the excitation frequency
maxFreq = 200e3

# Use only the first receive channel
recChannels = 1:1

# Solver parameters
λ = 1.0
iterations = 20

# Parameters for the joint estimation of BG and particle concentration
beta = 1.0*5.0.^(-8)
dictSize = 10

# Parameters of all reconstructions
params = (; sf = fSF, frames = [frames], recChannels, minFreq, maxFreq, SNRThresh = -1, iterations, penalties = [L2(Float32(λ))])

############################
## Perform reconstruction ##
############################

@info "Reconstruction with static BG correction"
cStaticCorr = reconstruct("SinglePatch", f; params..., calibBGCorrection = true,
                          measBGCorrection = SimpleExternalBackgroundCorrectionParameters(; emptyMeas = f, bgFrames))

@info "Reconstruction with linear interpolated BG correction"
cDynCorr = reconstruct("SinglePatch", f; params..., calibBGCorrection = true,
                       measBGCorrection = LinearInterpolatedExternalBackgroundCorrectionParameters(; emptyMeas = f, bgFrames, bgFramesPost = 201:205))

@info "Reconstruction with joint estimation of BG and particle distribution"
loader = AbstractBGDictLoader[SystemMatrixBGDictLoader(; file = fSF)]
cBGEst = reconstruct("SinglePatchBGEstimation", f; params..., calibBGCorrection = true, loader, dictSize, β = Float32(beta))

###########################
## Visualize the results ##
###########################

# Windowing parameters
vmin = 0.0
vmax = 0.0006

figure(2, figsize=(6,2))
subplot(1,3,1)
imshow(cStaticCorr[1,:,:,1,1], vmin=vmin, vmax=vmax)
title("Static")
subplot(1,3,2)
imshow(cDynCorr[1,:,:,1,1], vmin=vmin, vmax=vmax)
title("Linear")
subplot(1,3,3)
imshow(cBGEst[1,:,:,1,1], vmin=vmin, vmax=vmax)
title("Joint")
subplots_adjust(left=0.05,bottom=0.05,wspace=0.3,hspace=0.2,right=0.99,top=0.95)
