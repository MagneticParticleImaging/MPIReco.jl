# # Run a Reconstruction on the GPU
#
# The solvers can run on GPUs, for example from NVIDIA, AMD and Apple. The parameter `arrayType`
# selects the device. It is the array type of the GPU package.
#
# ## Choosing the device
#
# Load the GPU package and pass its array type:
#
# ```julia
# using MPIReco, CUDA
# x = reconstruct("SinglePatch", measurement; params..., solver="CGNR", arrayType=CuArray)
# ```
#
# For AMD GPUs use `ROCArray` (AMDGPU.jl), for Apple GPUs `MtlArray` (Metal.jl). The files are read
# and filtered on the CPU, and the system matrix and the measurement are then copied to the GPU. The
# result is an image on the CPU.
#
# The example on this page runs on the CPU. It uses `JLArray` of JLArrays.jl, an array type that
# behaves like a GPU array:

using MPIReco, JLArrays, LinearAlgebra
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

#-

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
measurement = MPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"))
params = (; sf, minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10,
          solver="CGNR", iterations=20, penalties=[L2(0.1f0)])
x_gpu = reconstruct("SinglePatch", measurement; params..., arrayType=JLArray)
x_cpu = reconstruct("SinglePatch", measurement; params...)
norm(parent(x_gpu) - parent(x_cpu)) / norm(parent(x_cpu))

# The relative difference of the two images is small.

# ## Choosing a solver
#
# Solvers that use products with the whole system matrix, such as `CGNR`, `FISTA` and `ADMM`, are
# suited for GPUs. `Kaczmarz` works on one row at a time, with products of two vectors in place of
# products with the matrix. It does not benefit from a GPU and is usually much slower there, so use it
# on the CPU. This includes the plan `"SinglePatchHandsFree"`, which is a variant of `Kaczmarz` and
# runs on the CPU only.
#
# ## Managing the memory
#
# The memory of the GPU must hold the system matrix, the measurement and the vectors of the solver.
# The plans keep the system matrix on the GPU for the next reconstruction
# ([Cache Intermediate Results](@ref)). `emptycaches!(MPI())` releases it, or `emptycaches!(plan)` for a plan of
# your own. A smaller number of
# frequency components ([Select Frequency Components](@ref)) reduces the memory.
#
# ## Reconstructing several patches
#
# For the plan `"MultiPatch"`, the operator on the GPU stores all system matrices in one array, so
# they must have the same size. The code for this operator on the GPU is loaded together with the
# GPU package.
