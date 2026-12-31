# # Load System Matrices as Operators
#
# The plans load the system matrix themselves. Scripts can also load it directly, to look at it, to
# compute with it or to [simulate a measurement](@ref "Simulate a Measurement"). This guide shows how
# to load each type of operator. All of them map an image, as a vector, to frequency components:
# `u = S * c`.

using MPIReco, LinearAlgebra
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Loading a system matrix
#
# `filterFrequencies` selects the frequency components ([Select Frequency Components](@ref)), and
# [`getSF`](@ref) loads their rows. The third argument is a transform for the compression, here none,
# and the fourth is the solver that determines the layout in memory. For `CGNR` the result is a plain
# matrix with the frequency components as rows and the voxels as columns:

sf = MPIFile(joinpath(datadir, "calibrations", "7.mdf"))
frequencies = filterFrequencies(sf; minFreq=80e3, recChannels=1:2, SNRThresh=2)
S, grid = getSF(sf, frequencies, nothing, CGNR)
size(S), shape(grid)

# `grid` contains the positions of the voxels in meters, in the order of the columns. This image has
# the value 1 in a disk with a radius of 3 mm:

c = [hypot(x + 0.004, y - 0.003) < 0.003 ? 1.0f0 : 0.0f0 for (x, y, z) in grid]
u = S * c
size(c), size(u)

# For `Kaczmarz`, `getSF` returns the transpose of a matrix, whose rows are contiguous in memory. The
# products are the same:

S_rows, grid = getSF(sf, frequencies, nothing, Kaczmarz)
S_rows * c ≈ u

# The keywords `gridsize`, `fov` and `center` interpolate the matrix to another grid
# ([Choose the Image Grid](@ref)), and `bgCorrection=true` subtracts the background of the
# calibration.
#
# ## Loading several contrasts
#
# A [`MultiContrastFile`](@ref) combines the calibrations of several tracers. Its matrix has a block of
# columns per contrast, so the image is a vector with the contrasts one after the other:

tracers = MultiContrastFile([MPIFile(joinpath(datadir, "calibrations", "$k.mdf")) for k in (14, 2)])
frequencies_tracers = filterFrequencies(tracers; minFreq=80e3, recChannels=1:2, SNRThresh=5)
S_tracers, grid_tracers = getSF(tracers, frequencies_tracers, nothing, CGNR; tfCorrection=false)
size(S_tracers), length(grid_tracers)

#-

first_tracer = ones(Float32, length(grid_tracers))
second_tracer = zeros(Float32, length(grid_tracers))
u_tracers = S_tracers * [first_tracer; second_tracer];

# ## Loading a compressed system matrix
#
# With the name of a transform, `getSF` returns a sparse matrix that contains the largest coefficients
# of each row ([Compressed System Matrices](@ref)). It maps the coefficients of an image to the
# frequency components. The adjoint of the transform computes these coefficients, and `ProdOp`
# combines both to an operator for images:

using MPIReco.LinearOperatorCollection
S_sparse, grid = getSF(sf, frequencies, "DCT-IV", Kaczmarz; redFactor=0.1)
basis = createLinearOperator("DCT-IV", ComplexF32; shape=Tuple(shape(grid)))
S_compressed = ProdOp(S_sparse, adjoint(basis))
u_compressed = S_compressed * ComplexF32.(c)
norm(u_compressed - u) / norm(u)

# The printed value is the relative error of the simulated signal from the compression to 10 % of the
# coefficients. The transform works on complex numbers, so the image is converted first.
#
# ## Loading a multi-patch operator
#
# [`MultiPatchOperator`](@ref) combines the system matrices of several patches. It takes a
# `MultiMPIFile` of calibrations, and the focus field positions of the patches as columns in meters.
# The gradient of the selection field is given for each patch. Here one calibration from the center of
# the scanner serves four patches:

center = MultiMPIFile([MPIFile(joinpath(datadir, "calibrations", "12.mdf"))])
frequencies_patches = filterFrequencies(center; minFreq=80e3, recChannels=1:2, SNRThresh=5)
positions = [-0.008 -0.008 0.008 0.008
             -0.008 0.008 -0.008 0.008
             0.0 0.0 0.0 0.0]
gradient = repeat(acqGradient(center[1])[:, :, 1, 1], 1, 1, 4)
S_patches = MultiPatchOperator(center, frequencies_patches; FFPos=positions, FFPosSF=zeros(3, 1), gradient,
                               bgCorrection=false, tfCorrection=false, roundPatches=true)
size(S_patches), length(frequencies_patches), shape(S_patches.grid)

# The rows are the frequency components of the first patch, then those of the second and so on. The
# grid `S_patches.grid` covers all patches. `FFPosSF` are the focus field positions of the
# calibrations, and `roundPatches=true` moves the patches to the nearest voxel, so that all of them can
# share one matrix.
#
# If a measurement is available, its plan builds the same operator from the files. The operator is in
# the algorithm after the first reconstruction, as `algo.imaging.operator`
# ([Imaging Operators](@ref)).
#
# ## Computing with an operator
#
# All operators have products with vectors and an adjoint. `mul!` writes into an existing array:

mul!(u, S, c)
back = S' * u
size(back)

# To reconstruct with an operator, pass it to the plan `"LowLevel"` as `S`, together with its grid
# ([Reconstruct from Arrays](@ref)).
