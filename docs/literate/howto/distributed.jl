# # Distribute a Reconstruction
#
# Large files often lie on a server with a lot of memory. With
# [DaggerImageReconstruction.jl](https://github.com/JuliaImageRecon/DaggerImageReconstruction.jl), a
# reconstruction runs in another Julia process, for example on this server, and only the parameters
# and the image are sent over the network.

# ## Starting a worker
#
# `addprocs` of the standard library Distributed starts the process. Here it runs on the same
# computer. For a server, pass its address, such as `addprocs(["user@server"])`. The packages are
# loaded on all processes:

using Distributed
worker = only(addprocs(1; exeflags="--project=$(Base.active_project())"))
@everywhere using MPIReco, DaggerImageReconstruction
include(joinpath(pkgdir(MPIReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Opening files on the worker
#
# A `DMPIFile` is a file that is opened on a worker. The path refers to the file system of the
# worker:

sf = DMPIFile(joinpath(datadir, "calibrations", "7.mdf"); worker)
measurement = DMPIFile(joinpath(datadir, "measurements", "20211226_204612_Dice", "1.mdf"); worker)
nothing #hide

# ## Reconstructing on the worker
#
# With a `DMPIFile` as the measurement, `reconstruct` runs on its worker. The image is returned to the
# calling process:

params = (; minFreq=80e3, recChannels=1:2, SNRThresh=2, frames=1:10, numAverages=10, iterations=3, penalties=L2(0.1f0))
x = reconstruct("SinglePatch", measurement; sf, params...)
size(x)

# ## Building an algorithm on the worker
#
# `loadDaggerPlan` loads a plan on the worker. It is used like other plans, and the algorithm keeps
# its system matrix in the memory of the worker:

path = only(filter(endswith("SinglePatch.toml"), getRecoPlanList(; full=true)))
plan = loadDaggerPlan(path, getRecoPlanModules(); worker)
setAll!(plan; sf, params...)
algo = build(plan)
x2 = reconstruct(algo, measurement)
parent(x2) ≈ parent(x)

# An `MPIFile` that was opened in the calling process cannot be read by a worker. To send a
# measurement over the network, load it into memory first, with `reconstruct(algo,
# MDFv2InMemory(file))`. `rmprocs(worker)` ends the process and frees its memory.
