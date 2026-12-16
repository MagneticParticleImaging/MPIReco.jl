using MPIReco
using AbstractImageReconstruction
using JLArrays
using Test
using Scratch
using ImageMagick
using ImageQualityIndexes
using LazyArtifacts
using Unitful
using Tomograms
using Dagger


# The axes of a reconstruction as the tests state them: contrast indices, voxel positions and
# frame times with their units. `sameaxes` compares two of them.
function recoaxes(img)
  g = geometry(img)
  return (Tomograms.axis(img, :contrast), (axiscoords(g, d) .* u"m" for d in 1:3)...,
          Tomograms.axis(img, :time) .* u"s")
end

sameaxes(a, b) = length(a) == length(b) && all(zip(a, b)) do (x, y)
  length(x) == length(y) && all(isapprox.(x, y; atol = 1e-9 * oneunit(eltype(y))))
end

# The axes of a reconstruction with one patch placed in the scanner of the measurement `meas`: its
# geometry lies in the calibration space of `sf`, the transform to the scanner places it
function scanneraxes(img, sf, meas)
  t = transform_between(Tomograms.space(img), MPIScanner(), sf, meas)
  g = transform_geometry(geometry(img), t)
  return (Tomograms.axis(img, :contrast), (axiscoords(g, d) .* u"m" for d in 1:3)...,
          Tomograms.axis(img, :time) .* u"s")
end

# Distributed reconstructions (DMPIFile) run through MPIReco's Dagger extension, which needs
# DaggerImageReconstruction 0.2 (not registered yet); the proof of concept skips them.
const testDistributed = false

const datadir = joinpath(artifact"data")
@info "The test data is located at $datadir."

const imgdir  = @get_scratch!("img")
@info "If you want to check the output of the tests, please head to $imgdir."

function compareImg(filename, cmp::Function = compareSSIM, kwargs...)
  @info "Comparing image $filename"
  imExpected = ImageMagick.load(joinpath("correct", filename));
  imGiven = ImageMagick.load(joinpath(imgdir, filename));
  return cmp(imExpected, imGiven, kwargs...)
end

const SSIM_LIMIT = 0.97
function compareSSIM(expected, given; limit::Float64=SSIM_LIMIT, kwargs...)
  ssim = assess_ssim(given, expected)
  @info "Image Quality (SSIM): $ssim"
  return ssim >= limit
end

function exportImage(filename, I::AbstractMatrix)
  Iabs = abs.(I)
  Icolored = colorview(Gray, Iabs./maximum(Iabs))
  ImageMagick.save(filename, Icolored )
end

areTypesDefined = @isdefined arrayTypes
arrayTypes = areTypesDefined ? arrayTypes : []

@testset "MPIReco" begin
  if !areTypesDefined
    include("Operators.jl")
    include("ImagingModel.jl")
    include("Caching.jl")
    include("RecoPlan.jl")
    #include("LoadSaveMDF.jl")
    include("Reconstruction.jl") # FussedLasso causes segfault atm
    include("Solvers.jl")
    include("TwoStep.jl")
    include("BGEstimation.jl")
    include("Cartesian.jl")
    if !Sys.iswindows()
     include("MotionCompensation.jl")
    end
    include("MultiPatch.jl")
    include("MultiGradient.jl")
    include("Sparse.jl")
    include("SMExtrapolation.jl")
    include("ReconstructionGPU.jl")
    include("LowLevel.jl")
    include("Callbacks.jl")
    #include("SMCenter.jl")
    #include("SMRecovery.jl") # will be moved to SMTools
  else
    include("ReconstructionGPU.jl")
  end
end
