"""
    Iterative

The reconstruction of MPI images as an inverse problem of TomographicProblems.jl, from arrays and operators: an
[`ImagingModel`](@ref) holds the operator and the grid of the image, [`MPIProblem`](@ref) states the problem for a
measurement. Files, parameters and plans are not part of it.
"""
module Iterative

using Adapt
using LinearAlgebra
using LinearOperatorCollection
using MPIFiles
using RegularizedLeastSquares
import Tomograms
using Tomograms: GridAxis, GridGeometry, ImageDomain, NumericAxis, Tomogram
using TomographicProblems
using ..MPIOperators

include("ImagingModel.jl")
include("Problem.jl")

end
