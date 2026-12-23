export AbstractMPIOperator
"""
    AbstractMPIOperator{T} <: AbstractMatrix{T}

Supertype of the operators of MPI, which map an image to the measurement of a frame. The rows are the selected frequency
components, then the patches. The columns are the voxels of the grid, then the contrasts.

Functions define an operator, not the supertype: a plain matrix or a composition of LinearOperatorCollection.jl can be used
in the same places. Which functions an operator `A` needs depends on how it is used:

| Functions | Needed for |
|:----------|:-----------|
| `size(A)`, `mul!(b, A, x)`, `mul!(x, A', b)` | solvers on products, such as `CGNR`, `FISTA` or `ADMM` |
| `rownorm²(A, k)` | `SystemMatrixBasedNormalization`, with every solver |
| `dot_with_matrix_row(A, x, k)`, `kaczmarz_update!(A, x, k, beta)` | `Kaczmarz`, with `rownorm²`; see [`hasrowaccess`](@ref) |
| `Adapt.adapt_structure(to, A)`, `LinearOperators.storage_type(A)` | a move to a GPU |
| `AbstractImageReconstruction.cachekey(m, A)`, for a mutable operator that no cache computed | caches of results that depend on the operator |
"""
abstract type AbstractMPIOperator{T} <: AbstractMatrix{T} end

export hasrowaccess
"""
    hasrowaccess(A, x)

Return whether the operator `A` has the functions on single rows that `Kaczmarz` needs, for a vector `x` like its solution.
Operators without them work with the solvers on products.
"""
hasrowaccess(A, x) = hasmethod(dot_with_matrix_row, Tuple{typeof(A),typeof(x),Int}) &&
                     hasmethod(kaczmarz_update!, Tuple{typeof(A),typeof(x),Int,eltype(x)})
