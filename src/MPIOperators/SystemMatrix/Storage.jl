# The layout of a system matrix for a solver and its device. Files give it by voxels: the columns are the frequencies.

# Assumption SF is a (wrapped) CPU-array
# adapt(Array, Sparse-CPU) results in dense array, so we only want to adapt if necessary
adaptSF(arrayType, SF) = adapt(arrayType, SF)
adaptSF(arrayType::Type{<:Array}, SF) = SF

"""
    MPIReco.lazytranspose(solver)

Whether `solver`, a solver type of RegularizedLeastSquares.jl or the type of a solver spec of TomographicProblems.jl, takes the
system matrix as a `transpose` of the matrix in the layout of the files, as `Kaczmarz` does, which reads single rows. Other solvers take a transposed copy, which is faster for products.
"""
lazytranspose(solver) = false
lazytranspose(::Type{<:Union{Kaczmarz, KaczmarzSpec}}) = true

prepareSF(solver, SF, grid) = (lazytranspose(solver) ? transpose(SF) : copy(transpose(SF))), grid
prepareSF(solver, SF::AbstractSparseArray, grid) =
  (lazytranspose(solver) ? transpose(SF) : sparse(transpose(SF))), grid


prepareNormalSF(solver::AbstractLinearSolver, SF) = prepareNormalSF(typeof(solver), SF)
prepareNormalSF(solver::Type{<:RegularizedLeastSquares.AbstractLinearSolver}, SF) = nothing
prepareNormalSF(solver::Union{Type{FISTA}, Type{OptISTA}, Type{POGM}, Type{CGNR}, Type{ADMM}, Type{SplitBregman}}, SF) = LinearOperatorCollection.normalOperator(SF)
