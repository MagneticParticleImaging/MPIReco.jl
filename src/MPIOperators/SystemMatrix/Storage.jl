# The layout of a system matrix for a solver and its device. Files give it by voxels: the columns are the frequencies.

# Assumption SF is a (wrapped) CPU-array
# adapt(Array, Sparse-CPU) results in dense array, so we only want to adapt if necessary
adaptSF(arrayType, SF) = adapt(arrayType, SF)
adaptSF(arrayType::Type{<:Array}, SF) = SF

prepareSF(solver::Type{Kaczmarz}, SF, grid) = transpose(SF), grid
prepareSF(solver::Type{Kaczmarz}, SF::AbstractSparseArray, grid) = transpose(SF), grid

prepareSF(solver, SF , grid) = copy(transpose(SF)), grid
prepareSF(solver, SF::AbstractSparseArray, grid) = sparse(transpose(SF)), grid


prepareNormalSF(solver::AbstractLinearSolver, SF) = prepareNormalSF(typeof(solver), SF)
prepareNormalSF(solver::Type{<:RegularizedLeastSquares.AbstractLinearSolver}, SF) = nothing
prepareNormalSF(solver::Union{Type{FISTA}, Type{OptISTA}, Type{POGM}, Type{CGNR}, Type{ADMM}, Type{SplitBregman}}, SF) = LinearOperatorCollection.normalOperator(SF)

setlambda(S::AbstractMatrix, λ) = nothing
