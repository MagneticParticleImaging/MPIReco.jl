using LinearAlgebra, Random

# An operator of another package: a system matrix with a factor per row. Without `getindex`, so that nothing falls back
# to the elements.
struct ScaledMatrix{T, M <: AbstractMatrix{T}, V <: AbstractVector} <: AbstractMPIOperator{T}
  S::M
  factors::V
end
Base.size(A::ScaledMatrix) = size(A.S)
LinearAlgebra.mul!(b::AbstractVector, A::ScaledMatrix, x::AbstractVector) = (mul!(b, A.S, x); b .*= A.factors)
LinearAlgebra.mul!(x::AbstractVector, A::Adjoint{<:Any, <:ScaledMatrix}, b::AbstractVector) =
  mul!(x, parent(A).S', conj.(parent(A).factors) .* b)
MPIReco.RegularizedLeastSquares.rownorm²(A::ScaledMatrix, k::Int) = abs2(A.factors[k]) * sum(abs2, view(A.S, k, :))

# The same with access to single rows
struct RowScaledMatrix{T, A <: ScaledMatrix{T}} <: AbstractMPIOperator{T}
  op::A
end
Base.size(A::RowScaledMatrix) = size(A.op)
MPIReco.RegularizedLeastSquares.rownorm²(A::RowScaledMatrix, k::Int) = rownorm²(A.op, k)
MPIReco.RegularizedLeastSquares.dot_with_matrix_row(A::RowScaledMatrix, x::AbstractVector, k::Integer) =
  A.op.factors[k] * transpose(view(A.op.S, k, :)) * x
MPIReco.RegularizedLeastSquares.kaczmarz_update!(A::RowScaledMatrix, x::AbstractVector, k::Integer, beta) =
  x .+= beta .* conj.(A.op.factors[k] .* view(A.op.S, k, :))

@testset "Operators" begin
  Random.seed!(1)
  S, factors = randn(ComplexF32, 60, 20), rand(Float32, 60) .+ 0.5f0
  op, matrix = ScaledMatrix(S, factors), Diagonal(factors) * S
  u = reshape(matrix * rand(ComplexF32, 20), :, 1)
  lowlevel(S, solver; kwargs...) = (Random.seed!(2);
    parent(reconstruct("LowLevel", u; S, solver, iterations = 20, penalties = [L2(0.01f0)], kwargs...)))

  @testset "$solver with $(nameof(typeof(normalizeReg)))" for solver in (CGNR, FISTA, POGM, ADMM),
      normalizeReg in (NoNormalization(), SystemMatrixBasedNormalization())
    @test lowlevel(op, solver; normalizeReg) ≈ lowlevel(matrix, solver; normalizeReg)
  end
  @test lowlevel(RowScaledMatrix(op), Kaczmarz) ≈ lowlevel(transpose(permutedims(matrix)), Kaczmarz)

  x = zeros(ComplexF32, 20)
  @test !hasrowaccess(op, x)
  @test hasrowaccess(RowScaledMatrix(op), x)
  @test hasrowaccess(matrix, x) && hasrowaccess(transpose(matrix), x)
end
