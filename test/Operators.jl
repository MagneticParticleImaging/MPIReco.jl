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

  @testset "$(solver) with $(nameof(typeof(normalizeReg)))" for solver in ("CGNR", "FISTA", "POGM", "ADMM"),
      normalizeReg in (NoNormalization(), SystemMatrixBasedNormalization())
    @test lowlevel(op, solver; normalizeReg) ≈ lowlevel(matrix, solver; normalizeReg)
  end
  @test lowlevel(RowScaledMatrix(op), "Kaczmarz") ≈ lowlevel(transpose(permutedims(matrix)), "Kaczmarz")

  x = zeros(ComplexF32, 20)
  @test !hasrowaccess(op, x)
  @test hasrowaccess(RowScaledMatrix(op), x)
  @test hasrowaccess(matrix, x) && hasrowaccess(transpose(matrix), x)

  @testset "Temporal regularization" begin
    L, idxFG, idxBG = 7, [1, 4, 7], [1, 3, 7]
    S, background = randn(ComplexF32, 30, 5), randn(ComplexF32, 30, 2)
    op = MPIReco.TemporalRegularizationOperator(S, background, L; idxFG, idxBG)
    # The weights of linear interpolation: a row per frame, a column per frame of the unknown
    hat(idx) = [max(0, l <= i ? (k == 1 ? Float32(l == i) : 1 - (i - l) / (i - idx[k-1])) :
                                (k == length(idx) ? 0 : 1 - (l - i) / (idx[k+1] - i))) for l in 1:L, (k, i) in enumerate(idx)]
    matrix = ComplexF32.(hcat(kron(hat(idxFG), S), kron(hat(idxBG), background)))
    @test size(op) == size(matrix)
    @test [rownorm²(op, k) for k in axes(op, 1)] ≈ vec(sum(abs2, matrix, dims = 2))
    u = reshape(matrix * rand(ComplexF32, size(matrix, 2)), :, 1)
    reco(S) = parent(reconstruct("LowLevel", u; S, solver = "Kaczmarz", iterations = 20, penalties = [L2(0.01f0)]))
    @test reco(op) ≈ reco(transpose(permutedims(matrix)))
  end

  @testset "System matrices of files" begin
    bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
    freqs = filterFrequencies(bSF; SNRThresh = 5, minFreq = 80e3)

    # One file in place of several
    positions = (; FFPos = zeros(3, 1), FFPosSF = reshape(Float64.(vec(MPIReco.ffPos(bSF))), 3, 1), gradient = acqGradient(bSF)[:, :, 1, 1:1])
    op = MultiPatchOperator(bSF, freqs, false; positions..., tfCorrection = false)
    @test size(op, 1) == length(freqs)

    # The real and the imaginary part as rows of their own
    for kwargs in ((;), (; gridsize = [20, 16, 1]))
      S, Sreal = (first(getSF(bSF, freqs, nothing, Kaczmarz; loadasreal, kwargs...)) for loadasreal in (false, true))
      @test Sreal[1:2:end, :] == real.(S) && Sreal[2:2:end, :] == imag.(S)
      @test hasrowaccess(Sreal, zeros(Float32, size(Sreal, 2)))
    end
    for thresholds in ((; redFactor = 0.1), (; thresh = 0.2))
      S, Sreal = (first(getSF(bSF, freqs, "DCT-IV", Kaczmarz; loadasreal, thresholds...)) for loadasreal in (false, true))
      @test Sreal[1:2:end, :] == real.(S) && Sreal[2:2:end, :] == imag.(S)
    end
    @test_throws "loadasreal" getSF(bSF, freqs, "FFT", Kaczmarz; loadasreal = true)

    # Functions without an export
    @test MPIReco.voxelVolume(bSF) ≈ 1000 * prod(calibFov(bSF)) / prod(calibSize(bSF))
    @test MPIReco.converttoreal === MPIReco.MPIOperators.converttoreal
  end

  @testset "Scripts without a plan" begin
    bSF = MPIFile(joinpath(datadir, "calibrations", "12.mdf"))
    files = joinpath.(datadir, "measurements", "20211226_203916_MultiPatch", ["1.mdf", "2.mdf", "3.mdf", "4.mdf"])
    freqs = filterFrequencies(bSF; SNRThresh = 5, minFreq = 80e3)

    # One patch
    b = MPIFile(files[1])
    S, grid = getSF(bSF, freqs, nothing, Kaczmarz)
    u = getMeasurementsFD(b; frequencies = freqs, frames = 1:1, spectralLeakageCorrection = true)
    c = reconstruct("SinglePatch", b; sf = bSF, SNRThresh = 5, minFreq = 80e3, frames = 1:1, spectralLeakageCorrection = true,
                    iterations = 3, penalties = [L2(0.1f0)])
    data = MPIReco.gridresult(parent(reconstruct("LowLevel", u; S, iterations = 3, penalties = [L2(0.1f0)], solver = "Kaczmarz")), grid, bSF)
    image = initImage(bSF, b, 1, 1, grid)
    image .= data
    @test parent(image) ≈ parent(c)
    @test Tomograms.dims(image) == Tomograms.dims(c)
    @test geometry(image) == geometry(c)
    @test MPIReco.calculateSNR(parent(image)[1, :, :, 1, 1]) > 1
    @test_nowarn consistenceCheck(bSF, b)

    # The operator of several patches from the positions in the measurement
    bs = MultiMPIFile(files)
    op = MPIReco.MultiPatchOperatorHighLevel(bSF, bs, freqs, false; tfCorrection = false)
    algo = build(MPIRecoPlan("MultiPatch"; sf = MultiMPIFile([bSF]), SNRThresh = 5, minFreq = 80e3, frames = 1:1, tfCorrection = false))
    reconstruct(algo, bs)
    x = rand(ComplexF32, size(op, 2))
    @test size(op, 1) == 4 * length(freqs)
    @test op * x ≈ algo.model(algo, algo.pre(algo, bs)).operator * x

    # The vectors of the background
    dictionary = MPIReco.getBackgroundDictionary(bSF, b, freqs, 3)
    loaded = BGDictParameter(; loader = [SystemMatrixBGDictLoader(; file = bSF)], dictSize = 3)(IterativeReconstruction, freqs)
    @test size(dictionary) == (length(freqs), 3)
    @test abs.(dictionary' * loaded) ≈ Diagonal([norm(dictionary[:, k]) * norm(loaded[:, k]) for k in 1:3]) rtol = 1e-3
  end
end
