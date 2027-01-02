using AntennaFieldRepresentations
using LinearAlgebra
using Serialization

# include("setup_functions.jl")

Z₀ = 376.730313669
f = 1.5e9
λ = AntennaFieldRepresentations.c₀ / f
k0 = 2 * pi / λ

# dipoles = rotate(
#     generate_AUTdips(
#         collect(-0.25λ:λ/4:0.25λ),
#         collect(-0.25λ:λ/4:0λ),
#         collect(-0.5λ:λ/4:0.5λ),
#         k0,
#     ),
#     0.7,
#     0.9,
#     1.3,
# )

filenameswe = joinpath("testdata", "swe.afr")
# swe = changerepresentation(SphericalWaveExpansion{Radiated}, dipoles)
# serialize(filenameswe, swe)
swe = deserialize(filenameswe)

sphcoeffs = deepcopy(swe.coefficients)

_, Lmax, __ = j_to_sℓm(length(swe))

αinc = AntennaFieldRepresentations.αinc_planewave(Lmax)
αinc_arborder = SphericalCoefficients(αinc)

swe .= sphcoeffs

αincext = AntennaFieldRepresentations.αinc_planewave(Lmax + 5)

function forwardmatrix(M)
    return reduce(
        hcat, [copy(M * x) for x in eachcol(Matrix{ComplexF64}(I, size(M, 2), size(M, 2)))]
    )
end

for Jextraθ in 0:1, Jextraϕ in 0:1
    Jθ = 2 * Lmax + 1 + Jextraθ
    Jϕ = 2 * Lmax + 1 + Jextraϕ

    # Jθ= 2*Lmax + 5
    # Jϕ= 2*Lmax + 3

    # Jθ= 10
    # Jϕ= 10
    regularsamplingstrategy = RegularθRegularϕSampling(Jθ, Jϕ)
    fs = SphericalFieldSampling(regularsamplingstrategy, αincext)

    stm = AntennaFieldRepresentations.SphericalTransmitMap(swe, fs)
    stm_ad = adjoint(stm)

    filenameA = joinpath("testdata", string("Amat_", Jextraθ, "_", Jextraϕ, ".afr"))
    # A = zeros(ComplexF64, size(stm))
    # Threads.@threads for k = 1:length(sphcoeffs)
    #     stm_tmp=deepcopy(stm)
    #     x = zeros(ComplexF64, length(sphcoeffs))
    #     x[k] = 1
    #     A[:, k] .= stm_tmp * x
    # end
    # serialize(filenameA, A)
    A = deserialize(filenameA)

    a, b = size(A)

    Aᴴ = similar(A')
    Threads.@threads for k in 1:a
        local y = zeros(ComplexF64, a)
        stm_ad_tmp = deepcopy(stm_ad)
        y[k] = 1
        Aᴴ[:, k] .= stm_ad_tmp * y
    end

    @test norm(A' .- Aᴴ) / norm(A) < 3e-14 # the stored A has less accurate Wigner d-matrices
    @test norm(forwardmatrix(stm)' .- Aᴴ) / norm(A) < 3e-15

    fsarborder = SphericalFieldSampling(regularsamplingstrategy, αinc_arborder)
    stmarborder = AntennaFieldRepresentations.SphericalTransmitMap(swe, fsarborder)
    stmarborder_ad = adjoint(stm)
    filenameA = joinpath("testdata", string("Amatarborder_", Jextraθ, "_", Jextraϕ, ".afr"))
    # A = zeros(ComplexF64, size(stmarborder))
    # Threads.@threads for k = 1:length(sphcoeffs)
    #     stm_tmp=deepcopy(stmarborder)
    #     x = zeros(ComplexF64, length(sphcoeffs))
    #     x[k] = 1
    #     A[:, k] .= stm_tmp * x
    # end
    # serialize(filenameA, A)
    A = deserialize(filenameA)

    a, b = size(A)

    Aᴴ = similar(A')
    Threads.@threads for k in 1:a
        local y = zeros(ComplexF64, a)
        stm_ad_tmp = deepcopy(stmarborder_ad)
        y[k] = 1
        Aᴴ[:, k] .= stm_ad_tmp * y
    end

    @test norm(A' .- Aᴴ) / norm(A) < 3e-14 # the stored A has less accurate Wigner d-matrices
    @test norm(forwardmatrix(stmarborder)' .- Aᴴ) / norm(A) < 3e-15

    gausssamplingstrategy = GaussLegendreθRegularϕSampling(
        Lmax + 1 + Jextraθ, 2Lmax + 2 + Jextraϕ
    )
    fsgauss = SphericalFieldSampling(gausssamplingstrategy, αincext)

    stmgauss = AntennaFieldRepresentations.SphericalTransmitMap(swe, fsgauss)
    stmgauss_ad = adjoint(stmgauss)
    filenameA = joinpath("testdata", string("Amatgauss", Jextraθ, "_", Jextraϕ, ".afr"))
    # A = zeros(ComplexF64, size(stmgauss))
    # Threads.@threads for k = 1:length(sphcoeffs)
    #     stm_tmp=deepcopy(stmgauss)
    #     x = zeros(ComplexF64, length(sphcoeffs))
    #     x[k] = 1
    #     A[:, k] .= stm_tmp * x
    # end
    # serialize(filenameA, A)
    A = deserialize(filenameA)

    a, b = size(A)

    Aᴴ = similar(A')
    Threads.@threads for k in 1:a
        local y = zeros(ComplexF64, a)
        stm_ad_tmp = deepcopy(stmgauss_ad)
        y[k] = 1
        Aᴴ[:, k] .= stm_ad_tmp * y
    end

    @test norm(A' .- Aᴴ) / norm(A) < 3e-14 # the stored A has less accurate Wigner d-matrices
    @test norm(forwardmatrix(stmgauss)' .- Aᴴ) / norm(A) < 3e-15

    # a map gives the same result in every product, also after the adjoint one
    for M in (stm, stmarborder, stmgauss)
        x, y = randn(ComplexF64, size(M, 2)), randn(ComplexF64, size(M, 1))
        first_, firstadjoint = copy(M * x), copy(adjoint(M) * y)
        @test copy(M * x) == first_
        @test copy(adjoint(M) * y) == firstadjoint
        @test copy(M * x) == first_
        @test dot(y, first_) ≈ dot(firstadjoint, x)
    end
end

# fewer samples than modes: the transforms oversample inside, by the smallest factor which holds all modes
for (samplingstrategy, oversampledθ) in (
    (RegularθRegularϕSampling(2Lmax - 2, 2Lmax - 3), true),
    (GaussLegendreθRegularϕSampling(Lmax + 1, 2Lmax - 3), false),
)
    M = AntennaFieldRepresentations.SphericalTransmitMap(
        swe, SphericalFieldSampling(samplingstrategy, αincext)
    )
    x, y = randn(ComplexF64, size(M, 2)), randn(ComplexF64, size(M, 1))
    forward, backward = copy(M * x), copy(adjoint(M) * y)
    @test copy(adjoint(M) * y) == backward
    @test copy(M * x) == forward
    @test dot(y, forward) ≈ dot(backward, x)
    # twice the given number of samples is enough here
    oversampledθ && @test size(M.v_, 1) == 2 * samplingstrategy.Jθ
    @test size(M.v, 2) == 2 * samplingstrategy.Jϕ
end
