using AntennaFieldRepresentations
using StaticArrays
using LinearAlgebra
using Random
using Test

# Regression test: `transmit(aut_field, fs::SphericalFieldSampling)` for representations other
# than `SphericalWaveExpansion` referenced an undefined variable.
let
    rng = MersenneTwister(2)
    k0 = 2π # λ = 1
    positions = [SVector{3}(0.4 .* randn(rng, 3)) for _ in 1:5]
    dipoles = HertzArray(
        positions,
        [SVector{3}(complex.(normalize(randn(rng, 3)))) for _ in positions],
        randn(rng, ComplexF64, length(positions)),
        k0,
    )

    Lmax = 15
    samplingstrategy = RegularθRegularϕSampling(2Lmax + 2, 2Lmax + 2)
    # plane-wave incident coefficients: the S₂₁-values are the far-field samples
    fs = SphericalFieldSampling(
        samplingstrategy, AntennaFieldRepresentations.αinc_planewave(Lmax)
    )

    b = reshape(transmit(dipoles, fs), size(fs.S21values))

    _, _, θs, ϕs = AntennaFieldRepresentations.weightsandsamples(samplingstrategy)
    ff = zeros(ComplexF64, size(b))
    for (kθ, θ) in enumerate(θs), (kϕ, ϕ) in enumerate(ϕs)
        ff[kθ, kϕ, 1], ff[kθ, kϕ, 2] = farfield(dipoles, (θ, ϕ))
    end
    @test norm(b - ff) / norm(ff) < 1e-6

    # same result as transmitting the explicitly converted SphericalWaveExpansion
    swe = changerepresentation(SphericalWaveExpansion, dipoles; L=Lmax)
    @test transmit(swe, fs) ≈ vec(b)
end
