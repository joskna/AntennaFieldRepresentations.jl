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

# Regression test: products changed the coefficients and samples which the map was made from
let
    L = 4
    k0 = 2π
    coefficients = ComplexF64.(cis.(1:(2L * (L + 2))))
    αinc = AntennaFieldRepresentations.αinc_planewave(L)
    for sampling in (
        RegularθRegularϕSampling(2L + 2, 2L + 2),
        GaussLegendreθRegularϕSampling(L + 1, 2L + 2),
    )
        θs, ϕs = samples(sampling)
        swe = SphericalWaveExpansion(Radiated(), copy(coefficients), k0)
        ff = vec([farfield(swe, (θ, ϕ))[k] for θ in θs, ϕ in ϕs, k in 1:2])
        fs = SphericalFieldSampling(sampling, αinc)
        fs .= ff

        M = TransmitMap(swe, fs)
        @test M * swe ≈ ff
        @test M' * (2 * ff) ≈ 2 * (M' * ff)
        @test inverse(M) * ff ≈ coefficients
        y = transmit(swe, fs)
        transmit(SphericalWaveExpansion(Radiated(), 2 * coefficients, k0), fs)
        @test y ≈ ff
        @test swe == coefficients
        @test fs == ff
    end
end
