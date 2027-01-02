using AntennaFieldRepresentations
using LinearAlgebra
using Random
using Test

let
    AFR = AntennaFieldRepresentations
    L = 30

    # exact values of d^1(π/2) and d^2(π/2)
    a, b = 1 / sqrt(2), sqrt(6) / 4
    Δ = AFR._wignerΔs(200)
    @test Δ[1] ≈ [0.5 a 0.5; -a 0 a; 0.5 -a 0.5] atol = 1e-15
    @test Δ[2] ≈ [
        0.25 0.5 b 0.5 0.25
        -0.5 -0.5 0 0.5 0.5
        b 0 -0.5 0 b
        -0.5 0.5 0 -0.5 0.5
        0.25 -0.5 b -0.5 0.25
    ] atol = 1e-15
    # rotation matrices are orthogonal
    @test Δ[200] * transpose(Δ[200]) ≈ I atol = 1e-12

    # the recursion yields the same matrices as the package WignerD
    @test all(isapprox(Δ[ℓ], AFR._Δℓ_mμ(ℓ); atol=1e-12) for ℓ in 1:L)
    @test AFR._shiftedwignerΔs(3)[3][2, 1] == Δ[3][5, 4] # first row and column: order 0

    rng = MersenneTwister(1)
    coefficients = randn(rng, ComplexF64, 2L * (L + 2))
    swe = SphericalWaveExpansion(Radiated(), SphericalCoefficients(coefficients), 2π)
    for (χ, θ, ϕ) in (
        (0.3, 0.4, 0.5), (-2.0, 3.0, 1.0), (0.4, -1.3, -0.6), (1.0, 0.0, 0.2), (0.0, π, 0.0)
    )
        rotated = AFR.rotate(swe, χ, θ, ϕ)

        # sum over the Wigner d-matrices of the angle θ
        reference = zeros(ComplexF64, length(coefficients))
        for ℓ in 1:L
            d = AFR._Δℓ_mμ(ℓ, -θ)
            for s in 1:2, m in (-ℓ):ℓ, μ in (-ℓ):ℓ
                reference[sℓm_to_j(s, ℓ, m)] +=
                    cis(-m * ϕ - μ * χ) *
                    d[μ + ℓ + 1, m + ℓ + 1] *
                    coefficients[sℓm_to_j(s, ℓ, μ)]
            end
        end
        @test asvector(rotated) ≈ reference rtol = 1e-12

        # the far field turns with the antenna
        Fθ, Fϕ = farfield(swe, 1.1, 0.7)
        R = AFR.rot_mat_zyz(χ, θ, ϕ)
        eθ, eϕ, eᵣ = [cos(0.7) * cos(1.1), sin(0.7) * cos(1.1), -sin(1.1)],
        [-sin(0.7), cos(0.7), 0.0],
        [cos(0.7) * sin(1.1), sin(0.7) * sin(1.1), cos(1.1)]
        r = R * eᵣ
        ϑ, φ = acos(clamp(r[3], -1, 1)), atan(r[2], r[1])
        Gθ, Gϕ = farfield(rotated, ϑ, φ)
        G = Gθ * [cos(φ) * cos(ϑ), sin(φ) * cos(ϑ), -sin(ϑ)] + Gϕ * [-sin(φ), cos(φ), 0.0]
        @test G ≈ R * (Fθ * eθ + Fϕ * eϕ) rtol = 1e-8
    end
end
