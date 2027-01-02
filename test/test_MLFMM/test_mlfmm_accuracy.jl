using AntennaFieldRepresentations
using StaticArrays
using LinearAlgebra
using Random
using Test

# Regression test: the error of the MLFMMTransmitMap must follow the requested accuracy.
# Before, the error grew for higher requested accuracies (1e-9 requested → error > 1), because
# the translation operators amplified the interpolation errors when the cutoff parameter L
# exceeded k⋅R of the shortest translation vector.
let
    rng = MersenneTwister(1)
    k0 = 2π # λ = 1
    xs = range(-3, 3; length=10)
    dippositions = [SVector(x, y, 0.0) for x in xs for y in xs]
    aut = HertzArray(
        dippositions,
        [SVector{3,ComplexF64}(1, 0, 0) for _ in dippositions],
        randn(rng, ComplexF64, length(dippositions)),
        k0,
    )

    ps = range(-5, 5; length=20)
    probepositions = [SVector(x, y, 3.0) for x in ps for y in ps]
    probe = ProbeAntenna(
        HertzArray(
            [SVector(0.0, 0.0, 0.0)], [SVector{3,ComplexF64}(1, 0, 0)], [complex(1.0)], k0
        ),
        0.1,
    )
    angles = [(0.0, 0.0, 0.0) for _ in probepositions]
    fs = IrregularFieldSampling(
        probepositions, angles, ones(Int, length(probepositions)), [probe]
    )
    bref = [AntennaFieldRepresentations.transmit(aut, probe, p) for p in probepositions]

    for accuracy in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8)
        A = AntennaFieldRepresentations.MLFMMTransmitMap(
            aut, fs, k0; expectedaccuracy=accuracy
        )
        b = A * aut.dipolemoments
        @test norm(b - bref) / norm(bref) < 10 * accuracy
    end

    # fail loudly if the translation operators are ill-conditioned
    @test_logs (:warn, r"amplify errors") match_mode = :any AntennaFieldRepresentations.MLFMMTransmitMap(
        aut, fs, k0; expectedaccuracy=1e-8, num_bufferboxes=1
    )

    # fail loudly if probes are too close to sources (no near-field part in the MLFMM)
    nearpositions = [SVector(x, 0.0, 0.1) for x in range(-2, 2; length=5)]
    fsnear = IrregularFieldSampling(
        nearpositions,
        [(0.0, 0.0, 0.0) for _ in nearpositions],
        ones(Int, length(nearpositions)),
        [probe],
    )
    @test_logs (:warn, r"not contained") match_mode = :any AntennaFieldRepresentations.MLFMMTransmitMap(
        aut, fsnear, k0
    )
end

@testset "Translation operators" begin
    AFR = AntennaFieldRepresentations
    for T in (Float64, Float32),
        L in (1, 4, 15, 40),
        direction in ([1, 0, 0], [0, 0, -1], [-1, 2, 3])

        sampling = GaussLegendreθRegularϕSampling(L + 1, 2L + 2)
        k = T(2π)
        R = SVector{3,T}((L + 1) / 5 * normalize(direction))
        θweights, ϕweights, θs, ϕs = weightsandsamples(sampling)
        er = [[sin(θ) * cos(ϕ), sin(θ) * sin(ϕ), cos(θ)] for θ in θs, ϕ in ϕs]

        # direct sum for every direction
        h = AFR.collectsphericalHankel2(L + 1, k * norm(R))
        direct = map(er) do e
            P = AFR.collectPl(L, dot(e, normalize(R)))
            return sum((-im)^ℓ * (2ℓ + 1) * h[ℓ + 1] * P[ℓ + 1] for ℓ in 0:L) / 2AFR.Z₀
        end
        operator = AFR._initialize_plannedtransfer(R, k, sampling, L).transfermatrix
        @test operator isa Matrix{Complex{T}}
        @test operator ≈ direct rtol = 10 * L * eps(T)
        weighted = AFR._initialize_plannedtransfer(R, k, sampling, L; multiplyweights=true)
        @test weighted.transfermatrix ≈ direct .* θweights .* ϕweights' rtol =
            10 * L * eps(T)
    end

    # the integral over the plane waves gives the spherical wave of the shifted source
    L, d = 30, [0.3, -0.2, 0.4]
    sampling = GaussLegendreθRegularϕSampling(L + 1, 2L + 2)
    θs, ϕs = samples(sampling)
    for R in (SVector(0.0, 4.0, 3.0), SVector(-20.0, 7.0, -50.0))
        operator = AFR._initialize_plannedtransfer(R, 2π, sampling, L; multiplyweights=true)
        wave = sum(
            operator.transfermatrix[i, j] *
            cispi(-2 * dot(d, [sin(θ) * cos(ϕ), sin(θ) * sin(ϕ), cos(θ)])) for
            (i, θ) in enumerate(θs), (j, ϕ) in enumerate(ϕs)
        )
        D = norm(R + d)
        @test wave ≈ im / AFR.Z₀ * cispi(-2D) / D rtol = 1e-9
    end
end
