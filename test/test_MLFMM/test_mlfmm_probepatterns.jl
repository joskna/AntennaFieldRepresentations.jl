using AntennaFieldRepresentations
using LinearAlgebra
using Random
using StaticArrays
using Test

let
    AFR = AntennaFieldRepresentations
    rng = MersenneTwister(1)
    k0 = 2π
    sampling = AFR._standardsampling(GaussLegendreθRegularϕSampling, 8)
    θs, ϕs = AFR.samples(sampling)
    θs, ϕs = π .- θs, mod2pi.(ϕs .+ π)

    # patterns from the stored patterns of the modes, and from one far field per direction
    coefficients = SphericalCoefficients(randn(rng, ComplexF64, 2 * 4 * (4 + 2)))
    for c in (coefficients, FirstOrderSphericalCoefficients(coefficients))
        swe = SphericalWaveExpansion(Radiated(), c, k0)
        modepatterns = AFR._modepatterns(swe, θs, ϕs)
        rotated = AFR.rotate(swe, 0.3, 1.1, -0.7)
        Eθ, Eϕ, Fθ, Fϕ = (zeros(ComplexF64, length(θs), length(ϕs)) for _ in 1:4)
        AFR._farfields!(Eθ, Eϕ, rotated, θs, ϕs, modepatterns)
        AFR._farfields!(Fθ, Fϕ, rotated, θs, ϕs, nothing)
        @test Eθ ≈ Fθ rtol = 1e-13
        @test Eϕ ≈ Fϕ rtol = 1e-13
    end

    # a dipole as probe, and the same probe in spherical modes
    dipole = HertzArray(
        [SVector(0.0, 0.0, 0.0)], [SVector{3,ComplexF64}(1, 0, 0)], [complex(1.0)], k0
    )
    modes = changerepresentation(SphericalWaveExpansion{Radiated}, dipole; L=3)
    positions = [SVector(x, y, 3.0) for x in -2:0.5:2 for y in -2:0.5:2]
    angles = [Tuple(2π * rand(rng, 3)) for _ in positions]
    sources = HertzArray(
        [SVector(x, y, 0.0) for x in -1:0.5:1 for y in -1:0.5:1],
        [SVector{3,ComplexF64}(1, 0, 0) for _ in 1:25],
        randn(rng, ComplexF64, 25),
        k0,
    )
    function measure(probes, probeIDs)
        fs = IrregularFieldSampling(
            positions, angles, probeIDs, [ProbeAntenna(p, 0.1) for p in probes]
        )
        return AFR.MLFMMTransmitMap(sources, fs, k0) * sources.dipolemoments
    end
    n = length(positions)
    b = measure([dipole], ones(Int, n))
    @test measure([modes], ones(Int, n)) ≈ b rtol = 1e-10

    # several probes in one map, modes of different orders and a dipole, one probe is not used
    function swe(L)
        return SphericalWaveExpansion(
            Radiated(), SphericalCoefficients(randn(rng, ComplexF64, 2L * (L + 2))), k0
        )
    end
    probes = [swe(4), swe(2), dipole, swe(1)]
    probeIDs = [mod1(k, 3) for k in 1:n]
    b = measure(probes, probeIDs)
    for (probeID, probe) in enumerate(probes[1:3])
        used = probeIDs .== probeID
        @test b[used] ≈ measure([probe], ones(Int, n))[used] rtol = 1e-12
    end

    # incident modes have no far field
    incident = SphericalWaveExpansion(Incident(), coefficients, k0)
    @test_throws MethodError measure([incident], ones(Int, n))
end
