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
