using AntennaFieldRepresentations
using StaticArrays
using LinearAlgebra
using Random
using Test

# The root box of the tree must contain all sources for every position of the probes. Before, sources were lost
# without a warning if all probes were close to a corner of the source box, e.g., for a scan of one quadrant.
let AFR = AntennaFieldRepresentations
    rng = MersenneTwister(3)
    k0 = 2π # λ = 1
    probe = ProbeAntenna(
        HertzArray(
            [SVector(0.0, 0.0, 0.0)], [SVector{3,ComplexF64}(1, 0, 0)], [complex(1.0)], k0
        ),
        0.1,
    )
    xs = range(-3.9, 3.9; length=14)
    planararray = [SVector(x, y, 0.0) for x in xs for y in xs]
    singlepoint = [SVector(0.1, 0.2, 0.3)]
    for sourcepositions in (planararray, singlepoint)
        aut = HertzArray(
            sourcepositions,
            [SVector{3,ComplexF64}(randn(rng, ComplexF64, 3)) for _ in sourcepositions],
            randn(rng, ComplexF64, length(sourcepositions)),
            k0,
        )
        for signs in Iterators.product((-1, 1), (-1, 1), (-1, 1))
            probepositions = [
                SVector(signs .* (x, y, 4.0)) for x in range(0.2, 7; length=7) for
                y in range(0.2, 7; length=7)
            ]
            fs = IrregularFieldSampling(
                probepositions,
                [(0.0, 0.0, 0.0) for _ in probepositions],
                ones(Int, length(probepositions)),
                [probe],
            )
            bref = [AFR.transmit(aut, probe, p) for p in probepositions]
            A = AFR.MLFMMTransmitMap(aut, fs, k0)
            @test norm(A * aut.dipolemoments - bref) / norm(bref) < 1e-2
        end
    end
end
