using AntennaFieldRepresentations
using LinearAlgebra
using Random
using Test

let
    rng = MersenneTwister(1234)
    λ = 1.0
    k0 = 2π / λ

    # small random antennas under test
    ndipoles = 6
    dippositions = [0.3λ .* (rand(rng, 3) .- 0.5) for _ in 1:ndipoles]
    diporientations = [normalize(randn(rng, ComplexF64, 3)) for _ in 1:ndipoles]
    dipmoments = randn(rng, ComplexF64, ndipoles)
    auts = (
        HertzArray(dippositions, diporientations, dipmoments, k0),
        FitzgeraldArray(dippositions, diporientations, dipmoments, k0),
    )

    # sampling positions a few wavelengths away from the antennas
    N = 10
    positions = [(2.5λ + rand(rng) * λ) .* normalize(randn(rng, 3)) for _ in 1:N]

    # pointwise evaluation of an IrregularFieldSampling via `transmit`
    function pointwise(aut, fs)
        b = zeros(ComplexF64, size(fs.positions))
        for k in eachindex(b)
            χ, θ, ϕ = fs.eulerangles[k]
            probe = fs.probes[fs.probeIDs[k]]
            rotatedprobe = AntennaFieldRepresentations.rotate(probe.aut_field, χ, θ, ϕ)
            b[k] = transmit(aut, ProbeAntenna(rotatedprobe, 0.0), fs.positions[k])
        end
        return b
    end
    function fieldmatrix(fieldfunction, aut)
        return permutedims(reduce(hcat, [fieldfunction(aut, R) for R in positions]))
    end
    relerr(a, b) = maximum(abs.(a - b)) / maximum(abs.(b))

    for (samplingfunction, fieldfunction) in
        ((EfieldSampling, efield), (HfieldSampling, hfield))
        @testset "$(samplingfunction)" begin
            fs = samplingfunction(positions, k0)
            @test fs isa IrregularFieldSampling
            @test size(fs.positions) == (N, 3)
            @test length(fs) == 3N
            @test getwavenumber(fs.probes[1]) == k0

            # columns 1, 2, 3 correspond to x-, y-, z-oriented probes
            for (col, e) in enumerate(([1, 0, 0], [0, 1, 0], [0, 0, 1]))
                for k in 1:N
                    χ, θ, ϕ = fs.eulerangles[k, col]
                    rotatedprobe = AntennaFieldRepresentations.rotate(
                        fs.probes[1].aut_field, χ, θ, ϕ
                    )
                    @test rotatedprobe.orientations[1] ≈ e atol = 1e-14
                    @test fs.positions[k, col] ≈ positions[k]
                end
            end

            for aut in auts
                ref = fieldmatrix(fieldfunction, aut)

                # pointwise: columns equal x-, y-, z-components of the field (incl. sign and scaling)
                b = pointwise(aut, fs)
                @test relerr(b, ref) < 1e-12

                # MLFMM
                A = AntennaFieldRepresentations.MLFMMTransmitMap(aut, fs, k0)
                bmlfmm = reshape(A * aut, N, 3)
                @test relerr(bmlfmm, ref) < 1e-3 # default expectedaccuracy
            end

            # deprecated method without wavenumber still works pointwise
            fsdep = @test_deprecated samplingfunction(positions)
            @test fsdep.eulerangles == fs.eulerangles
            @test fsdep.positions == fs.positions
            @test relerr(pointwise(auts[1], fsdep), fieldmatrix(fieldfunction, auts[1])) <
                1e-12
        end
    end
end
