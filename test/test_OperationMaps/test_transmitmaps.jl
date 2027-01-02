using AntennaFieldRepresentations
using LinearAlgebra

f = 1.5e9
λ = AntennaFieldRepresentations.c₀ / f
k0 = 2 * pi / λ

# small radiating dipole array (source)
dippositions = vec([
    [x, y, z] for x in (-0.25λ):(λ / 4):(0.25λ), y in (-0.25λ):(λ / 4):(0.0),
    z in (-0.5λ):(λ / 4):(0.5λ)
])
dipoles = AntennaFieldRepresentations.rotate(
    HertzArray(
        dippositions,
        [complex.([0.0, 0.0, 1.0]) for k in eachindex(dippositions)],
        ComplexF64.(cis.(eachindex(dippositions))),
        k0,
    ),
    0.7,
    0.9,
    1.3,
)

# irregular field sampling with two different probes, all samples ≥ 2λ away from the sources
# (the MLFMM does not compute near-field interactions; for very small source-probe distances
#  its accuracy degrades, therefore the samples are placed on a sphere with radius 6λ)
probes = [
    ProbeAntenna(
        HertzArray([[0.0, 0.0, 0.0]], [complex.([1.0, 0.0, 0.0])], [complex(1.0)], k0),
        λ / 10,
    ),
    ProbeAntenna(
        FitzgeraldArray([[0.0, 0.0, 0.0]], [complex.([0.0, 1.0, 0.0])], [complex(1.0)], k0),
        λ / 10,
    ),
]
θs = collect(range(0.1, π - 0.1; length=5))
ϕs = collect(range(0.0, 2π; length=7))[1:(end - 1)]
radius = 6λ
positions = [radius * [sin(θ) * cos(ϕ), sin(θ) * sin(ϕ), cos(θ)] for θ in θs, ϕ in ϕs]
eulerangles = [(0.1 * (i + j), θ, ϕ) for (i, θ) in enumerate(θs), (j, ϕ) in enumerate(ϕs)]
probeIDs = [isodd(i + j) ? 1 : 2 for i in eachindex(θs), j in eachindex(ϕs)]
fs = IrregularFieldSampling(positions, eulerangles, probeIDs, probes)

function pointwisetransmit(aut_field, fs)
    y = zeros(ComplexF64, length(fs))
    for k in eachindex(fs.positions)
        probe = fs.probes[fs.probeIDs[k]]
        χ, θ, ϕ = fs.eulerangles[k]
        rotatedprobe = ProbeAntenna(
            AntennaFieldRepresentations.rotate(probe.aut_field, χ, θ, ϕ), probe.probesize
        )
        y[k] = transmit(aut_field, rotatedprobe, fs.positions[k])
    end
    return y
end

@testset "TransmitMap(::DipoleArray, ::IrregularFieldSampling)" begin
    A = TransmitMap(dipoles, fs; expectedaccuracy=1e-4)
    @test A isa MLFMMTransmitMap
    @test size(A) == (length(fs), length(dipoles))
    bref = pointwisetransmit(dipoles, fs)
    b = A * dipoles
    @test norm(b - bref) / norm(bref) < 1e-3
end

@testset "DirectTransmitMap" begin
    L = 3
    swe = SphericalWaveExpansion(
        Radiated(), SphericalCoefficients(ComplexF64.(cis.(1:(2 * L * (L + 2))))), k0
    )
    # pointwise field evaluation of a PlaneWaveExpansion requires at least one order of
    # oversampling w.r.t. the mode order of the field to be exact
    pwe = changerepresentation(
        PlaneWaveExpansion,
        swe;
        samplingstrategy=GaussLegendreθRegularϕSampling(L + 2, 2 * L + 4),
    )
    for aut_field in (swe, pwe, dipoles)
        A = if aut_field isa DipoleArray
            DirectTransmitMap(aut_field, fs)
        else
            TransmitMap(aut_field, fs)
        end
        @test A isa DirectTransmitMap
        @test size(A) == (length(fs), length(aut_field))

        aut_field_ref = deepcopy(aut_field)
        bref = pointwisetransmit(aut_field, fs)
        b = A * aut_field
        @test norm(b - bref) / norm(bref) < 1e-12
        @test aut_field == aut_field_ref # input must not be modified
        if aut_field isa PlaneWaveExpansion # same field as swe
            @test norm(b - TransmitMap(swe, fs) * swe) / norm(b) < 1e-10
        end

        Amat = Matrix(A)
        @test Matrix(A') ≈ Amat'
        @test Matrix(transpose(A)) ≈ transpose(Amat)
        y = ComplexF64.(cis.(0.1 .* (1:length(fs))))
        @test A' * y ≈ Amat' * y
        @test transpose(A) * y ≈ transpose(Amat) * y
    end
end

@testset "Interpolation of regular samples close to the poles" begin
    for Jθ in (40, 41)
        pattern = changerepresentation(
            PlaneWaveExpansion, dipoles; samplingstrategy=RegularθRegularϕSampling(Jθ, 42)
        )
        for θϕ in ((0.05, 0.3), (0.2, 2.0), (3.1, 4.0))
            ff = collect(farfield(dipoles, θϕ))
            values = collect(AntennaFieldRepresentations.interpolate(θϕ, pattern))
            @test norm(values - ff) < 1e-4 * maximum(abs, pattern)
        end
    end
end

@testset "Resampling from and to regular samples" begin
    sampled(strategy) =
        changerepresentation(PlaneWaveExpansion, dipoles; samplingstrategy=strategy)
    for original in (
            GaussLegendreθRegularϕSampling(40, 80),
            RegularθRegularϕSampling(79, 80),
            RegularθRegularϕSampling(80, 80),
        ),
        target in (
            GaussLegendreθRegularϕSampling(12, 31),
            RegularθRegularϕSampling(21, 30),
            RegularθRegularϕSampling(22, 31),
        )

        exact = sampled(target)
        resampled = AntennaFieldRepresentations.resample(target, sampled(original))
        @test maximum(abs, resampled - exact) < 1e-7 * maximum(abs, exact)
        A = AntennaFieldRepresentations.ResampleMap(target, original)
        x, y = ComplexF64.(cis.(1:size(A, 2))), ComplexF64.(cis.((1:size(A, 1)) .^ 2))
        @test transpose(y) * (A * x) ≈ transpose(transpose(A) * y) * x
    end
    # the MLFMM would integrate products of the double order on these samples
    @test_throws ArgumentError MLFMMSource(
        dipoles, k0; samplingtype=RegularθRegularϕSampling
    )
end
