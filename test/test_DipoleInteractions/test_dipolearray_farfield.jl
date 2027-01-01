using AntennaFieldRepresentations
using Test

# Regression test: the three-argument method `farfield(dipoles, θ, ϕ)` must agree with
# the tuple method `farfield(dipoles, (θ, ϕ))` for both Hertz and Fitzgerald arrays.
let
    λ = 0.2
    k0 = 2π / λ
    positions = [[0.1, -0.2, 0.3], [-0.05, 0.15, 0.0], [0.0, 0.0, -0.25]]
    orientations = [
        complex.([0.0, 0.0, 1.0]), complex.([1.0, 0.0, 0.0]), complex.([0.0, 1.0, 1.0]) / √2
    ]
    moments = [complex(1.0, 0.5), complex(-0.3, 0.2), complex(0.7, -1.1)]

    hertz = HertzArray(positions, orientations, moments, k0)
    fitzgerald = FitzgeraldArray(positions, orientations, moments, k0)

    for dipoles in (hertz, fitzgerald)
        for θ in (0.0, 0.4, π / 2, 2.5), ϕ in (0.0, 1.1, 4.0)
            @test farfield(dipoles, θ, ϕ) == farfield(dipoles, (θ, ϕ))
        end
        # mixed argument types are promoted
        @test farfield(dipoles, 1, 0.5) == farfield(dipoles, (1.0, 0.5))
        @test farfield(dipoles, 0.3, 2) == farfield(dipoles, (0.3, 2.0))
    end
end

# Regression test: `spatialshift` and `setwavenumber!` always threw an error
let
    shift = [0.4, -1.3, 0.7]
    R = [2.0, 3.0, -1.5]
    dipoles = HertzArray([[0.1, -0.2, 0.3]], [[1.0, 0.5im, 0.2]], [1.0 + 2.0im], 2π)
    @test efield(spatialshift(dipoles, shift), R + shift) ≈ efield(dipoles, R)

    for field in (dipoles, changerepresentation(PlaneWaveExpansion, dipoles))
        @test getwavenumber(setwavenumber!(field, 3.0)) == 3.0
    end
end
