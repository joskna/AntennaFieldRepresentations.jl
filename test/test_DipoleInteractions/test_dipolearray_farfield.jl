using AntennaFieldRepresentations
using Test

# Regression test: the absorbed fields of real dipoles are the time-reversed radiated fields
# (which turns the electric current around), the incident fields are half the difference
let
    p = complex.([1.0, 2.0, 0.5])
    dipole(P, E) = DipoleArray{P,E}([[0.0, 0.0, 0.0]], [p], [complex(1.0)], 2π)
    R = [0.3, -0.2, 0.25]
    for (E, s) in ((Electric, -1), (Magnetic, 1))
        radiated, absorbed, incident = dipole.((Radiated, Absorbed, Incident), E)
        @test efield(absorbed, R) ≈ s * conj(efield(radiated, R))
        @test hfield(absorbed, R) ≈ -s * conj(hfield(radiated, R))
        @test efield(incident, R) ≈ (efield(absorbed, R) - efield(radiated, R)) / 2
        @test hfield(incident, R) ≈ (hfield(absorbed, R) - hfield(radiated, R)) / 2
    end
end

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
