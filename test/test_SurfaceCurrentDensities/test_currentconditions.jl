using AntennaFieldRepresentations
using AntennaFieldRepresentations: MLFMMTransmitMap
using BEAST
using CompScienceMeshes
using IterativeSolvers
using LinearAlgebra
using StaticArrays
using Test

# Dipoles inside of a small box are replaced by equivalent surface currents. A box is used,
# because its edges are more demanding for the discretization than a smooth surface.
let
    Z₀ = AntennaFieldRepresentations.Z₀
    k0 = 2π # λ = 1
    mesh = CompScienceMeshes.translate(
        meshcuboid(0.6, 0.6, 0.6, 0.2), SVector(-0.3, -0.3, -0.3)
    )
    rwg = raviartthomas(mesh)
    bc = buffachristiansen(mesh)
    n = numfunctions(rwg)
    # deterministic coefficients without structure
    pseudorandom(factor, length) = [cis(factor * k^2) for k in 1:length]
    x = pseudorandom(1, 2n)

    dipoles = HertzArray(
        [[0.1, 0.05, 0.05], [-0.05, 0.1, -0.05]],
        [complex.([1.0, 0.0, 0.3]), complex.([0.0, 1.0, 0.0])],
        [1.0 + 0.0im, 0.5 - 0.8im],
        k0,
    )
    function withcoefficients(currents, coefficients)
        result = copy(currents)
        result .= coefficients
        return result
    end
    function interiorfield(currents, coefficients)
        points = [0.12 .* [x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]
        c = withcoefficients(currents, coefficients)
        return norm(reduce(vcat, [efield(c, R) for R in points]))
    end
    function farfieldmatrix(currents, sampling)
        patterns = AntennaFieldRepresentations.individualfarfields(currents, sampling)
        return reduce(hcat, [vec(pattern.EθEϕ) for pattern in patterns])
    end
    # minimum-norm solution by a truncated singular value decomposition
    function minimumnorm(A, b; tolerance=1e-5)
        F = svd(A)
        index = F.S .> tolerance * F.S[1]
        return F.V[:, index] * ((F.U[:, index]' * b) ./ F.S[index])
    end
    relativeerror(a, b) = norm(a - b) / norm(b)

    # probes in a distance of 3λ
    probe = ProbeAntenna(
        HertzArray([[0.0, 0.0, 0.0]], [complex.([1.0, 0.0, 0.0])], [complex(1.0)], k0), 0.1
    )
    angles = [
        (χ, θ, ϕ) for χ in (0.0, π / 2) for θ in range(0.2, 2.9; length=8) for
        ϕ in range(0, 5.7; length=11)
    ]
    positions = [3 .* [sin(θ) * cos(ϕ), sin(θ) * sin(ϕ), cos(θ)] for (_, θ, ϕ) in angles]
    fs = IrregularFieldSampling(positions, angles, ones(Int, length(angles)), [probe])

    @testset "Fields of electric and magnetic currents" begin
        θ, ϕ = 0.7, 1.9
        eᵣ = [sin(θ) * cos(ϕ), sin(θ) * sin(ϕ), cos(θ)]
        eθ = [cos(θ) * cos(ϕ), cos(θ) * sin(ϕ), -sin(θ)]
        eϕ = [-sin(ϕ), cos(ϕ), 0.0]
        r = 1e5
        for magneticspace in (rwg, bc)
            both = ElectricMagneticCurrentDensity(
                Radiated(), rwg, x, k0; magneticspace=magneticspace
            )
            @test magneticcurrents(both) == x[(n + 1):end]
            for currents in (electriccurrents(both), magneticcurrents(both), both)
                Eθ, Eϕ = farfield(currents, (θ, ϕ))
                # near field functions, evaluated in a large distance
                E, H = ehfield(currents, r * eᵣ)
                @test relativeerror(E * r * cis(k0 * r), Eθ * eθ + Eϕ * eϕ) < 2e-3
                @test relativeerror(Z₀ * H, cross(eᵣ, E)) < 1e-4
                # patterns which are used by the MLFMM
                sampling = AntennaFieldRepresentations._standardsampling(3)
                θs, ϕs = samples(sampling)
                pattern = reshape(
                    farfieldmatrix(currents, sampling) * Vector(currents),
                    length(θs),
                    length(ϕs),
                    2,
                )
                @test relativeerror(
                    pattern[2, 3, :], collect(farfield(currents, (θs[2], ϕs[3])))
                ) < 2e-3
            end
        end
    end

    # The reference points of the basis functions stayed at the old place, and the MLFMM was wrong
    @testset "Moved currents" begin
        shift, eulerangles = [3.0, 0.0, 0.0], (0.4, 0.7, 1.5)
        rotation = AntennaFieldRepresentations.rot_mat_zyz(eulerangles...)
        points = [[0.5, 0.4 * k, 3.0] for k in -2:2]
        for space in (rwg, bc), E in (Electric, Magnetic)
            currents = SurfaceCurrentDensity{Radiated,E,typeof(space),ComplexF64}(
                space, x[1:n], k0
            )
            referencepoints = copy(BEAST.positions(space))
            field = reduce(hcat, [efield(currents, R) for R in points])
            shifted = AntennaFieldRepresentations.spatialshift(currents, shift)
            # field and points of observation move together with the currents
            for (moved, newpoints, newfield) in (
                (currents, points, field),
                (shifted, [R + shift for R in points], field),
                (
                    AntennaFieldRepresentations.rotate(shifted, eulerangles...),
                    [rotation * (R + shift) for R in points],
                    rotation * field,
                ),
            )
                direct = reduce(hcat, [efield(moved, R) for R in newpoints])
                @test direct ≈ newfield
                A = MLFMMTransmitMap(moved, EfieldSampling(newpoints, k0), k0)
                @test relativeerror(transpose(reshape(A * moved, :, 3)), newfield) < 1e-3
            end
            @test currents.functionspace === space
            @test BEAST.positions(space) == referencepoints
            @test reduce(hcat, [efield(currents, R) for R in points]) == field
        end
    end

    @testset "MLFMMTransmitMap" begin
        for magneticspace in (rwg, bc)
            currents = ElectricMagneticCurrentDensity(
                Radiated(), rwg, x, k0; magneticspace=magneticspace
            )
            A = MLFMMTransmitMap(currents, fs, k0; expectedaccuracy=1e-4)
            b = A * x
            bref = map(positions, angles) do R, angle
                polarization = AntennaFieldRepresentations.rot_mat_zyz(angle...)[:, 1]
                return transpose(polarization) * efield(currents, R) / 2
            end
            @test relativeerror(b, bref) < 1e-4
            y = pseudorandom(3, length(b))
            @test dot(y, b) ≈ dot(adjoint(A) * y, x)
            @test transpose(y) * b ≈ transpose(transpose(A) * y) * x
        end
    end

    sampling = AntennaFieldRepresentations._standardsampling(9)
    b = Vector(changerepresentation(PlaneWaveExpansion, dipoles; samplingstrategy=sampling))
    currents = ElectricMagneticCurrentDensity(Radiated(), rwg, k0)
    A = farfieldmatrix(currents, sampling)
    unconstrained = minimumnorm(A, b)
    @test relativeerror(A * unconstrained, b) < 1e-5
    # interior field relative to the unconstrained solution
    function relativeinteriorfield(currents, coefficients)
        return interiorfield(currents, coefficients) / interiorfield(
            ElectricMagneticCurrentDensity(Radiated(), rwg, k0), unconstrained
        )
    end

    @testset "Love currents, $testing" for (testing, limit) in
                                           ((RWGTesting(), 0.05), (BCTesting(), 0.025))
        y = pseudorandom(3, 2n)

        L = LoveConstraintMap(currents; testing=testing)
        coefficients =
            Matrix(addconstraint(A, L; relativeweight=1e-6)) \ [b; zeros(size(L, 1))]
        @test relativeerror(A * coefficients, b) < 1e-4
        @test relativeinteriorfield(currents, coefficients) < 0.02
        @test dot(y, L * x) ≈ dot(adjoint(L) * y, x)
        @test transpose(y) * (L * x) ≈ transpose(transpose(L) * y) * x

        P = CalderonProjectorMap(currents; testing=testing)
        coefficients = P * (A' * minimumnorm(A * Matrix(P) * A', b; tolerance=1e-8))
        @test relativeerror(A * coefficients, b) < 1e-4
        @test relativeinteriorfield(currents, coefficients) < limit
        # Love currents are (almost) not changed by the projector (coarse mesh with edges)
        @test relativeerror(P * coefficients, coefficients) < 0.25
        @test dot(y, P * x) ≈ dot(adjoint(P) * y, x)
        @test transpose(y) * (P * x) ≈ transpose(transpose(P) * y) * x
    end

    @testset "Iterative solution with the MLFMM" begin
        A_mlfmm = MLFMMTransmitMap(currents, fs, k0; expectedaccuracy=1e-4)
        measurement = [
            transmit(
                dipoles,
                ProbeAntenna(
                    AntennaFieldRepresentations.rotate(probe.aut_field, χ, θ, ϕ), 0.1
                ),
                R,
            ) for (R, (χ, θ, ϕ)) in zip(positions, angles)
        ]
        L = LoveConstraintMap(currents; testing=RWGTesting())
        B = addconstraint(A_mlfmm, L; relativeweight=1e-4)
        coefficients = lsqr(B, [measurement; zeros(size(L, 1))]; maxiter=150)
        @test relativeerror(A * coefficients, b) < 5e-3
        @test relativeinteriorfield(currents, coefficients) < 0.02
    end

    @testset "Huygens sources" begin
        electriconly = [minimumnorm(A[:, 1:n], b); zeros(n)]
        magneticparts = map((rwg, bc)) do magneticspace
            huygenscurrents = ElectricMagneticCurrentDensity(
                Radiated(), rwg, k0; magneticspace=magneticspace
            )
            A = farfieldmatrix(huygenscurrents, sampling)
            H = HuygensSourceMap(huygenscurrents)
            coefficients = H * minimumnorm(A * Matrix(H), b)
            @test relativeerror(A * coefficients, b) < 1e-4
            # Huygens sources radiate mainly outward
            @test relativeinteriorfield(huygenscurrents, coefficients) <
                0.2 * relativeinteriorfield(currents, electriconly)

            y = pseudorandom(3, 2n)
            @test dot(y, H * x[1:n]) ≈ dot(adjoint(H) * y, x[1:n])
            @test transpose(y) * (H * x[1:n]) ≈ transpose(transpose(H) * y) * x[1:n]
            @test HuygensSourceMap(huygenscurrents; χ=1) * x[1:n] ≈ [x[1:n]; zeros(n)]

            # fields of the magnetic currents alone
            magnetic = H * unconstrained[1:n]
            magnetic[1:n] .= 0
            return A * magnetic
        end
        # both bases approximate the same magnetic currents (coarse mesh with edges)
        @test relativeerror(magneticparts...) < 0.2
    end

    @testset "Invalid arguments" begin
        plate = raviartthomas(meshrectangle(0.4, 0.4, 0.2))
        inward = raviartthomas(-mesh)
        for map in (LoveConstraintMap, CalderonProjectorMap)
            @test_throws "closed" map(ElectricMagneticCurrentDensity(Radiated(), plate, k0))
            @test_throws "outward" map(
                ElectricMagneticCurrentDensity(Radiated(), inward, k0)
            )
            @test_throws "RWG" map(ElectricMagneticCurrentDensity(Radiated(), bc, k0))
            @test_throws "same RWG" map(
                ElectricMagneticCurrentDensity(Radiated(), rwg, k0; magneticspace=bc)
            )
        end
        @test_throws ArgumentError HuygensSourceMap(currents; χ=0)
        @test_throws DimensionMismatch ElectricMagneticCurrentDensity(
            Radiated(), rwg, zeros(ComplexF64, 3), k0
        )
        @test_throws DimensionMismatch addconstraint(ones(2, 3), ones(2, 4))
    end
end
