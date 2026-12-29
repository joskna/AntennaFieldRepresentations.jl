include("probeantenna.jl")

"""
    FieldSampling{C}

Abstract type for various field samplings.
"""
abstract type FieldSampling{C} <: AbstractVector{C} end
Base.length(fs::FieldSampling) = prod(size(fs))

"""
    IrregularFieldSampling{N, T, C}

Field sampling with arbitrary probes at irregularly distributed measurement positions.

# Type Parameters
- `N <: ProbeAntenna`
- `T <: Real`
- `C <: Complex`
"""
struct IrregularFieldSampling{P<:ProbeAntenna,T<:Real,C<:Complex} <: FieldSampling{C}
    positions::Array{SVector{3,T}}
    eulerangles::Array{Tuple{T,T,T}}
    probeIDs::Array{<:Integer}
    probes::Vector{P}
    S21values::Array{C}

    function IrregularFieldSampling(
        positions::Array{SVector{3,T}},
        eulerangles::Array{Tuple{T,T,T}},
        probeIDs::Array{<:Integer},
        probes::Vector{P},
        S21values::Array{C},
    ) where {P,T,C}
        (size(positions) != size(eulerangles)) && throw(
            DimensionMismatch(
                "Input dimensions of position list and rotation angle list do not match.",
            ),
        )
        (size(positions) != size(probeIDs)) && throw(
            DimensionMismatch(
                "Input dimensions of position list and probeID list do not match."
            ),
        )
        (size(positions) != size(S21values)) && throw(
            DimensionMismatch(
                "Input dimensions of position list and S₂₁-list do not match."
            ),
        )
        return new{P,T,C}(positions, eulerangles, probeIDs, probes, S21values)
    end
end
Base.size(fs::IrregularFieldSampling) = (length(fs.S21values),)
Base.getindex(fs::IrregularFieldSampling, i) = getindex(fs.S21values, i)
Base.setindex!(fs::IrregularFieldSampling, i, v) = setindex!(fs.S21values, i, v)
function Base.similar(fs::IrregularFieldSampling)
    return IrregularFieldSampling(
        fs.positions, fs.eulerangles, fs.probeIDs, fs.probes, similar(fs.S21values)
    )
end
function asvector(fs::IrregularFieldSampling)
    return vec(fs.S21values)
end
function IrregularFieldSampling(
    positions::Array{SVector{3,T}},
    eulerangles::Array{Tuple{T,T,T}},
    probeIDs::Array{<:Integer},
    probes::Vector{P},
) where {P<:ProbeAntenna,T<:Real}
    S21values = zeros(Complex{T}, size(positions))
    return IrregularFieldSampling(positions, eulerangles, probeIDs, probes, S21values)
end

"""
    IrregularFieldSampling(positions::Array{V}, eulerangles::Array{D}, probeIDs::Array{<:Integer}, probes::Vector{P}) where{V, D, P<:ProbeAntenna}

Returns an `IrregularFieldSampling` struct for sampling an `AntennaFieldRepresentation` with arbitrary probes at irregularly distributed measurement positions.

# Inputs:
- `positions::Array{V}` : An array of 3D position vectors. Julia must be able to `convert` the type `V` into an `SVector{3,T<:Real}`.
- `eulerangles::Array{D}` : An array of 3-Tuples denoting the Euler angles `χ`, `ϑ`, and , `φ`  for rotating the probe antenna at each sample position. The definition of the Euler angles is aligned with their definition in the `rotate` function. Julia must be able to `convert` the type `D` into a `Tuple{T,T,T}}`.
- `probeIDs::Array{<:Integer}` : Array of probeIDs (= indices) to assign a probe from the list `probes` to each sample.
- `probes::Vector{P<:ProbeAntenna}`: Vector of probe antennas which occur in the field sampling 
"""
function IrregularFieldSampling(
    positions::Array{V},
    eulerangles::Array{D},
    probeIDs::Array{<:Integer},
    probes::Vector{P},
) where {V,D,P<:ProbeAntenna}
    T = eltype(V)
    return IrregularFieldSampling(
        convert.(SVector{3,T}, positions),
        convert.(Tuple{T,T,T}, Tuple.(eulerangles)),
        probeIDs,
        probes,
    )
end

"""
    EfieldSampling(positions::Vector{V}, wavenumber::Real)

Returns an `IrregularFieldSampling` struct for sampling the electric field of an `AntennaFieldRepresentation` at given positions with Hertzian dipole probes.

For an input vector `positions` containing `N` position entries, the resulting `IrregularFieldSampling` provides the `S₂₁`-measurement signal in a `N × 3` matrix,
where the columns correspond to the x-, y-, and z-component of the E-field, respectively.
That is, `reshape(A * aut_field, N, 3)` with `A = AntennaFieldRepresentations.MLFMMTransmitMap(aut_field, EfieldSampling(positions, k0), k0)` approximates `[efield(aut_field, R) for R in positions]` arranged row-wise.
The probe dipole moments are normalized such that the received signal equals the respective E-field component.

# Inputs:
- `positions::Vector{V}` : A vector of 3D position vectors. Julia must be able to `convert` the type `V` into an `SVector{3,T<:Real}`.
- `wavenumber::Real` : The wavenumber `k₀` of the probes. It must equal the wavenumber of the `AntennaFieldRepresentation` to be sampled, since fast transmission algorithms (e.g. `MLFMMTransmitMap`) evaluate the probe patterns at the probe's wavenumber.

!!! compat
    The method `EfieldSampling(positions)` without a wavenumber is deprecated. It creates probes with wavenumber zero, which only works for pointwise evaluation via `transmit` but yields wrong (all-zero) results with `MLFMMTransmitMap`.
"""
function EfieldSampling(positions::Vector{V}, wavenumber::Real) where {V}
    T = float(eltype(V))
    probe = ProbeAntenna(
        HertzArray([zeros(T, 3)], [Complex{T}.([0, 0, 1])], [Complex{T}(2)], T(wavenumber)),
        zero(T),
    )
    return _cartesianfieldsampling(positions, probe, T)
end
function EfieldSampling(positions::Vector{V}) where {V}
    Base.depwarn(
        "`EfieldSampling(positions)` is deprecated, use `EfieldSampling(positions, wavenumber)` instead. " *
        "Without a wavenumber, the probes have wavenumber zero and `MLFMMTransmitMap` returns wrong results.",
        :EfieldSampling,
    )
    return EfieldSampling(positions, zero(float(eltype(V))))
end

"""
    HfieldSampling(positions::Vector{V}, wavenumber::Real)

Returns an `IrregularFieldSampling` struct for sampling the magnetic field of an `AntennaFieldRepresentation` at given positions with Fitzgerald dipole probes.

For an input vector `positions` containing `N` position entries, the resulting `IrregularFieldSampling` provides the `S₂₁`-measurement signal in a `N × 3` matrix,
where the columns correspond to the x-, y-, and z-component of the H-field, respectively.
That is, `reshape(A * aut_field, N, 3)` with `A = AntennaFieldRepresentations.MLFMMTransmitMap(aut_field, HfieldSampling(positions, k0), k0)` approximates `[hfield(aut_field, R) for R in positions]` arranged row-wise.
The probe dipole moments are normalized such that the received signal equals the respective H-field component
(a Fitzgerald dipole with magnetic moment `Iₘ ℓ` receives `-0.5 Iₘ ℓ ⋅ H`, hence the probes have the dipole moment `-2`).

# Inputs:
- `positions::Vector{V}` : A vector of 3D position vectors. Julia must be able to `convert` the type `V` into an `SVector{3,T<:Real}`.
- `wavenumber::Real` : The wavenumber `k₀` of the probes. It must equal the wavenumber of the `AntennaFieldRepresentation` to be sampled, since fast transmission algorithms (e.g. `MLFMMTransmitMap`) evaluate the probe patterns at the probe's wavenumber.

!!! compat
    The method `HfieldSampling(positions)` without a wavenumber is deprecated. It creates probes with wavenumber zero, which only works for pointwise evaluation via `transmit` but yields wrong (all-zero) results with `MLFMMTransmitMap`.
"""
function HfieldSampling(positions::Vector{V}, wavenumber::Real) where {V}
    T = float(eltype(V))
    probe = ProbeAntenna(
        FitzgeraldArray(
            [zeros(T, 3)], [Complex{T}.([0, 0, 1])], [Complex{T}(-2)], T(wavenumber)
        ),
        zero(T),
    )
    return _cartesianfieldsampling(positions, probe, T)
end
function HfieldSampling(positions::Vector{V}) where {V}
    Base.depwarn(
        "`HfieldSampling(positions)` is deprecated, use `HfieldSampling(positions, wavenumber)` instead. " *
        "Without a wavenumber, the probes have wavenumber zero and `MLFMMTransmitMap` returns wrong results.",
        :HfieldSampling,
    )
    return HfieldSampling(positions, zero(float(eltype(V))))
end

"""
    _cartesianfieldsampling(positions::Vector, probe::ProbeAntenna, T::Type{<:Real})

Return an `IrregularFieldSampling` of size `length(positions) × 3`, where the z-oriented dipole `probe`
is rotated into x-, y-, and z-direction in the first, second, and third column, respectively.
"""
function _cartesianfieldsampling(
    positions::Vector, probe::ProbeAntenna, ::Type{T}
) where {T}
    pos1 = convert.(SVector{3,T}, positions)
    pos = [pos1 pos1 pos1]

    tuple1 = convert(Tuple{T,T,T}, (0, pi / 2, 0)) # for x-oriented dipole
    tuple2 = convert(Tuple{T,T,T}, (0, pi / 2, pi / 2)) # for y-oriented dipole
    tuple3 = convert(Tuple{T,T,T}, (0, 0, 0)) # for z-oriented dipole
    eulerangles = Array{Tuple{T,T,T}}(undef, length(positions), 3)
    for k in 1:size(eulerangles, 1)
        eulerangles[k, 1] = tuple1
        eulerangles[k, 2] = tuple2
        eulerangles[k, 3] = tuple3
    end

    probeIDs = ones(Int, size(pos))
    return IrregularFieldSampling(pos, eulerangles, probeIDs, [probe])
end

# """
#     RegularSphericalFieldSampling{Y, H, C}

# Field sampling on spherical measurement surface with measurement positions distributed according to a `SphereSamplingStrategy`.

# # Type Parameters
# - `Y <: SphereSamplingStrategy`
# - `H <: AbstractSphericalCoefficients`
# - `C <: Complex`
# """
# struct RegularSphericalFieldSampling{
#     Y<:SphereSamplingStrategy,
#     H<:AbstractSphericalCoefficients,
#     C<:Complex,
# } <: FieldSampling{C}
#     samplingstrategy::Y
#     incidentcoefficients::H
#     S21values::Array{C,3}
# end
# Base.size(fs::RegularSphericalFieldSampling) = length(fs.S21values)
# Base.getindex(fs::RegularSphericalFieldSampling, i) = getindex(fs.S21values, i)
# Base.setindex!(fs::RegularSphericalFieldSampling, i, v) = setindex!(fs.S21values, i, v)
# function Base.similar(fs::RegularSphericalFieldSampling)
#     return RegularSphericalFieldSampling(
#         fs.samplingstrategy,
#         fs.incidentcoefficients,
#         similar(fs.S21values),
#     )
# end
# function asvector(fs::RegularSphericalFieldSampling)
#     return vec(fs.S21values)
# end

"""
    SphericalFieldSampling{Y,H,C} <: FieldSampling{C}

Field sampling on spherical measurement surface with measurement positions distributed according to a `SphereSamplingStrategy`.

# Type Parameters
- `Y <: SphereSamplingStrategy`
- `H <: AbstractSphericalCoefficients`
- `C <: Complex`
"""
struct SphericalFieldSampling{
    Y<:SphereSamplingStrategy,H<:AbstractSphericalCoefficients,C<:Complex
} <: FieldSampling{C}
    incidentcoefficients::H
    samplingstrategy::Y
    S21values::Array{C,3}
end
function SphericalFieldSampling(
    samplingstrategy::Y, incidentcoefficiens::A
) where {C,Y<:SphereSamplingStrategy,A<:AbstractSphericalCoefficients{C}}
    samplecountθ, samplecountϕ = _countsamples(samplingstrategy)
    S21values = zeros(C, samplecountθ, samplecountϕ, 2)
    return SphericalFieldSampling{Y,A,C}(incidentcoefficiens, samplingstrategy, S21values)
end
function asvector(x::Array{C}) where {C}
    return vec(x)
end
Base.size(fs::SphericalFieldSampling) = (length(fs.S21values),)
Base.getindex(fs::SphericalFieldSampling, i) = getindex(fs.S21values, i)
Base.setindex!(fs::SphericalFieldSampling, i, v) = setindex!(fs.S21values, i, v)
function Base.similar(fs::SphericalFieldSampling)
    return SphericalFieldSampling(
        deepcopy(fs.incidentcoefficients), fs.samplingstrategy, similar(fs.S21values)
    )
end

"""
    transmit(aut_field::AntennaFieldRepresentation{Radiated}, fs::SphericalFieldSampling)

Return the `S₂₁`-values of the spherical field sampling `fs` for the radiated field `aut_field`.

`aut_field` is converted into a `SphericalWaveExpansion` with the mode order of the incident
probe coefficients of `fs`; higher-order modes of the AUT do not couple to the probe.
"""
function transmit(
    aut_field::AntennaFieldRepresentation{Radiated}, fs::SphericalFieldSampling
)
    _, Lmax, _ = j_to_sℓm(length(fs.incidentcoefficients))
    swe = changerepresentation(SphericalWaveExpansion, aut_field; L=Lmax)
    return transmit(swe, fs)
end
