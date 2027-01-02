"""
    ElectricMagneticCurrentDensity{P, SJ, SM, C} <: AntennaFieldRepresentation{P, C}

Electric and magnetic surface current densities on a common Huygens surface.

Behaves like an `AbstractVector{C}` with extra context. The coefficient vector is `[j; v]` with
the coefficients `j` of the electric current density ``\\bm{J}`` (expanded in `electricspace`) and the
coefficients `v` of the normalized magnetic current density ``\\bm{M} / Z_0`` (expanded in
`magneticspace`). Due to the normalization, `j` and `v` have the same order of magnitude.

# Type Parameters
- `P <: PropagationType`
- `SJ <: BEAST.Space`: function space of the electric current density
- `SM <: BEAST.Space`: function space of the magnetic current density
- `C <: Complex`
"""
struct ElectricMagneticCurrentDensity{
    P<:PropagationType,SJ<:BEAST.Space{<:Real},SM<:BEAST.Space{<:Real},C<:Complex
} <: AntennaFieldRepresentation{P,C}
    electricspace::SJ
    magneticspace::SM
    excitations::Vector{C}
    wavenumber::Number
end

"""
    ElectricMagneticCurrentDensity(P, electricspace, [excitations], wavenumber; magneticspace=electricspace)

Return an [`ElectricMagneticCurrentDensity`](@ref).

# Arguments
- `P::PropagationType`: e.g., `Radiated()`
- `electricspace::BEAST.Space`: e.g., `raviartthomas(mesh)`
- `excitations::AbstractVector{<:Complex}`: coefficients `[j; v]` (default: zeros)
- `wavenumber::Number`
- `magneticspace::BEAST.Space`: e.g., `buffachristiansen(mesh)` (default: `electricspace`)
"""
function ElectricMagneticCurrentDensity(
    ::P,
    electricspace::SJ,
    excitations::AbstractVector{C},
    wavenumber::Number;
    magneticspace::SM=electricspace,
) where {P<:PropagationType,SJ<:BEAST.Space,SM<:BEAST.Space,C<:Complex}
    numcoefficients = BEAST.numfunctions(electricspace) + BEAST.numfunctions(magneticspace)
    length(excitations) == numcoefficients || throw(
        DimensionMismatch(
            "expected $numcoefficients coefficients, got $(length(excitations))"
        ),
    )
    return ElectricMagneticCurrentDensity{P,SJ,SM,C}(
        electricspace, magneticspace, collect(excitations), wavenumber
    )
end
function ElectricMagneticCurrentDensity(
    propagationtype::PropagationType,
    electricspace::BEAST.Space,
    wavenumber::Number;
    magneticspace::BEAST.Space=electricspace,
)
    numcoefficients = BEAST.numfunctions(electricspace) + BEAST.numfunctions(magneticspace)
    return ElectricMagneticCurrentDensity(
        propagationtype,
        electricspace,
        zeros(ComplexF64, numcoefficients),
        wavenumber;
        magneticspace=magneticspace,
    )
end

function asvector(currents::ElectricMagneticCurrentDensity)
    return currents.excitations
end
function Base.similar(currents::T) where {T<:ElectricMagneticCurrentDensity}
    return T(
        currents.electricspace,
        currents.magneticspace,
        similar(currents.excitations),
        currents.wavenumber,
    )
end
function Base.copy(currents::T) where {T<:ElectricMagneticCurrentDensity}
    return T(
        currents.electricspace,
        currents.magneticspace,
        Base.copy(currents.excitations),
        currents.wavenumber,
    )
end
function Base.getindex(currents::ElectricMagneticCurrentDensity, i)
    return getindex(currents.excitations, i)
end
function Base.setindex!(currents::ElectricMagneticCurrentDensity, i, v)
    return setindex!(currents.excitations, i, v)
end
function Base.size(currents::ElectricMagneticCurrentDensity)
    return size(currents.excitations)
end
function getwavenumber(currents::ElectricMagneticCurrentDensity)
    return currents.wavenumber
end
function setwavenumber!(currents::T, val::Number) where {T<:ElectricMagneticCurrentDensity}
    return T(currents.electricspace, currents.magneticspace, currents.excitations, val)
end

function spatialshift(currents::ElectricMagneticCurrentDensity, R)
    # `similar` shares the meshes, which must not be moved
    return spatialshift!(deepcopy(currents), currents, R)
end
# the vertices of all meshes and the reference points of the basis functions
function _pointlists(currents::ElectricMagneticCurrentDensity)
    electric, magnetic = currents.electricspace, currents.magneticspace
    return (
        _vertexlists(BEAST.geometry(electric))...,
        _vertexlists(BEAST.geometry(magnetic))...,
        BEAST.positions(electric),
        BEAST.positions(magnetic),
    )
end
_vertexlists(mesh) = (CompScienceMeshes.vertices(mesh),)
function _vertexlists(mesh::CompScienceMeshes.BarycentricRefinement)
    return (_vertexlists(mesh.mesh)..., _vertexlists(mesh.parent)...)
end
function spatialshift!(
    shifted_currents::T, currents::T, R
) where {T<:ElectricMagneticCurrentDensity}
    shift = Ref(SVector{3}(R))
    for (shiftedpoints, points) in zip(_pointlists(shifted_currents), _pointlists(currents))
        shiftedpoints === points &&
            throw(ArgumentError("the shifted currents need their own copy of the mesh"))
        shiftedpoints .= points .+ shift
    end
    shifted_currents.excitations .= currents.excitations
    return shifted_currents
end

"""
    electriccurrents(currents::ElectricMagneticCurrentDensity) -> SurfaceCurrentDensity

Return the electric surface current density ``\\bm{J}`` of `currents`.
"""
function electriccurrents(
    currents::ElectricMagneticCurrentDensity{P,SJ,SM,C}
) where {P,SJ,SM,C}
    numelectric = BEAST.numfunctions(currents.electricspace)
    return SurfaceCurrentDensity{P,Electric,SJ,C}(
        currents.electricspace, currents.excitations[1:numelectric], currents.wavenumber
    )
end

"""
    magneticcurrents(currents::ElectricMagneticCurrentDensity) -> SurfaceCurrentDensity

Return the magnetic surface current density of `currents` (normalized to ``Z_0`` as in every `SurfaceCurrentDensity`).
"""
function magneticcurrents(
    currents::ElectricMagneticCurrentDensity{P,SJ,SM,C}
) where {P,SJ,SM,C}
    numelectric = BEAST.numfunctions(currents.electricspace)
    return SurfaceCurrentDensity{P,Magnetic,SM,C}(
        currents.magneticspace,
        currents.excitations[(numelectric + 1):end],
        currents.wavenumber,
    )
end

function equivalentorder(
    currents::ElectricMagneticCurrentDensity{P}; ϵ=1e-7
) where {P<:PropagationType}
    return definemodeorder(P, currents, ϵ)
end
function _rmax(currents::ElectricMagneticCurrentDensity)
    return max(_rmax(electriccurrents(currents)), _rmax(magneticcurrents(currents)))
end
function _rmin(currents::ElectricMagneticCurrentDensity)
    return min(_rmin(electriccurrents(currents)), _rmin(magneticcurrents(currents)))
end

function farfield(
    currents::ElectricMagneticCurrentDensity{Radiated}, θϕ::Tuple{<:Number,<:Number}
)
    return farfield(electriccurrents(currents), θϕ) .+
           farfield(magneticcurrents(currents), θϕ)
end
function farfield(currents::ElectricMagneticCurrentDensity{Radiated}, θ, ϕ)
    return farfield(currents, (θ, ϕ))
end
function efield!(storage, currents::ElectricMagneticCurrentDensity{Radiated}, R; reset=true)
    efield!(storage, electriccurrents(currents), R; reset=reset)
    return efield!(storage, magneticcurrents(currents), R; reset=false)
end
function hfield!(storage, currents::ElectricMagneticCurrentDensity{Radiated}, R; reset=true)
    hfield!(storage, electriccurrents(currents), R; reset=reset)
    return hfield!(storage, magneticcurrents(currents), R; reset=false)
end
