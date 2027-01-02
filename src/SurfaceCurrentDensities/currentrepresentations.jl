
"""
    SurfaceCurrentDensity{P <: PropagationType, E <: ElmagType, S <: BEAST.Space{<: Real} , C}  <: AntennaFieldRepresentation{P, C}

Representation of an electromagnetic field via equivalent surface currents.

Behaves like an `AbstractVector{C}` with extra context.
The type parameter `E` defines if electric or magnetic surface current density.

The coefficients of magnetic currents belong to the normalized current density ``\\bm{M} / Z_0``, i.e.,
electric and magnetic currents with equal coefficients radiate fields of the same order of magnitude.
"""
struct SurfaceCurrentDensity{P<:PropagationType,E<:ElmagType,S<:BEAST.Space{<:Real},C} <:
       AntennaFieldRepresentation{P,C}
    functionspace::S
    excitations::Vector{C}
    wavenumber::Number
end

function asvector(s::SurfaceCurrentDensity)
    return s.excitations
end
function Base.similar(s::SurfaceCurrentDensity{P,E,S,C}) where {P,E,S,C}
    return SurfaceCurrentDensity{P,E,S,C}(
        deepcopy(s.functionspace), similar(s.excitations), s.wavenumber
    )
end
function Base.copy(s::SurfaceCurrentDensity{P,E,S,C}) where {P,E,S,C}
    return SurfaceCurrentDensity{P,E,S,C}(
        deepcopy(s.functionspace), Base.copy(s.excitations), s.wavenumber
    )
end
function getwavenumber(currents::SurfaceCurrentDensity)
    return currents.wavenumber
end
function setwavenumber!(
    currents::SurfaceCurrentDensity{P,E,S,C}, val::Number
) where {P,E,S,C}
    return SurfaceCurrentDensity{P,E,S,C}(currents.functionspace, currents.excitations, val)
end
function Base.getindex(currents::SurfaceCurrentDensity, i)
    return getindex(currents.excitations, i)
end
function Base.setindex!(currents::SurfaceCurrentDensity, i, v)
    return setindex!(currents.excitations, i, v)
end
function Base.size(currents::SurfaceCurrentDensity)
    return size(currents.excitations)
end

function numfunctions(currentdensity::SurfaceCurrentDensity)
    return BEAST.numfunctions(functionspace(currentdensity))
end

function equivalentorder(currents::SurfaceCurrentDensity{P,E,B,C}; ϵ=1e-7) where {P,E,B,C}
    L = definemodeorder(P, currents, ϵ)
    return L
end

#### Field evaluations
function farfield(
    currents::SurfaceCurrentDensity{Radiated,E,B,C}, θϕ::Tuple{T,T}
) where {E<:ElmagType,B<:BEAST.Space{<:Real},C,T}
    k₀ = getwavenumber(currents)
    θ, ϕ = θϕ

    sinθ, cosθ = sincos(θ)
    sinϕ, cosϕ = sincos(ϕ)

    pts = [point(cosϕ * sinθ, sinϕ * sinθ, cosθ)]
    ffd = potential(
        MWFarField3D(; wavenumber=k₀), pts, currents.excitations, currents.functionspace
    )[1]
    Eθ = convert.(Complex{T}, udot([cosθ * cosϕ, cosθ * sinϕ, -sinθ], ffd))
    Eϕ = convert.(Complex{T}, udot([-sinϕ, cosϕ, zero(eltype(θ))], ffd))

    return _weightedfarfieldpolarization(E(), Eθ, Eϕ, k₀)
end
function farfield(
    currents::SurfaceCurrentDensity{Radiated,E,B,C}, θ, ϕ
) where {E<:ElmagType,B<:BEAST.Space{<:Real},C}
    return farfield(currents, (θ, ϕ))
end

function _weightedfarfieldpolarization(::Electric, Eθ, Eϕ, k₀)
    factor = complex(0.0, -k₀) * Z₀ / (4π)
    return factor * Eθ, factor * Eϕ
end
function _weightedfarfieldpolarization(::Magnetic, Eθ, Eϕ, k₀)
    # the coefficients belong to M / Z₀
    factor = complex(0.0, -k₀) * Z₀ / (4π)
    return factor * Eϕ, -factor * Eθ
end

const _CURRENTFIELD_QUADSTRAT = BEAST.SingleNumQStrat(4)

function efield!(
    storage, currents::SurfaceCurrentDensity{Radiated,Electric}, R; reset::Bool=true
)
    operator = BEAST.MWSingleLayerField3D(; wavenumber=getwavenumber(currents))
    return _addcurrentfield!(storage, operator, currents, Z₀, R; reset=reset)
end
function efield!(
    storage, currents::SurfaceCurrentDensity{Radiated,Magnetic}, R; reset::Bool=true
)
    operator = BEAST.MWDoubleLayerField3D(; wavenumber=getwavenumber(currents))
    return _addcurrentfield!(storage, operator, currents, -Z₀, R; reset=reset)
end
function hfield!(
    storage, currents::SurfaceCurrentDensity{Radiated,Electric}, R; reset::Bool=true
)
    operator = BEAST.MWDoubleLayerField3D(; wavenumber=getwavenumber(currents))
    return _addcurrentfield!(storage, operator, currents, 1, R; reset=reset)
end
function hfield!(
    storage, currents::SurfaceCurrentDensity{Radiated,Magnetic}, R; reset::Bool=true
)
    operator = BEAST.MWSingleLayerField3D(; wavenumber=getwavenumber(currents))
    return _addcurrentfield!(storage, operator, currents, 1, R; reset=reset)
end
function _addcurrentfield!(storage, operator, currents, factor, R; reset::Bool=true)
    field = potential(
        operator,
        [point(R[1], R[2], R[3])],
        currents.excitations,
        currents.functionspace;
        quadstrat=_CURRENTFIELD_QUADSTRAT,
    )[1]
    if reset
        storage .= factor .* field
    else
        storage .+= factor .* field
    end
    return storage
end

#### Transformations
# function rotate(currents::SurfaceCurrentDensity, χ::Number, θ::Number, ϕ::Number)
#     newcurrents = deepcopy(currents)
#     if abs(χ) > 1e-16
#         CompScienceMeshes.rotate!(newcurrents.functionspace.geo, [0.0, 0.0, χ])
#     end
#     if abs(θ) > 1e-16
#         CompScienceMeshes.rotate!(newcurrents.functionspace.geo, [0.0, θ, 0.0])
#     end
#     if abs(ϕ) > 1e-16
#         CompScienceMeshes.rotate!(newcurrents.functionspace.geo, [0.0, 0.0, ϕ])
#     end
#     return newcurrents
# end
function rotate!(
    rotated_currents::SurfaceCurrentDensity,
    currents::SurfaceCurrentDensity,
    χ::Number,
    θ::Number,
    ϕ::Number,
)
    R = SMatrix{3,3}(rot_mat_zyz(χ, θ, ϕ))
    return _move!(point -> R * point, rotated_currents, currents)
end

# function spatialshift(currents::SurfaceCurrentDensity, R)
#     newcurrents = deepcopy(currents)
#     CompScienceMeshes.translate!(newcurrents.functionspace.geo, -R)
#     return newcurrents
# end
function spatialshift!(
    shifted_currents::SurfaceCurrentDensity, currents::SurfaceCurrentDensity, R
)
    shift = SVector{3}(R)
    return _move!(point -> point + shift, shifted_currents, currents)
end

# The reference points of the basis functions must move together with the mesh, because the MLFMM
# assigns the basis functions to its boxes by these points.
function _move!(movement, moved_currents::SurfaceCurrentDensity, currents)
    moved, original = moved_currents.functionspace, currents.functionspace
    _movevertices!(movement, BEAST.geometry(moved), BEAST.geometry(original))
    BEAST.positions(moved) .= movement.(BEAST.positions(original))
    moved_currents.excitations .= currents.excitations
    return moved_currents
end
function _movevertices!(movement, moved, original)
    CompScienceMeshes.vertices(moved) .= movement.(CompScienceMeshes.vertices(original))
    return moved
end
function _movevertices!(
    movement,
    moved::CompScienceMeshes.BarycentricRefinement,
    original::CompScienceMeshes.BarycentricRefinement,
)
    _movevertices!(movement, moved.mesh, original.mesh)
    _movevertices!(movement, moved.parent, original.parent)
    return moved
end
function _rmax(currents::SurfaceCurrentDensity)
    rmax = 0.0
    for pos in currents.functionspace.geo.vertices
        if norm(pos) > rmax
            rmax = norm(pos)
        end
    end
    return rmax
end

function _rmin(currents::SurfaceCurrentDensity)
    rmin = Inf
    for pos in currents.functionspace.geo.vertices
        if norm(pos) < rmin
            rmin = norm(pos)
        end
    end
    return rmin
end

include("beastglue.jl")
include("electricmagneticcurrents.jl")
include("currentconditions.jl")
