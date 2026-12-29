"""
    CurrentTesting

Supertype of the testing schemes for the Love-current condition.

Subtypes are [`RWGTesting`](@ref) and [`BCTesting`](@ref).
"""
abstract type CurrentTesting end

"""
    RWGTesting <: CurrentTesting

Test the tangential fields on the Huygens surface with Rao-Wilton-Glisson functions.
"""
struct RWGTesting <: CurrentTesting end

"""
    BCTesting <: CurrentTesting

Test the tangential fields on the Huygens surface with Buffa-Christiansen functions.
"""
struct BCTesting <: CurrentTesting end

function _testingspace(::RWGTesting, currents::ElectricMagneticCurrentDensity)
    return currents.electricspace
end
function _testingspace(::BCTesting, currents::ElectricMagneticCurrentDensity)
    return BEAST.buffachristiansen(BEAST.geometry(currents.electricspace))
end

"""
    _isrwgspace(space::BEAST.Space) -> Bool

Return `true` if `space` consists of RWG functions. In `BEAST`, BC functions have the same type, but each of them
extends over more than two triangles of the refined mesh.
"""
function _isrwgspace(space::BEAST.Space)
    return space isa BEAST.RTBasis && all(shapes -> length(shapes) == 2, space.fns)
end

"""
    _checkhuygenssurface(space::BEAST.Space)

Throw an `ArgumentError` if `space` does not consist of RWG functions on a closed surface with outward normal vectors.
"""
function _checkhuygenssurface(space::BEAST.Space)
    _isrwgspace(space) ||
        throw(ArgumentError("the electric currents must be expanded in RWG functions"))
    mesh = BEAST.geometry(space)
    numcells = CompScienceMeshes.numcells
    numcells(CompScienceMeshes.boundary(mesh)) == 0 ||
        throw(ArgumentError("the Huygens surface must be closed"))
    signedvolume = sum(mesh) do cell
        center = CompScienceMeshes.center(CompScienceMeshes.chart(mesh, cell))
        return udot(CompScienceMeshes.cartesian(center), CompScienceMeshes.normal(center)) *
               CompScienceMeshes.volume(CompScienceMeshes.chart(mesh, cell))
    end
    signedvolume > 0 ||
        throw(ArgumentError("the normal vectors of the Huygens surface must point outward"))
    return nothing
end
function _checklovecurrents(currents::ElectricMagneticCurrentDensity)
    _checkhuygenssurface(currents.electricspace)
    samespace =
        _isrwgspace(currents.magneticspace) &&
        currents.magneticspace.fns == currents.electricspace.fns
    samespace || throw(
        ArgumentError("electric and magnetic currents must use the same RWG functions")
    )
    return nothing
end

"""
    _interiorfieldmatrix(testspace, currents::ElectricMagneticCurrentDensity)

Return the matrix which tests the tangential fields directly inside of the Huygens surface with `testspace`.

The upper half of the rows belongs to ``\\bm{H}`` and the lower half to ``\\bm{E} / Z_0``.
"""
function _interiorfieldmatrix(
    testspace, currents::ElectricMagneticCurrentDensity{P,SJ,SM,C}
) where {P,SJ,SM,C}
    space = currents.electricspace
    k0 = getwavenumber(currents)
    T = Matrix{C}(BEAST.assemble(Maxwell3D.singlelayer(; wavenumber=k0), testspace, space))
    K = Matrix{C}(BEAST.assemble(Maxwell3D.doublelayer(; wavenumber=k0), testspace, space))
    K .+= Matrix{C}(BEAST.assemble(BEAST.NCross(), testspace, space)) ./ 2
    return [K T; T -K]
end

"""
    DenseCurrentMap{C} <: OperationMap{C}

Supertype of linear maps on current coefficients which store a dense matrix in the field `matrix`.
"""
abstract type DenseCurrentMap{C} <: OperationMap{C} end
Base.size(A::DenseCurrentMap) = size(A.matrix)
function LinearMaps._unsafe_mul!(y, A::DenseCurrentMap, x::AbstractVector)
    return mul!(y, A.matrix, x)
end
function LinearMaps._unsafe_mul!(
    y, A::LinearMaps.AdjointMap{<:Any,<:DenseCurrentMap}, x::AbstractVector
)
    return mul!(y, adjoint(A.lmap.matrix), x)
end
function LinearMaps._unsafe_mul!(
    y, A::LinearMaps.TransposeMap{<:Any,<:DenseCurrentMap}, x::AbstractVector
)
    return mul!(y, transpose(A.lmap.matrix), x)
end

"""
    LoveConstraintMap{C} <: OperationMap{C}

Linear map from the coefficients of an [`ElectricMagneticCurrentDensity`](@ref) to the tested tangential
fields directly inside of the Huygens surface. The result is (almost) zero for Love currents.

See also: [`addconstraint`](@ref)
"""
struct LoveConstraintMap{C} <: DenseCurrentMap{C}
    matrix::Matrix{C}
end

"""
    LoveConstraintMap(currents::ElectricMagneticCurrentDensity; testing=RWGTesting())

Return the zero-field side constraint for Love currents. The testing functions are chosen by `testing`
([`RWGTesting`](@ref) or [`BCTesting`](@ref)).

Both current densities must be expanded in the same RWG functions on a closed surface with outward
normal vectors. The matrix is dense, i.e., the memory demand grows quadratically with the number of coefficients.
"""
function LoveConstraintMap(
    currents::ElectricMagneticCurrentDensity; testing::CurrentTesting=RWGTesting()
)
    _checklovecurrents(currents)
    return LoveConstraintMap(
        _interiorfieldmatrix(_testingspace(testing, currents), currents)
    )
end

"""
    CalderonProjectorMap{C} <: OperationMap{C}

Linear map from the coefficients of an [`ElectricMagneticCurrentDensity`](@ref) to the coefficients of the Love currents
which radiate the same fields outside of the Huygens surface.
"""
struct CalderonProjectorMap{C} <: DenseCurrentMap{C}
    matrix::Matrix{C}
end

"""
    CalderonProjectorMap(currents::ElectricMagneticCurrentDensity; testing=BCTesting())

Return the Calderón projector for Love currents. The testing functions are chosen by `testing`:
- [`BCTesting`](@ref): The mixed Gram matrix between BC and RWG functions maps the tested fields back to RWG coefficients.
- [`RWGTesting`](@ref): The fields are mapped to RWG coefficients by the RWG Gram matrix and rotated in a weak sense. No refined mesh is needed, but the remaining field inside of the Huygens surface is stronger.

The same requirements as for a [`LoveConstraintMap`](@ref) apply.
"""
function CalderonProjectorMap(
    currents::ElectricMagneticCurrentDensity; testing::CurrentTesting=BCTesting()
)
    _checklovecurrents(currents)
    return CalderonProjectorMap(_calderonprojector(testing, currents))
end

# The Love currents are obtained by subtracting the currents J = n × H, M = E × n of the interior fields.
function _calderonprojector(
    testing::BCTesting, currents::ElectricMagneticCurrentDensity{P,SJ,SM,C}
) where {P,SJ,SM,C}
    testspace = _testingspace(testing, currents)
    space = currents.electricspace
    n = BEAST.numfunctions(space)
    fields = _interiorfieldmatrix(testspace, currents)
    gram = lu(Matrix{C}(BEAST.assemble(BEAST.NCross(), testspace, space)))
    projector = Matrix{C}(I, 2n, 2n)
    projector[1:n, :] .-= gram \ fields[1:n, :]
    projector[(n + 1):end, :] .+= gram \ fields[(n + 1):end, :]
    return projector
end
function _calderonprojector(
    ::RWGTesting, currents::ElectricMagneticCurrentDensity{P,SJ,SM,C}
) where {P,SJ,SM,C}
    space = currents.electricspace
    n = BEAST.numfunctions(space)
    k0 = getwavenumber(currents)
    gram = cholesky(
        Hermitian(Matrix{real(C)}(BEAST.assemble(BEAST.Identity(), space, space)))
    )
    rotation = gram \ Matrix{real(C)}(BEAST.assemble(BEAST.NCross(), space, space))
    # rotated principal values of the fields, the jump terms are included exactly
    T = Matrix{C}(BEAST.assemble(Maxwell3D.singlelayer(; wavenumber=k0), space, space))
    K = Matrix{C}(BEAST.assemble(Maxwell3D.doublelayer(; wavenumber=k0), space, space))
    T = rotation * (gram \ T)
    K = rotation * (gram \ K)
    return [(I / 2 + K) T; -T (I / 2 + K)]
end

"""
    HuygensSourceMap{C} <: OperationMap{C}

Linear map from the coefficients `j` of an electric surface current density to the coefficients `[j; v]` of an
[`ElectricMagneticCurrentDensity`](@ref) which consists of Huygens sources, i.e., combined sources with
``\\bm{M} = \\frac{1-χ}{χ} Z_0 \\, \\bm{n} \\times \\bm{J}`` in a weak sense.
"""
struct HuygensSourceMap{C,F} <: OperationMap{C}
    gram::F
    rotation::SparseMatrixCSC{C,Int}
end

"""
    HuygensSourceMap(currents::ElectricMagneticCurrentDensity; χ=1/2)

Return the weak-form combined-source condition. `χ = 1/2` yields Huygens sources, `χ = 1` purely electric currents.

The magnetic currents are expanded in `currents.magneticspace`:
- RWG functions: The condition is tested with RWG functions.
- BC functions: The condition is tested with rotated RWG functions.

# Examples
```julia
currents = ElectricMagneticCurrentDensity(Radiated(), raviartthomas(mesh), k0; magneticspace=buffachristiansen(mesh))
A = AntennaFieldRepresentations.MLFMMTransmitMap(currents, fieldsampling, k0) * HuygensSourceMap(currents)
```
"""
function HuygensSourceMap(
    currents::ElectricMagneticCurrentDensity{P,SJ,SM,C}; χ::Real=1 / 2
) where {P,SJ,SM,C}
    0 < χ <= 1 || throw(ArgumentError("χ must be in the interval (0, 1]"))
    space = currents.electricspace
    _checkhuygenssurface(space)
    gram, rotation = _rotationmatrices(space, currents.magneticspace, C)
    gram = lu(gram)
    return HuygensSourceMap{C,typeof(gram)}(gram, ((1 - χ) / χ) .* rotation)
end
function _sparseassemble(operator, testspace, space, ::Type{C}) where {C}
    return SparseMatrixCSC{C,Int}(sparse(BEAST.assemble(operator, testspace, space)))
end
function _rotationmatrices(electricspace, magneticspace, ::Type{C}) where {C}
    if _isrwgspace(magneticspace)
        # ⟨β, M⟩ = ⟨β, n × J⟩
        gram = _sparseassemble(BEAST.Identity(), magneticspace, magneticspace, C)
        rotation = _sparseassemble(BEAST.NCross(), magneticspace, electricspace, C)
    else
        # ⟨n × β, M⟩ = -⟨β, n × M⟩ and ⟨n × β, n × J⟩ = ⟨β, J⟩
        gram = -_sparseassemble(BEAST.NCross(), electricspace, magneticspace, C)
        rotation = _sparseassemble(BEAST.Identity(), electricspace, electricspace, C)
    end
    size(gram, 1) == size(gram, 2) || throw(
        ArgumentError(
            "electric and magnetic currents must have the same number of functions"
        ),
    )
    return gram, rotation
end

function Base.size(A::HuygensSourceMap)
    n = size(A.rotation, 2)
    return size(A.rotation, 1) + n, n
end
function LinearMaps._unsafe_mul!(y, A::HuygensSourceMap, x::AbstractVector)
    n = size(A, 2)
    y[1:n] .= x
    y[(n + 1):end] .= A.gram \ (A.rotation * x)
    return y
end
function LinearMaps._unsafe_mul!(
    y, A_ad::LinearMaps.AdjointMap{<:Any,<:HuygensSourceMap}, x::AbstractVector
)
    A = A_ad.lmap
    n = size(A, 2)
    y .= view(x, 1:n) .+ adjoint(A.rotation) * (adjoint(A.gram) \ x[(n + 1):end])
    return y
end
function LinearMaps._unsafe_mul!(
    y, A_tr::LinearMaps.TransposeMap{<:Any,<:HuygensSourceMap}, x::AbstractVector
)
    A = A_tr.lmap
    n = size(A, 2)
    y .= view(x, 1:n) .+ transpose(A.rotation) * (transpose(A.gram) \ x[(n + 1):end])
    return y
end

"""
    addconstraint(A, L; relativeweight=1e-4) -> LinearMap

Return the stacked map `[A; √ξ * L]` of a forward operator `A` and a side constraint `L`, e.g., a [`LoveConstraintMap`](@ref).

The weight is ``ξ`` = `relativeweight` ``⋅ σ_{A}^2 / σ_{L}^2`` with estimates of the largest singular values ``σ``.
For a relative measurement error `ϵ`, a `relativeweight` of about `10ϵ^2` to `1000ϵ^2` is a suitable choice. A stronger
weight increases the influence of the discretization error of the constraint and deteriorates the radiated fields.

The right-hand side must be extended by zeros, i.e., `[b; zeros(size(L, 1))]`.
"""
function addconstraint(A, L; relativeweight::Real=1e-4)
    size(A, 2) == size(L, 2) || throw(
        DimensionMismatch("A has $(size(A, 2)) columns, but L has $(size(L, 2)) columns"),
    )
    relativeweight > 0 || throw(ArgumentError("relativeweight must be positive"))
    scale = sqrt(relativeweight) * _largestsingularvalue(A) / _largestsingularvalue(L)
    return [LinearMaps.LinearMap(A); scale * LinearMaps.LinearMap(L)]
end

"""
    _largestsingularvalue(A; iterations=10)

Estimate the largest singular value of `A` by power iterations with a deterministic start vector.
"""
function _largestsingularvalue(A; iterations::Integer=10)
    x = [cis(2π * mod(0.6180339887498949 * k^2, 1)) for k in 1:size(A, 2)]
    σ² = 0.0
    for _ in 1:iterations
        x ./= norm(x)
        x = adjoint(A) * (A * x)
        σ² = norm(x)
    end
    return sqrt(σ²)
end
