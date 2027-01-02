abstract type AbstractTransfer end
# TODO: InterpolatedTransfer

struct OnTheFlyTransfer{S,T} <: AbstractTransfer where {S<:SphereSamplingStrategy,T<:Real}
    R::SVector{3,T}
    k0::T
    L::Integer
    sampling::S
end
struct PlannedTransfer{S,C,T} <:
       AbstractTransfer where {S<:SphereSamplingStrategy,C<:Complex,T<:Real}
    R::SVector{3,T}
    k0::T
    L::Integer
    sampling::S
    transfermatrix::Matrix{C}
end

function gettransfervector(transfer::AbstractTransfer)
    return transfer.R
end
function getwavenumber(transfer::AbstractTransfer)
    return transfer.k0
end
function equivalentorder(transfer::AbstractTransfer)
    return transfer.L
end
function getsampling(transfer::AbstractTransfer)
    return transfer.sampling
end
# function _initialize_plannedtransfer(Rin::AbstractVector, k0::T, L::Integer) where{T<:Real}
#     R=SVector{3,T}(Rin)
#     d = cdist(R)
#     kd = (k0 * d)
#     h2 = collectsphericalHankel2(L + 1, kd)

#     w, θvec, ϕvec = samplingrule(L)
#     transfermatrix=Array{Complex{T}}(undef, length(θvec), length(ϕvec))
#     for k in eachindex(ϕvec)
#         sinp, cosp = sin(ϕvec[k]), cos(ϕvec[k])
#         for kk in eachindex(θvec)
#             sint, cost = sin(θvec[kk]), cos(θvec[kk])
#             er = [sint .* cosp; sint .* sinp; cost]
#             fac = Complex{T}(0.0)
#             Pℓ = collectPl(L, er ⋅ real(R) / norm(real(R)))
#             for ℓ in 0:(L)
#                 fac += _imaginarypowerofℓ(ℓ) .* (2 .* ℓ .+ 1) .* h2[ℓ .+ 1] .* Pℓ[ℓ .+ 1]
#             end
#             transfermatrix[kk, k] = fac .* w[kk] * π / (2 * L + 2) / Z₀ 
#         end
#     end
#     return PlannedTransfer{L, Complex{T}}(transfermatrix)
# end
function _initialize_transfermatrix(
    R::AbstractVector, k0::T, sampling::S, L::Integer; multiplyweights::Bool=false
) where {T<:Real,S<:SphereSamplingStrategy}
    C = Complex{T}
    h2 = collectsphericalHankel2(L + 1, k0 * cdist(R))
    # factors of the Legendre polynomials, which are equal for all directions
    factors = [C(0.5 / Z₀ * _imaginarypowerofℓ(ℓ) * (2 * ℓ + 1) * h2[ℓ + 1]) for ℓ in 0:L]

    θweights::Vector{Float64}, ϕweights::Vector{Float64}, θs::Vector{Float64}, ϕs::Vector{Float64} = weightsandsamples(
        sampling
    )
    st, ct = sin.(θs), cos.(θs)
    Rhat = real.(R) / norm(real.(R))

    transfermatrix = zeros(C, length(θs), length(ϕs))
    cosγ, Pℓ, Pℓnext = (zeros(T, length(θs)) for _ in 1:3)
    for (k, ϕ) in enumerate(ϕs)
        sinp, cosp = sincos(ϕ)
        cosγ .= st .* (cosp * Rhat[1] + sinp * Rhat[2]) .+ ct .* Rhat[3]
        column = view(transfermatrix, :, k)
        # recurrence of the Legendre polynomials for all θ of the column at once
        fill!(Pℓ, 0)
        fill!(Pℓnext, 1)
        for ℓ in 0:L
            Pℓ, Pℓnext = Pℓnext, Pℓ # Pℓnext contains Pℓ₋₁ now
            column .+= factors[ℓ + 1] .* Pℓ
            Pℓnext .= (T(2 * ℓ + 1) .* cosγ .* Pℓ .- T(ℓ) .* Pℓnext) ./ T(ℓ + 1)
        end
        multiplyweights && (column .*= θweights .* ϕweights[k])
    end
    return transfermatrix
end

function _initialize_plannedtransfer(
    Rin::AbstractVector, k0::T, sampling::S, L::Integer; multiplyweights::Bool=false
) where {T<:Real,S<:SphereSamplingStrategy}
    transfermatrix = _initialize_transfermatrix(
        Rin, k0, sampling, L; multiplyweights=multiplyweights
    )

    return PlannedTransfer{S,Complex{T},T}(Rin, k0, L, sampling, transfermatrix)
end

function transfer(
    pattern::PlaneWaveExpansion{Radiated,Y,C}, tr::OnTheFlyTransfer{T}
) where {T,Y,C}
    # L=transfer.L
    # pattern.L != L && ErrorException("FarFieldPattern and PlannedTransfer must have the same order L !")
    L = tr.L

    a, b = size(_eθ(pattern))

    patternout = PlaneWaveExpansion(
        Incident(),
        pattern.samplingstrategy,
        Matrix(_eθ(pattern)),
        Matrix(_eϕ(pattern)),
        getwavenumber(pattern),
    )

    # println(_eθ(patternout))

    R = tr.R
    d = cdist(R)
    kd = (tr.k0 * d)

    h2 = collectsphericalHankel2(L + 1, kd)

    θvec, ϕvec = samples(pattern.samplingstrategy)

    for k in eachindex(ϕvec)
        sinp, cosp = sincos(ϕvec[k])
        for kk in eachindex(θvec)
            sint, cost = sincos(θvec[kk])
            er = [sint * cosp; sint * sinp; cost]
            fac = C(0)
            Pℓ = collectPl(tr.L, er ⋅ real(R) / norm(real(R)))
            for ℓ in 0:L
                fac += _imaginarypowerofℓ(ℓ) .* (2 .* ℓ .+ 1) .* h2[ℓ .+ 1] .* Pℓ[ℓ .+ 1]
            end
            fac = C(0, -0.25) * fac / pi * getwavenumber(pattern)
            _eθ(patternout)[kk, k] = _eθ(pattern)[kk, k] * fac
            _eϕ(patternout)[kk, k] = _eϕ(pattern)[kk, k] * fac
        end
    end
    return patternout
end

function _imaginarypowerofℓ(ℓ::I) where {I<:Integer}
    ℓmod4 = mod(ℓ, 4)
    if ℓmod4 == 0
        return Complex{float(I)}(1, 0)
    elseif ℓmod4 == 1
        return Complex{float(I)}(0, -1)
    elseif ℓmod4 == 2
        return Complex{float(I)}(-1, 0)
    elseif ℓmod4 == 3
        return Complex{float(I)}(0, 1)
    else
        return Complex{float(I)}(0, 0)
    end
end

function transfer(
    pattern::PlaneWaveExpansion{Radiated}, R::AbstractVector{T}
) where {T<:Real}
    L = equivalentorder(pattern)
    tr = OnTheFlyTransfer{typeof(pattern.samplingstrategy),T}(
        SVector{3,T}(R), getwavenumber(pattern), L, pattern.samplingstrategy
    )
    return transfer(pattern, tr)
end

function transfer(
    pattern::PlaneWaveExpansion{Radiated,Y,C}, tr::PlannedTransfer{C}
) where {Y,C}
    return PlaneWaveExpansion{Incident,Y,C}(
        pattern.samplingstrategy,
        _eθ(pattern) .* tr.transfermatrix,
        _eϕ(pattern) .* tr.transfermatrix,
        getwavenumber(pattern),
    )
end

function transfer!(
    incidentfield::P, farfield::F, tr::PlannedTransfer{C}; reset::Bool=true
) where {C,F<:PlaneWaveExpansion{Radiated},P<:PlaneWaveExpansion{Incident}}
    _muladd_or_mulreset!(_eθ(incidentfield), _eθ(farfield), tr.transfermatrix; reset=reset)
    _muladd_or_mulreset!(_eϕ(incidentfield), _eϕ(farfield), tr.transfermatrix; reset=reset)
    return incidentfield
end
# function translate!(incidentfield::P, farfield::F, transfer::OnTheFlyTransfer{L,C}; reset::Bool=true) where{L, C, F<:FarfieldPattern, P<:PlaneWaveSpectrum}  
#     transferplan= PlannedTransfer(transfer.R, transfer.k0, transfer.L)
#     return translate!(incidentfield, farfield, transferplan, reset=reset)
# end
function transfer!(
    incidentfield::PlaneWaveExpansion{Incident},
    farfield::PlaneWaveExpansion{Radiated},
    R::AbstractVector{T};
    reset::Bool=true,
) where {T<:Real}
    transfer = OnTheFlyTransfer{pattern.L,T}(SVector{3,T}(R), getwavenumber(farfield))
    return transfer!(incidentfield, farfield, transfer; reset=reset)
end

function _adjoint_transfer!(
    incidentfield::P, farfield::F, tr::PlannedTransfer{C}; reset::Bool=true
) where {C,F<:PlaneWaveExpansion{Radiated},P<:PlaneWaveExpansion{Incident}}
    conj!(tr.transfermatrix)

    _muladd_or_mulreset!(_eθ(farfield), _eθ(incidentfield), tr.transfermatrix; reset=reset)
    _muladd_or_mulreset!(_eϕ(farfield), _eϕ(incidentfield), tr.transfermatrix; reset=reset)

    conj!(tr.transfermatrix)
    return farfield
end

function _transpose_transfer!(
    incidentfield::P, farfield::F, tr::PlannedTransfer{C}; reset::Bool=true
) where {C,F<:PlaneWaveExpansion{Radiated},P<:PlaneWaveExpansion{Incident}}
    _muladd_or_mulreset!(_eθ(farfield), _eθ(incidentfield), tr.transfermatrix; reset=reset)
    _muladd_or_mulreset!(_eϕ(farfield), _eϕ(incidentfield), tr.transfermatrix; reset=reset)
    return incidentfield
end

"""
    collectPl(Lmax,x)

Return Legendre polynomials up to Lmax
"""
function collectPl(Lmax::I, x::T) where {I<:Integer,T<:Number}
    Pℓ = zeros(T, Lmax + 1)
    Pℓ[1] = one(T)
    if Lmax > 0
        Pℓ[2] = x
    end

    # use two-term recurrence relation for Pℓ in direction of increasing ℓ
    for ℓ in 2:Lmax
        Pℓ[ℓ + 1] = ((2 * ℓ - 1) * x * Pℓ[ℓ] - (ℓ - 1) * Pℓ[ℓ - 1]) / ℓ
    end

    return Pℓ
end

function collectsphericalHankel2(Lmax::Integer, kA::N) where {N<:Number}
    zℓ = zeros(complex(N), maximum((Lmax + 1, 2)))
    expfac = cis(-kA)
    zℓ[1] = 1im * expfac / kA

    if Lmax > 0
        zℓ[2] = (1im - kA) * expfac / (kA^2)
        for ℓ in 2:Lmax
            zℓ[ℓ + 1] = (2 * ℓ - 1) / kA * zℓ[ℓ] - zℓ[ℓ - 1]
        end
    end

    return zℓ
end
