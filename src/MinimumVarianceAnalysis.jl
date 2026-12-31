module MinimumVarianceAnalysis

using LinearAlgebra
import LinearAlgebra: issuccess
using StaticArrays
using TimeseriesUtilities: resolve_dim, unwrap, rebuild
export mva, mva_eigen, issuccess

struct MVAResult{V, M, B, N}
    values::V
    vectors::M
    mean::B
    n::Int
    field::Symbol
    noise::N
    noise_n::Int
end

MVAResult(values, vectors, mean, n, field) = MVAResult(values, vectors, mean, n, field, nothing, 0)

_check3(F::MVAResult) = length(F.values) == 3 || throw(ArgumentError("defined for 3 components, got $(length(F.values))"))

function Base.show(io::IO, mime::MIME"text/plain", F::MVAResult)
    println(io, "MVAResult (field = :", F.field, ", n = ", F.n, ")")
    println(io, "values:")
    show(io, mime, F.values)
    println(io, "\nvectors:")
    return show(io, mime, F.vectors)
end

@views normal(F::MVAResult) = F.field == :E ? F.vectors[:, 1] : F.vectors[:, end]

is_right_handed(F::MVAResult) = det(F.vectors) > 0

"""
    mva(V, F=V; dim=nothing, kwargs...)
    mva(V, F::MVAResult; dim=nothing)

Transform time series `V` into the variance frame (LMN) of reference field `F`, or of an [`mva_eigen`](@ref) result `F`.
"""
mva(V, F = V; dim = nothing, kwargs...) = mva(V, mva_eigen(F; dim, kwargs...); dim)

function mva(V, F::MVAResult; dim = nothing)
    d = resolve_dim(V, dim)
    data = unwrap(V)
    out = d == 1 ? data * F.vectors : F.vectors' * data
    # components now lie along the eigenvectors, so the input's component labels no longer apply
    c = 3 - d
    return rebuild(V, out, Base.setindex((Val(1), Val(2)), nothing => nothing, c))
end

# Static path for the 3-component case only
function _mva_eigen(B, field, background)
    return size(B, 2) == 3 ? _mva_eigen(B, Val(3), field, background) : _mva_eigen(B, nothing, field, background)
end

function _mva_eigen(B, N, field, background)
    B̄, M = _moments(B, N)
    C, nbg = _pooled_cov(background, N)
    λ, V = eigen(isnothing(C) ? M : Symmetric(M - C))
    order = sortperm(λ; rev = true)
    vectors = V[:, order]
    noise = isnothing(C) ? nothing : vectors' * C * vectors
    return MVAResult(λ[order], vectors, B̄, size(B, 1), field, noise, nbg)
end

_pooled_cov(::Nothing, N) = nothing, 0
function _pooled_cov(bgs, N)
    n = sum(b -> size(b, 1), bgs)
    return sum(b -> size(b, 1) * parent(_moments(b, N)[2]), bgs) / n, n
end

_samples(B, dim) = (data = unwrap(B); resolve_dim(B, dim) == 1 ? data : transpose(data))

_intervals(b::Union{Tuple, AbstractVector{<:AbstractArray}}) = b
_intervals(b) = (b,)

function _moments(B, v::Val{N}) where {N}
    n = size(B, 1)
    B̄ = SVector{N}(sum(Bc) / n for Bc in eachcol(B))
    # Center before the products: the raw-moment form ⟨BBᵀ⟩ - B̄B̄ᵀ cancels catastrophically when |B̄| ≫ δB.
    M = zero(SMatrix{N, N, eltype(B̄)})
    @inbounds for k in axes(B, 1)
        d = SVector(ntuple(i -> B[k, i], v)) - B̄
        M += d * d'
    end
    return B̄, Symmetric(M / n)
end

function _moments(B, ::Nothing)
    B̄ = vec(sum(B; dims = 1)) / size(B, 1)
    C = B .- B̄'
    return B̄, Symmetric(C' * C / size(B, 1))
end

"""
    mva_eigen(B; dim = nothing, field = :B, background = nothing, check = false) -> F::MVAResult

Perform minimum variance analysis of the magnetic field `B` or maximum variance analysis of the electric field `E` when `field=:E`.

`check=true` warns unless `issuccess(F)`.

## Notes

For a one-dimensional current layer, the tangential electric field components are approximately constant across the boundary, while the normal component exhibits the largest variation. Therefore, the eigenvector corresponding to the **maximum eigenvalue** ``λ_1`` (first column of `F.vectors`) gives an estimate of the boundary normal direction.
"""
function mva_eigen(B; dim = nothing, check = false, field = :B, background = nothing)
    field in (:B, :E) || throw(ArgumentError("field must be :B or :E, got $(repr(field))"))
    X = _samples(B, dim)
    bg = isnothing(background) ? nothing : map(b -> _samples(b, dim), _intervals(background))
    isnothing(bg) || all(b -> size(b, 2) == size(X, 2), bg) ||
        throw(DimensionMismatch("background must have the $(size(X, 2)) components of B"))
    F = _mva_eigen(X, field, bg)
    check && !issuccess(F) && @warn "MVA$(F.field) eigenvalues are poorly separated; the normal is unreliable" F.values
    return F
end

# Unit extensions pass `strip`, which converts a quantity to a plain number in units of `oneunit(first(B))`.
function _quantity_mva_eigen(B, strip, is_electric; field = nothing, background = nothing, kwargs...)
    scale = oneunit(first(B))
    field = @something field (is_electric ? :E : :B)
    bg = isnothing(background) ? nothing : map(b -> strip.(b), _intervals(background))
    F = mva_eigen(strip.(B); field, background = bg, kwargs...)
    noise = isnothing(F.noise) ? nothing : F.noise .* scale^2
    return MVAResult(F.values .* scale^2, F.vectors, F.mean .* scale, F.n, F.field, noise, F.noise_n)
end

# Signal variances along each eigenvector, noise covariance in the eigenbasis, and the inflation of noise×noise
# terms by background's own sampling error.
# Without a background, noise is assumed isotropic with variance λ₃.
function _signal_noise(F::MVAResult)
    λ = F.values
    z = zero(first(λ))
    if isnothing(F.noise)
        λ₃ = max(λ[3], z)
        return max.(λ .- λ₃, z), λ₃ * I, 1
    end
    return max.(λ, z), F.noise, 1 + F.n / F.noise_n
end

# Numerator of (M - 1) * Cov(δφ_{nk}, δφ_{nl}) under signal variances s², eigenbasis noise Σ, and background inflation f.
_angle_cov_num(s², Σ, f, n, k, l = k) =
    s²[n] * Σ[k, l] + (k == l) * s²[k] * Σ[n, n] + f * (Σ[n, n] * Σ[k, l] + Σ[n, k] * Σ[n, l])

"""
    issuccess(F::MVAResult; r0 = 5)

Whether the normal is well determined (requires `r0 > 1`).

Without `background`, equivalent to `λ₂ > r0 * λ₃` for MVAB or `λ₁ > r0 * λ₂` for MVAE.
With `background`, requires both excess-variance separation and perturbative angular stability toward both other eigenvectors; see the Method docs for the exact criteria.
"""
function issuccess(F::MVAResult; r0 = 5)
    _check3(F)
    r0 > 1 || throw(ArgumentError("r0 must be > 1, got $r0"))
    s², Σ, f = _signal_noise(F)
    n, (i, j) = F.field == :E ? (1, (1, 2)) : (3, (2, 3))
    s²[i] - s²[j] > (r0 - 1) * (s²[j] + Σ[j, j]) || return false
    return all(1:3) do k
        k == n && return true
        r0 * (s²[n] - s²[k])^2 > (r0 - 1)^2 * _angle_cov_num(s², Σ, f, n, k)
    end
end

"""
    normal_component_error(F::MVAResult; M = F.n)

Statistical error of the mean field's normal component (`⟨B⟩·x₃` for MVAB, `⟨E⟩·x₁` for MVAE), for `M > 1` effective independent samples.

Accounts for anisotropic `background` noise covariance (including angular cross-covariance) and background sampling error under equal correlation times.
Without `background`, reduces to Sonnerup & Scheible (1998) Eqs. 8.23–8.24; see the Method docs for the formulas.
"""
function normal_component_error(F::MVAResult; M = F.n)
    _check3(F)
    M > 1 || throw(ArgumentError("M must be > 1, got $M"))
    s², Σ, f = _signal_noise(F)
    n = F.field == :E ? 1 : 3
    m = F.vectors' * F.mean
    var = s²[n] + Σ[n, n]
    for k in 1:3, l in 1:3
        (k == n || l == n) && continue
        cov = _angle_cov_num(s², Σ, f, n, k, l) / ((s²[n] - s²[k]) * (s²[n] - s²[l]))
        var += cov * m[k] * m[l]
    end
    return sqrt(var / (M - 1))
end

include("workload.jl")

end
