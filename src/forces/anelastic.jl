# Anelastic (LBR) momentum equation, following the formulation of kore and MagIC:
#
#   ∂u/∂t + 2Ω×u = -∇Π + (1/ρ) ∇⋅(ρ ν S(u)),   ∇⋅(ρu) = 0,
#
# with S(u) = ∇u + (∇u)ᵀ - ⅔(∇⋅u)I. The unknown is the momentum density m = ρu, which is
# solenoidal and expanded in the usual poloidal/toroidal bases. The equation (per unit mass)
# is projected onto the basis vectors ξᵢ = mᵢ, so that the pressure term vanishes and
#
#   mass:      Mᵢⱼ = ∫ mᵢ⋅mⱼ / ρ dV
#   Coriolis:  Cᵢⱼ = -∫ mᵢ⋅(Ω×mⱼ) / ρ dV        (Ω = 2 by default, as in `coriolis`)
#   viscous:   Vᵢⱼ = -∫ ρν [2e(uᵢ):e(uⱼ) - ⅔(∇⋅uᵢ)(∇⋅uⱼ)] dV,   uᵢ = mᵢ/ρ
#
# The weak form of the viscous term holds for no-slip (u = 0) and stress-free boundaries.
# All radial integrands below are pointwise (no radial integration by parts), so that
# a radial weight can be applied exactly.

export Polytrope, AnelasticInertial, AnelasticCoriolis, AnelasticViscousDiffusion

## Reference state

"""
$(TYPEDEF)

Polytropic reference density ``\\rho(r) = \\theta(\\xi_1 r_\\mathrm{out} r)^n``, with ``\\theta`` the
solution of the Lane-Emden equation, ``\\theta(0)=1`` and ``\\theta(\\xi_1)=0``.
The wall `r = 1` is located at ``x = r_\\mathrm{out}`` of the polytrope, i.e. ``\\rho(0) = 1``.
This is the same as `structure = 'polytrope'` in kore.

Currently only the analytic cases `n = 0` (``\\theta = 1-\\xi^2/6``) and
`n = 1` (``\\theta = \\sin\\xi/\\xi``) are implemented.

## Example
```julia
ρ = Polytrope(1.0; r_out = 0.5)
ρ(0.3)
```
"""
struct Polytrope{T}
    n::T
    r_out::T
    ξ1::T
end

function Polytrope(n::Real; r_out::Real)
    @assert 0 < r_out < 1 "r_out must be in (0,1), the density vanishes at r_out = 1."
    if n == 0
        ξ1 = sqrt(6.0)
    elseif n == 1
        ξ1 = float(π)
    else
        throw(ArgumentError("Polytrope: only n = 0 and n = 1 are implemented so far."))
    end
    return Polytrope(float(n), float(r_out), ξ1)
end

@inline function _laneemden_theta(n, ξ)
    if n == 0
        return 1 - ξ^2 / 6
    else # n == 1
        return sin(ξ) / ξ
    end
end

(p::Polytrope)(r) = _laneemden_theta(p.n, p.ξ1 * p.r_out * r)^p.n

## Forcings

"""
$(TYPEDEF)

Mass matrix of the anelastic momentum equation, ``\\int \\mathbf{m}_i\\cdot\\mathbf{m}_j/\\rho\\,\\mathrm{d}V``,
for the momentum density ``\\mathbf{m}=\\rho\\mathbf{u}`` expanded in `basis` and the radial density profile `ρ` (a callable `r -> ρ(r)`).

## Example usage
```julia
u = Viscous(10; m=1)
ρ = Polytrope(1.0; r_out=0.5)
f = Limace.AnelasticInertial(u, ρ)
Limace.assemble!(f)
```
"""
mutable struct AnelasticInertial{TB,F,T} <: Forcing{1}
    basis::Basis{TB}
    ρ::F
    factor::T
    mat::SparseMatrixCSC{ComplexF64}
    preassembled::Bool
end

"""
$(TYPEDEF)

Coriolis force of the anelastic momentum equation, ``-\\int \\mathbf{m}_i\\cdot(2\\mathbf{e}_z\\times\\mathbf{m}_j)/\\rho\\,\\mathrm{d}V``,
with the same conventions as [`Limace.Coriolis`](@ref).
"""
mutable struct AnelasticCoriolis{TB,F,T} <: Forcing{1}
    basis::Basis{TB}
    ρ::F
    factor::T
    mat::SparseMatrixCSC{ComplexF64}
    preassembled::Bool
end

"""
$(TYPEDEF)

Viscous force of the anelastic momentum equation, ``\\int \\mathbf{u}_i\\cdot\\nabla\\cdot(\\rho\\nu\\mathsf{S}(\\mathbf{u}_j))\\,\\mathrm{d}V``,
with ``\\mathbf{u}=\\mathbf{m}/\\rho``, ``\\mathsf{S}(\\mathbf{u}) = \\nabla\\mathbf{u}+(\\nabla\\mathbf{u})^T-\\tfrac{2}{3}(\\nabla\\cdot\\mathbf{u})\\mathsf{I}``,
the density profile `ρ` and kinematic viscosity profile `ν` (default `r -> 1`).
"""
mutable struct AnelasticViscousDiffusion{TB,F,G,T} <: Forcing{1}
    basis::Basis{TB}
    ρ::F
    ν::G
    factor::T
    mat::SparseMatrixCSC{ComplexF64}
    preassembled::Bool
end

AnelasticInertial(b::Basis, ρ, factor=1.0) = AnelasticInertial(b, ρ, ComplexF64(factor), spzeros(ComplexF64, length(b), length(b)), false)
AnelasticCoriolis(b::Basis, ρ, factor=1.0) = AnelasticCoriolis(b, ρ, ComplexF64(factor), spzeros(ComplexF64, length(b), length(b)), false)
AnelasticViscousDiffusion(b::Basis, ρ, factor=1.0; ν=_one) = AnelasticViscousDiffusion(b, ρ, ν, ComplexF64(factor), spzeros(ComplexF64, length(b), length(b)), false)

_one(r) = one(r)

islhs(::AnelasticInertial) = true

function assemble!(f::AnelasticInertial; nextra=nothing, kwargs...)
    f.mat = anelastic_inertial(f.basis, f.ρ; nextra)
    f.preassembled = true
    return f.mat
end

function assemble!(f::AnelasticCoriolis; nextra=nothing, Ω=2.0, kwargs...)
    f.mat = anelastic_coriolis(f.basis, f.ρ; nextra, Ω)
    f.preassembled = true
    return f.mat
end

function assemble!(f::AnelasticViscousDiffusion; nextra=nothing, kwargs...)
    f.mat = anelastic_viscous(f.basis, f.ρ, f.ν; nextra)
    f.preassembled = true
    return f.mat
end

## quadrature

_anelastic_rquad(b::Basis, nextra) = rquad(b.N + 5 + (isnothing(nextra) ? b.N : nextra), b.V)

## pointwise radial integrands
# Velocity components of the basis vectors, u = U Y r̂ + V ∇₁Y (poloidal) and u = -W r̂×∇₁Y (toroidal),
# with ∇₁ the gradient on the unit sphere. For m = S{s}: ρU = L s/r, ρV = (rs)'/r. For m = T{t}: ρW = t.

@inline function _anelastic_mass_ss(sa, sb, l, r)
    return inners(sa, sb, l, r)
end

@inline function _anelastic_mass_tt(ta, tb, l, r)
    return innert(ta, tb, l, r)
end

# -∫ mᵢ⋅(ẑ×mⱼ) dΩ, same (l,m), poloidal-poloidal
@inline function _anelastic_coriolis_ss(sa, sb, l, m, r)
    _sa, _dsa = derivatives01(sa, r)
    _sb, _dsb = derivatives01(sb, r)
    L = l * (l + 1)
    ai, bi = L * _sa / r, (r * _dsa + _sa) / r
    aj, bj = L * _sb / r, (r * _dsb + _sb) / r
    return im * m * (ai * bj + aj * bi + bi * bj)
end

# -∫ mᵢ⋅(ẑ×mⱼ) dΩ, same (l,m), toroidal-toroidal
@inline function _anelastic_coriolis_tt(ta, tb, l, m, r)
    return im * m / (l * (l + 1)) * innert(ta, tb, l, r)
end

@inline _cl(l, m) = sqrt((l^2 - m^2) / (4l^2 - 1))

# -∫ Sᵢ⋅(ẑ×Tⱼ) dΩ, la = lb ± 1
@inline function _anelastic_coriolis_st(sa, tb, la, lb, m, r)
    if la == lb + 1
        J1 = lb * _cl(lb + 1, m)
        K = _cl(lb + 1, m)
    elseif la == lb - 1
        J1 = -(lb + 1) * _cl(lb, m)
        K = _cl(lb, m)
    else
        return zero(r)
    end
    J2 = (la * (la + 1) + lb * (lb + 1) - 2) / 2 * K
    _sa, _dsa = derivatives01(sa, r)
    ai, bi = la * (la + 1) * _sa / r, (r * _dsa + _sa) / r
    return -(ai * J1 + bi * J2) * tb(r)
end

# -∫ Tᵢ⋅(ẑ×Sⱼ) dΩ, la = lb ± 1 (pointwise, same as in `_coriolis_ts`)
@inline function _anelastic_coriolis_ts(ta, sb, la, lb, m, r)
    if lb == la - 1
        _C = C(la, m)
    elseif lb == la + 1
        _C = C(la + 1, m)
    else
        return zero(r)
    end
    return _C / (la * (la + 1)) * innert(ta, r -> _∂ll(sb, lb, la, r), la, r)
end

# -∫ μ [2e(uᵢ):e(uⱼ) - ⅔ (∇⋅uᵢ)(∇⋅uⱼ)] dΩ, poloidal-poloidal, same (l,m)
@inline function _anelastic_viscous_ss(sa, sb, ρ, ν, l, r)
    L = l * (l + 1)
    Ua = r -> L * sa(r) / (r * ρ(r))
    Va = r -> ∂(r -> r * sa(r), r) / (r * ρ(r))
    Ub = r -> L * sb(r) / (r * ρ(r))
    Vb = r -> ∂(r -> r * sb(r), r) / (r * ρ(r))
    _Ua, _dUa = derivatives01(Ua, r)
    _Va, _dVa = derivatives01(Va, r)
    _Ub, _dUb = derivatives01(Ub, r)
    _Vb, _dVb = derivatives01(Vb, r)

    ee = 2 * _dUa * _dUb +
         L * (_dVa - _Va / r + _Ua / r) * (_dVb - _Vb / r + _Ub / r) +
         4 * _Ua * _Ub / r^2 -
         2L * (_Ua * _Vb + _Ub * _Va) / r^2 +
         2L * (L - 1) * _Va * _Vb / r^2
    diva = _dUa + 2_Ua / r - L * _Va / r
    divb = _dUb + 2_Ub / r - L * _Vb / r
    return -ρ(r) * ν(r) * (ee - 2 / 3 * diva * divb)
end

# -∫ μ 2e(uᵢ):e(uⱼ) dΩ, toroidal-toroidal, same (l,m)
@inline function _anelastic_viscous_tt(ta, tb, ρ, ν, l, r)
    L = l * (l + 1)
    Wa = r -> ta(r) / ρ(r)
    Wb = r -> tb(r) / ρ(r)
    _Wa, _dWa = derivatives01(Wa, r)
    _Wb, _dWb = derivatives01(Wb, r)
    ee = L * (_dWa - _Wa / r) * (_dWb - _Wb / r) + L * (L - 2) * _Wa * _Wb / r^2
    return -ρ(r) * ν(r) * ee
end

## assembly loops (diagonal in (l,m) for mass and viscous terms)

function _anelastic_diagonal(b::TB, fss, ftt; nextra=nothing) where {TB<:Basis}
    is, js, aijs = Int[], Int[], ComplexF64[]
    lck = ReentrantLock()
    lmn2k_p = lmn2k_p_dict(b)
    lmn2k_t = lmn2k_t_dict(b)
    _np = length(lmn2k_p)
    r, wr = _anelastic_rquad(b, nextra)
    for l in 1:lpmax(b), m in intersect(b.m, -l:l)
        for n in nrange_p_bc(b, l), n2 in nrange_p(b, l)
            sa = r -> s(TB, b.V, l, m, n, r)
            sb = r -> s(TB, b.V, l, m, n2, r)
            aij = ∫dr(r -> fss(sa, sb, l, m, r), r, wr)
            appendit!(is, js, aijs, lck, lmn2k_p[(l, m, n)], lmn2k_p[(l, m, n2)], aij)
        end
    end
    for l in 1:ltmax(b), m in intersect(b.m, -l:l)
        for n in nrange_t_bc(b, l), n2 in nrange_t(b, l)
            ta = r -> t(TB, b.V, l, m, n, r)
            tb = r -> t(TB, b.V, l, m, n2, r)
            aij = ∫dr(r -> ftt(ta, tb, l, m, r), r, wr)
            appendit!(is, js, aijs, lck, lmn2k_t[(l, m, n)] + _np, lmn2k_t[(l, m, n2)] + _np, aij)
        end
    end
    return sparse(is, js, aijs, length(b), length(b))
end

"""
$(TYPEDSIGNATURES)

Weighted mass matrix ``\\int \\mathbf{m}_i\\cdot\\mathbf{m}_j/\\rho\\,\\mathrm{d}V`` of basis `b`.
"""
function anelastic_inertial(b::Basis, ρ; nextra=nothing)
    fss = (sa, sb, l, m, r) -> _anelastic_mass_ss(sa, sb, l, r) / ρ(r)
    ftt = (ta, tb, l, m, r) -> _anelastic_mass_tt(ta, tb, l, r) / ρ(r)
    return _anelastic_diagonal(b, fss, ftt; nextra)
end

"""
$(TYPEDSIGNATURES)

Anelastic viscous operator ``\\int \\mathbf{u}_i\\cdot\\nabla\\cdot(\\rho\\nu\\mathsf{S}(\\mathbf{u}_j))\\,\\mathrm{d}V`` of basis `b`, in weak form.
"""
function anelastic_viscous(b::Basis, ρ, ν=_one; nextra=nothing)
    fss = (sa, sb, l, m, r) -> _anelastic_viscous_ss(sa, sb, ρ, ν, l, r)
    ftt = (ta, tb, l, m, r) -> _anelastic_viscous_tt(ta, tb, ρ, ν, l, r)
    return _anelastic_diagonal(b, fss, ftt; nextra)
end

"""
$(TYPEDSIGNATURES)

Anelastic Coriolis operator ``-\\int \\mathbf{m}_i\\cdot(\\Omega\\mathbf{e}_z\\times\\mathbf{m}_j)/\\rho\\,\\mathrm{d}V`` of basis `b`.
"""
function anelastic_coriolis(b::TB, ρ; Ω=2.0, nextra=nothing) where {TB<:Basis}
    fss = (sa, sb, l, m, r) -> Ω * _anelastic_coriolis_ss(sa, sb, l, m, r) / ρ(r)
    ftt = (ta, tb, l, m, r) -> Ω * _anelastic_coriolis_tt(ta, tb, l, m, r) / ρ(r)
    A = _anelastic_diagonal(b, fss, ftt; nextra)

    is, js, aijs = Int[], Int[], ComplexF64[]
    lck = ReentrantLock()
    lmn2k_p = lmn2k_p_dict(b)
    lmn2k_t = lmn2k_t_dict(b)
    _np = length(lmn2k_p)
    r, wr = _anelastic_rquad(b, nextra)

    # poloidal rows, toroidal columns
    for l in 1:lpmax(b), m in intersect(b.m, -l:l), l2 in (l - 1, l + 1)
        (1 <= l2 <= ltmax(b)) && (abs(m) <= l2) || continue
        for n in nrange_p_bc(b, l), n2 in nrange_t(b, l2)
            sa = r -> s(TB, b.V, l, m, n, r)
            tb = r -> t(TB, b.V, l2, m, n2, r)
            aij = ∫dr(r -> Ω * _anelastic_coriolis_st(sa, tb, l, l2, m, r) / ρ(r), r, wr)
            appendit!(is, js, aijs, lck, lmn2k_p[(l, m, n)], lmn2k_t[(l2, m, n2)] + _np, aij)
        end
    end
    # toroidal rows, poloidal columns
    for l in 1:ltmax(b), m in intersect(b.m, -l:l), l2 in (l - 1, l + 1)
        (1 <= l2 <= lpmax(b)) && (abs(m) <= l2) || continue
        for n in nrange_t_bc(b, l), n2 in nrange_p(b, l2)
            ta = r -> t(TB, b.V, l, m, n, r)
            sb = r -> s(TB, b.V, l2, m, n2, r)
            aij = ∫dr(r -> Ω * _anelastic_coriolis_ts(ta, sb, l, l2, m, r) / ρ(r), r, wr)
            appendit!(is, js, aijs, lck, lmn2k_t[(l, m, n)] + _np, lmn2k_p[(l2, m, n2)], aij)
        end
    end
    return A + sparse(is, js, aijs, length(b), length(b))
end
