# Anelastic Lorentz force and induction (see ANELASTIC_PLAN.md §10), as in kore:
#
#   momentum (per unit mass):  ... + (1/ρ)[(∇×b)×B₀ + (∇×B₀)×b]
#   induction:                 ∂b/∂t = ∇×(u×B₀) + ...,     u = m/ρ
#
# The momentum equation is projected onto mᵢ (as in `anelastic.jl`) and the induction
# equation onto bᵢ. With w = 1/ρ, J = ∇×b and J₀ = ∇×B₀ all blocks are weighted triple
# products of vector fields, evaluated pointwise in r (no integration by parts in r):
#
#   Lorentz:    Lᵢⱼ = ∫ w m̄ᵢ⋅(Jⱼ×B₀) dV + ∫ w m̄ᵢ⋅(J₀×bⱼ) dV
#   induction:  Iᵢⱼ = ∫ b̄ᵢ⋅∇×(w mⱼ×B₀) dV  (+ exterior energy term, as in `induction`)
#                   = ∫ w J̄ᵢ⋅(mⱼ×B₀) dV + w(1)∮ b̄ᵢ⋅(r̂×(mⱼ×B₀)) dS  (+ exterior)
#
# The exterior term of insulating bases is that of `_induction_sSS`/`_induction_tSS`,
# lᵢ sᵢ(1) Lᵢ gⱼ(1), with gⱼ(1) the poloidal scalar of ∇×(w mⱼ×B₀) at r = 1. Since ∇w ∥ r̂,
# gⱼ(1) = w(1)/Lᵢ ∫ ∇₁Ȳᵢ⋅(r̂×(mⱼ×B₀)) dΩ.
#
# Fields are written per spherical harmonic Y in the components (Y r̂, ∇₁Y, r̂×∇₁Y):
#   S{s} = ∇×∇×(sYr):  (Ls/r, (rs)′/r, 0)        ∇×S{s} = (0, 0, Dₗs)
#   T{t} = ∇×(tYr):    (0, 0, -t)                ∇×T{t} = S{t}
# with Dₗs = s″ + 2s′/r - Ls/r². The angular integrals are computed by Gauss-Legendre
# quadrature in cosθ, which is exact for these integrands (polynomial in cosθ).

using FastGaussQuadrature: gausslegendre

export AnelasticLorentz, AnelasticInduction

"""
$(TYPEDEF)

Anelastic Lorentz force ``\\int \\mathbf{m}_i\\cdot\\rho^{-1}[(\\nabla\\times\\mathbf{b}_j)\\times\\mathbf{B}_0 + (\\nabla\\times\\mathbf{B}_0)\\times\\mathbf{b}_j]\\,\\mathrm{d}V``,
with `ubasis` the basis of the momentum density ``\\mathbf{m} = \\rho\\mathbf{u}``.

```julia
ρ = Polytrope(1.0; r_out = 0.5)
u = Viscous(20; m = 1)
b = Insulating(20; m = 1)
B0 = BasisElement(b, Poloidal, (1, 0, 1))
f = AnelasticLorentz(u, b, ρ, B0, Le^2)
```
"""
mutable struct AnelasticLorentz{TU,TB,F,T} <: Forcing{2}
    ubasis::Basis{TU}
    bbasis::Basis{TB}
    ρ::F
    B0
    factor::T
    mat::SparseMatrixCSC{ComplexF64}
    preassembled::Bool
end

function AnelasticLorentz(ub::Basis, bb::Basis, ρ, B0, factor::T=1.0) where {T}
    mat = spzeros(ComplexF64, length(ub), length(bb))
    return AnelasticLorentz(ub, bb, ρ, B0, ComplexF64(factor), mat, false)
end

"""
$(TYPEDEF)

Anelastic induction term ``\\int \\mathbf{b}_i\\cdot\\nabla\\times(\\rho^{-1}\\mathbf{m}_j\\times\\mathbf{B}_0)\\,\\mathrm{d}V``,
with `ubasis` the basis of the momentum density ``\\mathbf{m} = \\rho\\mathbf{u}``.
For `external = true` (default, as in `InductionB0`) the exterior energy term of insulating bases is included.
"""
mutable struct AnelasticInduction{TB,TU,F,T} <: Forcing{2}
    bbasis::Basis{TB}
    ubasis::Basis{TU}
    ρ::F
    B0
    factor::T
    mat::SparseMatrixCSC{ComplexF64}
    preassembled::Bool
end

function AnelasticInduction(bb::Basis, ub::Basis, ρ, B0, factor::T=1.0) where {T}
    mat = spzeros(ComplexF64, length(bb), length(ub))
    return AnelasticInduction(bb, ub, ρ, B0, ComplexF64(factor), mat, false)
end

function assemble!(f::AnelasticLorentz; nextra=nothing, kwargs...)
    f.mat = sum(anelastic_lorentz(f.ubasis, f.bbasis, f.ρ, B0; nextra) for B0 in f.B0)
    f.preassembled = true
    return f.mat
end

function assemble!(f::AnelasticInduction; nextra=nothing, external=true, kwargs...)
    f.mat = sum(anelastic_induction(f.bbasis, f.ubasis, f.ρ, B0; nextra, external) for B0 in f.B0)
    f.preassembled = true
    return f.mat
end

## angular integrals

# components (r, θ, φ) of Y r̂, ∇₁Y, r̂×∇₁Y at (θ, φ = 0); Yₗᵐ(θ, 0) is real
function _vsh_components(l, m, x)
    θ = acos(x)
    Y = real(ylm(l, m, θ, 0.0))
    dY = ∂(θ -> real(ylm(l, m, θ, 0.0)), θ)
    imY = im * m * Y / sin(θ)
    return (complex.((Y, 0.0, 0.0)), (zero(imY), complex(dY), imY), (zero(imY), -imY, complex(dY)))
end

_cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
_dot(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
_rcross(a) = (zero(a[1]), -a[3], a[2]) # r̂×a

"""
    _angular_triple(la, ma, lc, mc, ld, md; rcross=false)

`K[p,q,r] = ∫ conj(eₚ(Yₐ))⋅(e_q(Y_c)×eᵣ(Y_d)) dΩ` (or with `r̂×(e_q×eᵣ)` for `rcross = true`),
with `e₁(Y) = Y r̂`, `e₂(Y) = ∇₁Y`, `e₃(Y) = r̂×∇₁Y`.
"""
function _angular_triple(la, ma, lc, mc, ld, md; rcross=false)
    K = zeros(ComplexF64, 3, 3, 3)
    (ma == mc + md) || return K
    (abs(ma) <= la && abs(mc) <= lc && abs(md) <= ld) || return K
    x, wx = gausslegendre(la + lc + ld + 4)
    for (xk, wk) in zip(x, wx)
        ea = _vsh_components(la, ma, xk)
        ec = _vsh_components(lc, mc, xk)
        ed = _vsh_components(ld, md, xk)
        for p in 1:3, q in 1:3, r in 1:3
            v = _cross(ec[q], ed[r])
            rcross && (v = _rcross(v))
            K[p, q, r] += 2π * wk * _dot(conj.(ea[p]), v)
        end
    end
    return K
end

## radial components

# (field, curl) components of a poloidal or toroidal element with radial function f at r
@inline function _pol_components(f, l, r)
    _s, _ds, _d2s = derivatives012(f, r)
    L = l * (l + 1)
    field = (L * _s / r, _s / r + _ds, zero(_s))
    curl = (zero(_s), zero(_s), _d2s + 2_ds / r - L * _s / r^2)
    return field, curl
end

@inline function _tor_components(f, l, r)
    _t, _dt = derivatives01(f, r)
    L = l * (l + 1)
    field = (zero(_t), zero(_t), -_t)
    curl = (L * _t / r, _t / r + _dt, zero(_t))
    return field, curl
end

# radial component tables of all basis functions with degree l, order m and n in `ns`:
# returns (F, C) with F[p] the matrix (length(ns) × length(r)) of the p-th field component
function _component_tables(b::TB, ispol::Bool, l, m, ns, r) where {TB<:Basis}
    F = ntuple(_ -> zeros(length(ns), length(r)), 3)
    C = ntuple(_ -> zeros(length(ns), length(r)), 3)
    for (i, n) in enumerate(ns), (k, rk) in enumerate(r)
        f = ispol ? (x -> s(TB, b.V, l, m, n, x)) : (x -> t(TB, b.V, l, m, n, x))
        fld, crl = ispol ? _pol_components(f, l, rk) : _tor_components(f, l, rk)
        for p in 1:3
            F[p][i, k] = fld[p]
            C[p][i, k] = crl[p]
        end
    end
    return F, C
end

# background field components (field, curl) at r for a BasisElement
function _b0_components(B0::BasisElement{T0,PT,T}, V, r) where {T0,PT,T}
    l0, m0, n0 = B0.lmn
    if PT === Poloidal
        f = x -> s(T0, V, l0, m0, n0, x) * B0.factor
        fc = _pol_components.(Ref(f), l0, r)
    else
        f = x -> t(T0, V, l0, m0, n0, x) * B0.factor
        fc = _tor_components.(Ref(f), l0, r)
    end
    F = ntuple(p -> [c[1][p] for c in fc], 3)
    C = ntuple(p -> [c[2][p] for c in fc], 3)
    return F, C
end

# Σ_{p,q,r} K[p,q,r] ∫ A_p C_q D_r W dr  as a matrix (rows of A × rows of C),
# with D a fixed field (vector per component) in the last slot
function _triple_block_fixed_last(K, A, C, Dfix, W)
    out = zeros(ComplexF64, size(A[1], 1), size(C[1], 1))
    for p in 1:3, q in 1:3
        d = zeros(ComplexF64, length(W))
        for r in 1:3
            iszero(K[p, q, r]) && continue
            d .+= K[p, q, r] .* Dfix[r]
        end
        iszero(d) && continue
        out .+= A[p] * (transpose(C[q]) .* (W .* d))
    end
    return out
end

# same with the fixed field in the middle slot, the trial field D last
function _triple_block_fixed_middle(K, A, Cfix, D, W)
    out = zeros(ComplexF64, size(A[1], 1), size(D[1], 1))
    for p in 1:3, r in 1:3
        c = zeros(ComplexF64, length(W))
        for q in 1:3
            iszero(K[p, q, r]) && continue
            c .+= K[p, q, r] .* Cfix[q]
        end
        iszero(c) && continue
        out .+= A[p] * (transpose(D[r]) .* (W .* c))
    end
    return out
end

# memoized component tables, keyed by (ispol, l, m)
function _cached_tables(cache, b, ispol, l, m, ns, r)
    return get!(() -> _component_tables(b, ispol, l, m, ns, r), cache, (ispol, l, m))
end

function _anelastic_mhd_rquad(bi, bj, B0, nextra)
    l0, m0, n0 = B0.lmn
    N = max(bi.N, bj.N)
    nr = 2N + 2(l0 + n0) + 10 + (isnothing(nextra) ? N : nextra)
    return rquad(nr, bi.V)
end

# blocks are computed for all (li, mi) × (lj, mj) with |li - lj| ≤ l0 ≤ li + lj
function _mhd_lrange(li, l0, lmax)
    return max(1, abs(li - l0)):min(lmax, li + l0)
end

function _append_block!(is, js, aijs, blk, ri, cj)
    for (jj, j) in enumerate(cj), (ii, i) in enumerate(ri)
        a = blk[ii, jj]
        iszero(a) && continue
        push!(is, i)
        push!(js, j)
        push!(aijs, a)
    end
end

"""
$(TYPEDSIGNATURES)

Anelastic Lorentz force matrix for momentum basis `bu`, magnetic basis `bb`, reference density `ρ` and background field element `B0`.
"""
function anelastic_lorentz(bu::TU, bb::TB, ρ, B0::BasisElement; nextra=nothing) where {TU<:Basis,TB<:Basis}
    is, js, aijs = Int[], Int[], ComplexF64[]
    l0, m0, n0 = B0.lmn
    r, wr = _anelastic_mhd_rquad(bu, bb, B0, nextra)
    W = wr .* r .^ 2 ./ ρ.(r)
    B0F, B0C = _b0_components(B0, bu.V, r)

    lmn2k_p_u, lmn2k_t_u = lmn2k_p_dict(bu), lmn2k_t_dict(bu)
    lmn2k_p_b, lmn2k_t_b = lmn2k_p_dict(bb), lmn2k_t_dict(bb)
    npu, npb = length(lmn2k_p_u), length(lmn2k_p_b) # as in `_lorentz`; np(b) is off for multi-m PerfectlyConducting

    rowsets = ((true, lpmax(bu), nrange_p_bc, lmn2k_p_u, 0), (false, ltmax(bu), nrange_t_bc, lmn2k_t_u, npu))
    colsets = ((true, lpmax(bb), nrange_p, lmn2k_p_b, 0), (false, ltmax(bb), nrange_t, lmn2k_t_b, npb))

    cacheb = Dict{Tuple{Bool,Int,Int},Any}()
    for (ipol, limax, nri, dicti, i0) in rowsets, li in 1:limax, mi in intersect(bu.m, -li:li)
        nsi = nri(bu, li)
        isempty(nsi) && continue
        A, _ = _component_tables(bu, ipol, li, mi, nsi, r)
        ri = [dicti[(li, mi, n)] + i0 for n in nsi]
        mj = mi - m0
        for (jpol, ljmax, nrj, dictj, j0) in colsets, lj in _mhd_lrange(li, l0, ljmax)
            abs(mj) <= lj || continue
            (mj in bb.m) || continue
            nsj = nrj(bb, lj)
            isempty(nsj) && continue
            Bf, Bc = _cached_tables(cacheb, bb, jpol, lj, mj, nsj, r)
            K1 = _angular_triple(li, mi, lj, mj, l0, m0) # m̄ᵢ⋅(Jⱼ×B₀)
            K2 = _angular_triple(li, mi, l0, m0, lj, mj) # m̄ᵢ⋅(J₀×bⱼ)
            blk = _triple_block_fixed_last(K1, A, Bc, B0F, W) .+ _triple_block_fixed_middle(K2, A, B0C, Bf, W)
            cj = [dictj[(lj, mj, n)] + j0 for n in nsj]
            _append_block!(is, js, aijs, blk, ri, cj)
        end
    end
    return sparse(is, js, aijs, length(bu), length(bb))
end

"""
$(TYPEDSIGNATURES)

Anelastic induction matrix for magnetic basis `bb`, momentum basis `bu`, reference density `ρ` and background field element `B0`.
"""
function anelastic_induction(bb::TB, bu::TU, ρ, B0::BasisElement; nextra=nothing, external=true) where {TB<:Basis,TU<:Basis}
    is, js, aijs = Int[], Int[], ComplexF64[]
    l0, m0, n0 = B0.lmn
    r, wr = _anelastic_mhd_rquad(bb, bu, B0, nextra)
    W = wr .* r .^ 2 ./ ρ.(r)
    B0F, _ = _b0_components(B0, bb.V, r)
    r1 = bb.V.r1
    w1 = r1^2 / ρ(r1)
    B0F1, _ = _b0_components(B0, bb.V, [r1])

    lmn2k_p_u, lmn2k_t_u = lmn2k_p_dict(bu), lmn2k_t_dict(bu)
    lmn2k_p_b, lmn2k_t_b = lmn2k_p_dict(bb), lmn2k_t_dict(bb)
    npu, npb = length(lmn2k_p_u), length(lmn2k_p_b) # as in `_lorentz`; np(b) is off for multi-m PerfectlyConducting

    rowsets = ((true, lpmax(bb), nrange_p_bc, lmn2k_p_b, 0), (false, ltmax(bb), nrange_t_bc, lmn2k_t_b, npb))
    colsets = ((true, lpmax(bu), nrange_p, lmn2k_p_u, 0), (false, ltmax(bu), nrange_t, lmn2k_t_u, npu))

    cacheu = Dict{Tuple{Bool,Int,Int},Any}()
    cacheu1 = Dict{Tuple{Bool,Int,Int},Any}()
    for (ipol, limax, nri, dicti, i0) in rowsets, li in 1:limax, mi in intersect(bb.m, -li:li)
        nsi = nri(bb, li)
        isempty(nsi) && continue
        Af, Ac = _component_tables(bb, ipol, li, mi, nsi, r)
        Af1, _ = _component_tables(bb, ipol, li, mi, nsi, [r1])
        ri = [dicti[(li, mi, n)] + i0 for n in nsi]
        mj = mi - m0
        for (jpol, ljmax, nrj, dictj, j0) in colsets, lj in _mhd_lrange(li, l0, ljmax)
            abs(mj) <= lj || continue
            (mj in bu.m) || continue
            nsj = nrj(bu, lj)
            isempty(nsj) && continue
            Mf, _ = _cached_tables(cacheu, bu, jpol, lj, mj, nsj, r)
            Mf1, _ = _cached_tables(cacheu1, bu, jpol, lj, mj, nsj, [r1])

            K = _angular_triple(li, mi, lj, mj, l0, m0) # J̄ᵢ⋅(mⱼ×B₀)
            blk = _triple_block_fixed_last(K, Ac, Mf, B0F, W)

            # surface term b̄ᵢ⋅(r̂×(mⱼ×B₀)) and exterior energy term at r = r1
            Ks = _angular_triple(li, mi, lj, mj, l0, m0; rcross=true)
            if ipol && external
                # lᵢ sᵢ(1) ∫ ∇₁Ȳᵢ⋅(r̂×(mⱼ×B₀)) dΩ, with sᵢ(1) = r1 Af1[1]/Lᵢ
                Ls = li * (li + 1)
                Ext = (Af1[1] .* (li * r1 / Ls), zero(Af1[2]), zero(Af1[3]))
                Kx = zeros(ComplexF64, 3, 3, 3)
                Kx[1, :, :] .= Ks[2, :, :] # the exterior term uses the ∇₁Y component of the test
                blk .+= _triple_block_fixed_last(Kx, Ext, Mf1, B0F1, [1 / ρ(r1)])
            end
            blk .+= _triple_block_fixed_last(Ks, Af1, Mf1, B0F1, [w1])

            cj = [dictj[(lj, mj, n)] + j0 for n in nsj]
            _append_block!(is, js, aijs, blk, ri, cj)
        end
    end
    return sparse(is, js, aijs, length(bb), length(bu))
end
