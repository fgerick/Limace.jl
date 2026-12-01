using Limace
using Test

using LinearAlgebra
using FunctionZeros
using SparseArrays

using Limace.EigenSolve: eigstarget
using Limace.Bases: Sphere

struct LJ22; end
Limace.Bases.s(::Type{Basis{LJ22, Sphere}}, V::Sphere, l, m, n, r) = r^2 * (157 - 296r^2 + 143r^4) / (16 * sqrt(182 / 3))

using Aqua
Aqua.test_all(Limace)

include("discretize.jl")
include("misc.jl")
include("modes.jl")
include("bases_nobc.jl")
include("processing.jl")
include("anelastic.jl")
include("stability/stability.jl")