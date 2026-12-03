using Limace: AnelasticInertial, AnelasticCoriolis, AnelasticViscousDiffusion,
              anelastic_inertial, anelastic_coriolis, anelastic_viscous,
              AnelasticLorentz, AnelasticInduction, anelastic_lorentz, anelastic_induction

# background fields B₀ = ∇×∇×(s(r) Y₁₀ r)
struct G21Dipole end # kore 'G21 dipole', h = r/6 - r³/10 (Gerick et al. 2021)
Limace.Bases.s(::Type{Basis{G21Dipole,Limace.Sphere}}, V::Limace.Sphere, l, m, n, r) = r / 6 - r^3 / 10
struct UniformB0 end # current free, uniform axial field
Limace.Bases.s(::Type{Basis{UniformB0,Limace.Sphere}}, V::Limace.Sphere, l, m, n, r) = r

@testset "Anelastic" begin

    @testset "Boussinesq limit" begin
        # with ρ = ν = 1 the anelastic operators reduce to the existing ones
        ρ1 = Polytrope(0.0; r_out = 0.5) # n = 0 → ρ ≡ 1
        @test ρ1(0.3) == 1.0
        for (N, m) in ((8, 1:1), (8, -8:8), (11, 2:2))
            u = Limace.Viscous(N; m)
            @test anelastic_inertial(u, ρ1) ≈ sparse(Limace.inertial(u)) rtol = 1e-12
            @test anelastic_coriolis(u, ρ1) ≈ Limace.coriolis(u) rtol = 1e-12
            @test anelastic_viscous(u, ρ1) ≈ Limace.diffusion(u) rtol = 1e-12
        end
    end

    @testset "Structure" begin
        ρ = Polytrope(1.0; r_out = 0.9)
        ν = r -> 1 + r^2 / 2
        u = Limace.Viscous(10; m = -2:2)
        M = Matrix(anelastic_inertial(u, ρ))
        C = Matrix(anelastic_coriolis(u, ρ))
        V = Matrix(anelastic_viscous(u, ρ, ν))
        @test M ≈ M'
        @test isposdef(Hermitian(M))
        @test C ≈ -C'
        @test V ≈ V'
        @test isposdef(Hermitian(-V))
    end

    # kore (structure='polytrope', n = 1, r_out = 0.5), m = 1, symm = -1, Ek = 1e-4, no-slip,
    # see stability/kore_ref_anelastic
    @testset "kore, polytrope n=1, spin-over" begin
        Ek = 1e-4
        ρ = Polytrope(1.0; r_out = 0.5)
        u = Limace.Viscous(60; m = 1)
        problem = LimaceProblem([u], [AnelasticInertial(u, ρ), AnelasticCoriolis(u, ρ, 1.0), AnelasticViscousDiffusion(u, ρ, Ek)])
        Limace.assemble!(problem)
        Limace.solve!(problem; method = :sparse, target = 0.95im, nev = 20)
        λ = problem.sol.values

        kore_ref = [-0.023825 + 1.003034im, -0.069352 + 1.034974im, -0.131456 + 1.022136im,
                    -0.090172 + 0.854183im, -0.143063 + 0.892132im]
        for k in kore_ref
            @test minimum(abs.(λ .- k)) < 2e-6
        end
    end

    @testset "MHD, Boussinesq limit" begin
        # with ρ = 1 the anelastic Lorentz and induction terms reduce to the existing ones
        ρ1 = Polytrope(0.0; r_out = 0.5)
        N = 6
        relerr(A, B) = norm(A - B) / norm(B)
        B0s = (BasisElement(Limace.Insulating(N), Poloidal, (1, 0, 1)),
               BasisElement(Limace.Insulating(N), Poloidal, (2, 1, 1), 0.7),
               BasisElement(Limace.PerfectlyConducting(N), Toroidal, (1, 0, 0)),
               BasisElement(Limace.PerfectlyConducting(N), Toroidal, (3, -2, 0)))
        for m in (1:1, -2:2), u in (Limace.Inviscid(N; m), Limace.Viscous(N; m)),
            b in (Limace.Insulating(N; m), Limace.PerfectlyConducting(N; m)), B0 in B0s
            (length(m) == 1 && B0.lmn[2] != 0) && continue # non-axisymmetric B₀ needs several m
            @test relerr(anelastic_lorentz(u, b, ρ1, B0), sparse(Limace.lorentz(u, b, B0))) < 1e-12
            @test relerr(anelastic_induction(b, u, ρ1, B0), sparse(Limace.induction(b, u, B0))) < 1e-12
        end
    end

    @testset "MHD, energy exchange" begin
        # current-free B₀ and no-slip: induction = -(Lorentz)ᴴ, also for ρ ≠ 1
        ρ = Polytrope(1.0; r_out = 0.9)
        u = Limace.Viscous(10; m = 1)
        b = Limace.Insulating(10; m = 1)
        B0 = BasisElement(Basis{UniformB0,Limace.Sphere}, Poloidal, (1, 0, 0))
        I = anelastic_induction(b, u, ρ, B0)
        L = anelastic_lorentz(u, b, ρ, B0)
        @test norm(I + L') / norm(I) < 1e-12
    end

    # kore (structure='polytrope', n = 1, r_out = 0.5), B0 = 'G21 dipole', insulating, no-slip,
    # m = 1, symm = -1, Ek = Em = 1e-4, Le = 0.1, see stability/kore_ref_anelastic (case _mhd)

    # kore (structure='polytrope', n = 1, r_out = 0.78), B0 = 'G21 dipole', insulating, no-slip,
    # m = 1, symm = -1, Ek = Em = 1e-4, Le = 0.01, see stability/kore_ref_anelastic (case _mhd_2)
    @testset "kore MHD, polytrope n=1, G21 dipole" begin
        Ek, Em = 1e-4, 1e-4
        r_outs = (0.5, 0.78)
        Les =  (1e-1, 1e-2)
        kore_refs = (
            [-0.029762 + 1.011435im, -0.071393 + 1.077166im, -0.093395 + 0.896422im,-0.141012 + 0.983247im, -0.127012 + 1.102397im],
            [-0.016769 + 1.002125im, -0.066234 + 1.038103im, -0.128216 + 1.024946im, -0.086669 + 0.860234im, -0.141414 + 0.896727im],
        )

        u = Limace.Viscous(50; m = 1)
        b = Limace.Insulating(50; m = 1)
        B0 = BasisElement(Basis{G21Dipole,Limace.Sphere}, Poloidal, (1, 0, 0), sqrt(4π / 3)) # kore Y₁₀ = cosθ

        for (r_out, kore_ref, Le) in zip(r_outs, kore_refs, Les)
            ρ = Polytrope(1.0; r_out)
            forcings = [AnelasticInertial(u, ρ), Limace.Inertial(b), AnelasticCoriolis(u, ρ, 1.0),
                        AnelasticViscousDiffusion(u, ρ, Ek), AnelasticLorentz(u, b, ρ, B0, Le^2),
                        AnelasticInduction(b, u, ρ, B0), Limace.Diffusion(b, Em)]
            problem = LimaceProblem([u, b], forcings)
            Limace.assemble!(problem)
            Limace.solve!(problem; method = :sparse, target = 1.0im, nev = 20)
            λ = problem.sol.values

            for k in kore_ref
                @test minimum(abs.(λ .- k)) < 2e-6
            end
        end
    end
end
