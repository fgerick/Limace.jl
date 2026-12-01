using Limace: AnelasticInertial, AnelasticCoriolis, AnelasticViscousDiffusion,
              anelastic_inertial, anelastic_coriolis, anelastic_viscous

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
end
