@testset "Zener local constitutive update" begin
    G∞, G₁, η, Δt = 3.0, 7.0, 2.5, 0.02
    ε̇, ε₀ = 0.13, 0.21
    q₀ = 2G₁ * ε₀
    τ₀ = 2G∞ * ε₀ + q₀
    c = zener_shear_coefficients(G∞, G₁, η, Δt)
    t = 50Δt
    a = exp(-G₁ * t / η)

    # Relaxation at fixed strain, after an instantaneous strain step.
    τ, q = τ₀, q₀
    for _ in 1:50
        τ, q = zener_shear_update(τ, q, 0.0, c)
    end
    @test q ≈ a * q₀
    @test τ ≈ 2ε₀ * (G∞ + G₁ * a)

    # Constant strain-rate loading, with nonzero initial branch stress.
    τ, q = τ₀, q₀
    for _ in 1:50
        τ, q = zener_shear_update(τ, q, ε̇, c)
    end
    qexact = a * q₀ + 2η * (1-a) * ε̇
    @test q ≈ qexact
    @test τ ≈ 2G∞ * (ε₀ + t * ε̇) + qexact

    # Bulk sign convention: compression increases pressure.
    K∞, K₁, ηb₁ = 11.0, 13.0, 5.0
    d = -0.07
    cb = zener_bulk_coefficients(K∞, K₁, ηb₁, Δt)
    P, p = 0.0, 0.0
    for _ in 1:50
        P, p = zener_bulk_update(P, p, d, cb)
    end
    pexact = -ηb₁ * (-expm1(-K₁ * t / ηb₁)) * d
    @test p ≈ pexact
    @test P ≈ -K∞ * t * d + pexact
    @test P > 0
    Pold, pold = P, p
    P, p = zener_bulk_update(P, p, 0.0, cb)
    @test p ≈ exp(-K₁ * Δt / ηb₁) * pold
    @test P - p ≈ Pold - pold

    # The zero-equilibrium-modulus limit reproduces the existing Maxwell
    # coefficients under backward Euler; eta_s already includes factor 2.
    cm = zener_shear_coefficients(0.0, G₁, η, Δt; scheme=:backward_euler)
    τ, q = zener_shear_update(q₀, q₀, ε̇, cm)
    @test τ ≈ θs(G₁, η, Δt) * q₀ + ηs(G₁, η, Δt) * ε̇
    @test q ≈ τ
    cbbe = zener_bulk_coefficients(K∞, K₁, ηb₁, Δt; scheme=:backward_euler)
    P, p = zener_bulk_update(0.0, 0.0, d, cbbe)
    @test p ≈ -K₁ * Δt * d / (1 + K₁ * Δt / ηb₁)
    @test P ≈ -K∞ * Δt * d + p

    # Pure equilibrium elasticity with an inactive branch.
    ce = zener_shear_coefficients(G∞, 0.0, η, Δt)
    @test zener_shear_update(0.0, 0.0, ε̇, ce) == (2G∞ * Δt * ε̇, 0.0)

    # Small-step cancellation and single-precision type preservation.
    cs = zener_shear_coefficients(1.0, 1.0, 1.0, 1e-18)
    @test cs.loss ≈ 1e-18
    @test cs.forcing ≈ 2e-18
    for scheme in (:exact, :backward_euler)
        cf = zener_shear_coefficients(3f0, 7f0, 2.5f0, 0.02f0; scheme)
        @test all(v -> v isa Float32, cf)
        @test (@inferred zener_shear_update(0f0, 0f0, 0.1f0, cf)) isa Tuple{Float32,Float32}
    end

    @test_throws ArgumentError zener_shear_coefficients(-1.0, G₁, η, Δt)
    @test_throws ArgumentError zener_bulk_coefficients(K∞, K₁, 0.0, Δt)
    @test_throws ArgumentError zener_shear_coefficients(G∞, G₁, η, 0.0)
    @test_throws ArgumentError zener_shear_coefficients(G∞, G₁, η, Δt; scheme=:unknown)
end
