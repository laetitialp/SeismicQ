using SeismicQ, Test
using FFTW: rfft, rfftfreq
using Random: Xoshiro

@testset "First series of tests" verbose=true begin
    @test Ricker(0.0, 0.0, 0.0) ≈ 1.0
end

@testset "Temporal sources" begin
    @test Sine(0.125, 0.125, 2.0) == 0.0
    @test Sine(0.25, 0.125, 2.0; amplitude=3.0) ≈ 3.0

    for Nt in (1000, 1001)
        Δt = 1e-3
        noise = BandLimitedWhiteNoise(Δt, Nt, 20.0, 80.0; rms=2.0, rng=Xoshiro(42))
        @test length(noise) == Nt
        @test noise == BandLimitedWhiteNoise(Δt, Nt, 20.0, 80.0; rms=2.0, rng=Xoshiro(42))
        @test sqrt(sum(abs2, noise) / Nt) ≈ 2.0
        frequencies = rfftfreq(Nt, inv(Δt))
        in_band = 20.0 .<= frequencies .<= 80.0
        spectrum = abs.(rfft(noise))
        @test maximum(spectrum[.!in_band]) < 1e-12 * maximum(spectrum)
        @test all(>(0), spectrum[in_band])
    end

    @test_throws ArgumentError BandLimitedWhiteNoise(1e-3, 1000, 20.0, 501.0)
    @test_throws ArgumentError BandLimitedWhiteNoise(1e-3, 1000, 20.1, 20.9)
end

@testset "Double-couple spatial source" begin
    x, y, σ₀ = 1.0, 2.0, 0.75
    t, t₀, 𝑓₀ = 0.41, 0.40, 8.0
    G = Gaussian(x, 0.0, y, 0.0, σ₀)
    @test DoubleCoupleX(x, 0.0, y, 0.0, σ₀, 0.0) ≈ -y*G/σ₀^2
    @test DoubleCoupleY(x, 0.0, y, 0.0, σ₀, 0.0) ≈ -x*G/σ₀^2
    @test DoubleCoupleX(x, 0.0, y, 0.0, σ₀, π/4) ≈ x*G/σ₀^2
    @test DoubleCoupleY(x, 0.0, y, 0.0, σ₀, π/4) ≈ -y*G/σ₀^2
    for component in (DoubleCoupleX, DoubleCoupleY)
        @test component(x, 0.0, y, 0.0, t, t₀, 𝑓₀, σ₀, π/4) ≈
              component(x, 0.0, y, 0.0, σ₀, π/4)*Ricker(t,t₀,𝑓₀)
    end
end

@testset "Kelvin time step" begin
    ρ, K, G, ηₖ = 1500.0, 1e9, 1e8, 1e6
    Δx, Δy = 0.25, 0.4
    cₚ = sqrt((K+4/3*G)/ρ)
    @test SeismicQ.WaveTimeStep(ρ,K,G,0.0,Δx) ≈ Δx/cₚ
    for h in (Inf, Δy)
        Δt = SeismicQ.WaveTimeStep(ρ,K,G,ηₖ,Δx,h)
        @test ((cₚ*Δt)^2+2*ηₖ*Δt/ρ)*(inv(Δx)^2+inv(h)^2) ≈ 1.0
    end
end

include("test_zener.jl")
