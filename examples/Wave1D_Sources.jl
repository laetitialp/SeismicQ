using SeismicQ, Random
using FFTW: rfft, rfftfreq
using Plots: plot, plot!, savefig
using Plots.PlotMeasures: mm

# Velocity is stored at vertices, and pressure and stress at cell centers.
function propagate_1d(source, Δt, Δx, profile, receivers, ρ, K, G; ηₘ=nothing)
    velocity = zeros(length(profile))
    pressure = zeros(length(profile) - 1)
    stress_xx = zeros(length(pressure))
    dv_dx = similar(pressure)
    traces = zeros(length(receivers), length(source))
    if isnothing(ηₘ)
        shear_step = ηs(G, Δt)
        shear_memory = θs(G, Δt)
    else
        shear_step = ηs(G, ηₘ, Δt)
        shear_memory = θs(G, ηₘ, Δt)
    end
    bulk_step = ηb(K, Δt)

    @views for it in eachindex(source)
        @. dv_dx = (velocity[2:end] - velocity[1:end-1]) / Δx
        @. stress_xx = shear_memory * stress_xx + shear_step * (2 / 3) * dv_dx
        @. pressure -= bulk_step * dv_dx

        # Match the -f_ext / ρ convention of Wave1D_Sismo_Day6.jl,
        # with f_ext = ρ * profile * source[it].
        acceleration = source[it]
        @. velocity[2:end-1] += Δt * (
            (stress_xx[2:end] - stress_xx[1:end-1] -
             pressure[2:end] + pressure[1:end-1]) / (ρ * Δx) -
            profile[2:end-1] * acceleration)
        traces[:, it] .= velocity[receivers]
    end
    return traces
end

function wave1d_sources(; De_s=1.0)
    ρ, K, G = 1500.0, 1e9, 1e8
    Δx, Δt, Nt = 0.25, 1e-4, 2500
    x = 0.0:Δx:600.0
    time = range(0.0; step=Δt, length=Nt)
    # At cₚ ≈ 869 m/s neither boundary is reached during this record.
    x₀, σ₀ = 250.0, 0.5
    profile = @. exp(-0.5 * ((x - x₀) / σ₀)^2)
    offsets = [50.0, 100.0]
    receivers = round.(Int, (x₀ .+ offsets) ./ Δx) .+ 1

    # Use the sine frequency as the reference for both sources.
    f₀ = 160.0
    ηₘ = isnothing(De_s) ? nothing : De_s * G / f₀
    rheology = isnothing(ηₘ) ? "Elastic shear and bulk" : "Maxwell shear (De = $De_s), elastic bulk"

    # Both histories have unit RMS in acceleration units. The sine makes
    # 40 cycles over the record, so its spectrum lies on the 160 Hz bin.
    sine = Sine.(time, 0.0, f₀; amplitude=sqrt(2.0))
    noise = BandLimitedWhiteNoise(Δt, Nt, 80.0, 240.0; rng=Xoshiro(42))

    sine_traces = propagate_1d(sine, Δt, Δx, profile, receivers, ρ, K, G; ηₘ)
    noise_traces = propagate_1d(noise, Δt, Δx, profile, receivers, ρ, K, G; ηₘ)
    receiver_time = time .+ Δt / 2
    return (; time, receiver_time, Δt, offsets, sine, noise, sine_traces, noise_traces, rheology)
end

function plot_wave1d_sources(result)
    (; receiver_time, Δt, offsets, sine, noise, sine_traces, noise_traces, rheology) = result
    frequencies = rfftfreq(length(sine), inv(Δt))
    velocity_limit = 1.05 * max(maximum(abs, sine_traces), maximum(abs, noise_traces))
    panels = []
    for (label, signal, traces) in (("160 Hz sine", sine, sine_traces),
                                   ("80–240 Hz noise", noise, noise_traces))
        spectrum = abs.(rfft(signal))
        p_source = plot(frequencies, spectrum ./ maximum(spectrum);
                        title=label, xlabel="Frequency (Hz)",
                        ylabel="Relative FFT amplitude", xlims=(0, 300),
                        seriestype=:sticks, legend=false)
        p_trace = plot(; xlabel="Time (s)", ylabel="Velocity (m/s)",
                       title="Receiver traces", ylims=(-velocity_limit, velocity_limit))
        for (i, offset) in enumerate(offsets)
            plot!(p_trace, receiver_time, traces[i, :]; label="$offset m")
        end
        push!(panels, p_source, p_trace)
    end
    return plot(panels...; layout=(2, 2), plot_title=rheology, size=(1100, 740),
                margin=4mm, left_margin=9mm)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    elastic_shear = "--elastic-shear" in ARGS
    result = wave1d_sources(; De_s=elastic_shear ? nothing : 1.0)
    println(result.rheology)
    println("Peak receiver |v| for the 160 Hz sine (m/s): ", maximum(abs, result.sine_traces))
    println("Peak receiver |v| for the 80–240 Hz noise (m/s): ", maximum(abs, result.noise_traces))
    if "--plot" in ARGS
        filename = elastic_shear ? "Wave1D_Sources_Elastic.png" : "Wave1D_Sources_Maxwell.png"
        savefig(plot_wave1d_sources(result), filename)
        println("Saved ", filename)
    end
end
