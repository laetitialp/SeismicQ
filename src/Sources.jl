using FFTW: rfft, irfft, rfftfreq
using Random: AbstractRNG, default_rng, randn

@doc raw"""
    Sine(t, t₀, 𝑓₀; amplitude=1.0)

Compute a sinusoidal source with peak amplitude `amplitude` and frequency `𝑓₀` in Hz.

```math
f(t) = A\sin(2\pi f_0(t-t_0))
```
"""
Sine(t, t₀, 𝑓₀; amplitude=1.0) = amplitude * sinpi(2 * 𝑓₀ * (t - t₀))

#----------------------------------------------------------------#

@doc raw"""
    BandLimitedWhiteNoise(Δt, Nt, fmin, fmax; rms=1.0, rng=default_rng())

Generate `Nt` real, zero-mean noise samples spaced by `Δt` seconds.
The Fourier transform of Gaussian white noise is masked to the bins in
`[fmin, fmax]` (Hz), with DC removed. The retained bins have flat expected
power before the record is scaled to sample RMS `rms`. Out-of-band bins
are zero up to roundoff. The bin spacing is `1 / (Nt * Δt)`.

Generate the full record once, then use sample `it` at time
`(it - 1) * Δt` relative to the record start. Pass a seeded random number
generator, such as `Random.Xoshiro(42)`, to reproduce the realization.
"""
function BandLimitedWhiteNoise(Δt, Nt::Integer, fmin, fmax;
                              rms=1.0, rng::AbstractRNG=default_rng())
    isfinite(Δt) && Δt > 0 || throw(ArgumentError("Δt must be finite and positive"))
    Nt >= 2 || throw(ArgumentError("Nt must be at least 2"))
    nyquist = inv(2 * Δt)
    0 <= fmin < fmax <= nyquist && isfinite(fmax) ||
        throw(ArgumentError("require 0 ≤ fmin < fmax ≤ Nyquist ($nyquist Hz)"))
    isfinite(rms) && rms >= 0 || throw(ArgumentError("rms must be finite and nonnegative"))

    frequencies = rfftfreq(Nt, inv(Δt))
    keep = (frequencies .> 0) .& (fmin .<= frequencies .<= fmax)
    any(keep) || throw(ArgumentError("no nonzero Fourier bin in the requested band; increase Nt or widen the band"))
    iszero(rms) && return zeros(Nt)

    spectrum = rfft(randn(rng, Nt))
    spectrum[.!keep] .= 0
    samples = irfft(spectrum, Nt)
    samples .*= rms / sqrt(sum(abs2, samples) / Nt)
    return samples
end

# Compute the time function before applying the spatial source term.
function SourceTimeFunction(Source, time, t₀, 𝑓₀; rng=default_rng())
    if Source == :Ricker
        return Ricker.(time, t₀, 𝑓₀)
    elseif Source == :Sine
        return Sine.(time, t₀, 𝑓₀)
    elseif Source == :Noise
        return BandLimitedWhiteNoise(step(time), length(time), 0.5*𝑓₀, 1.5*𝑓₀; rng)
    end
    throw(ArgumentError("Source must be :Ricker, :Sine or :Noise"))
end

#----------------------------------------------------------------#

@doc raw"""
    Ricker(t, t₀, 𝑓₀)

Compute the Ricker function for t, t₀ and 𝑓₀.

```math    
f = (1.0 - 2.0 (\pi 𝑓₀ (t - t₀))^2) \exp(-π^2 𝑓₀^2 (t - t₀)^2)
```

# Examples
```julia-repl
julia>  Ricker(0.0, 0.0, 0.0)
1.0
```
"""
Ricker(t, t₀, 𝑓₀) = (1.0 - 2.0 * (π * 𝑓₀ * (t - t₀))^2) * exp(-π^2 * 𝑓₀^2 * (t - t₀)^2) # Anonymous function

#----------------------------------------------------------------#

@doc raw"""
    Ricker(x, x₀, t, t₀, 𝑓₀)

Compute the Ricker function with a dirac.

```math    
f = \delta(x₀) \exp{(-((x-x₀)^2)/2.0/σ₀^2)} (1.0 - 2.0 (\pi 𝑓₀ (t - t₀))^2) \exp(-π^2.0𝑓₀^2.0(t - t₀)^2)
```

# Examples
```julia-repl
julia> Ricker(2., 2., 0.0, 0.0, 0.0)
0.1353352832366127
```
"""
Ricker(x, x₀, t, t₀, 𝑓₀) = (x==x₀) * Ricker(t, t₀, 𝑓₀)

#----------------------------------------------------------------#

@doc raw"""
    Ricker(x, x₀, t, t₀, 𝑓₀, σ₀)

Compute the Ricker function with 1D spatial support.

```math    
f = \exp{(-((x-x₀)^2)/2.0/σ₀^2)} (1.0 - 2.0 (\pi 𝑓₀ (t - t₀))^2) \exp(-π^2.0𝑓₀^2.0(t - t₀)^2)
```

# Examples
```julia-repl
julia> Ricker(2., 0., 0.0, 0.0, 0.0, 1)
0.1353352832366127
```
"""
Ricker(x, x₀, t, t₀, 𝑓₀, σ₀) = exp(-((x-x₀)^2)/2.0/σ₀^2) * Ricker(t, t₀, 𝑓₀)

#----------------------------------------------------------------#

@doc raw"""
    Ricker(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀)

Compute the Ricker function with 2D spatial support.

```math    
f = \exp{(-((x-x₀)^2)/2.0/σ₀^2)} (1.0 - 2.0 (\pi 𝑓₀ (t - t₀))^2) \exp(-π^2.0𝑓₀^2.0(t - t₀)^2)
```

# Examples
```julia-repl
julia> Ricker(2., 0., 2., 0., 0.0, 0.0, 0.0, 1)
0.01831563888873418
```
"""
Ricker(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀) = exp(-( (x-x₀)^2.0 + (y-y₀)^2.0)/2.0/σ₀^2) * Ricker(t, t₀, 𝑓₀)

@doc raw"""
    Gaussian(x, x₀, y, y₀, σ₀)

Compute the Gaussian function with 2D spatial support.

```math    
f = \exp(-((x - x₀)^2 + (y - y₀)^2) / (2.0 * σ₀^2))
```

"""
Gaussian(x, x₀, y, y₀, σ₀) =
    exp(-((x - x₀)^2 + (y - y₀)^2) / (2.0 * σ₀^2))


@doc raw"""
    ExplosiveX(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀)
    ExplosiveX(x, x₀, y, y₀, σ₀)

Compute x component of explosive source mexican hat of given frequency with 2D spatial support.

```math    
f = ((x - x₀) / σ₀^2) * Gaussian(x, x₀, y, y₀, σ₀) * Ricker(t, t₀, 𝑓₀)
```

The shorter signature returns the spatial source term.
"""
ExplosiveX(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀) =
    ExplosiveX(x, x₀, y, y₀, σ₀) * Ricker(t, t₀, 𝑓₀)

ExplosiveX(x, x₀, y, y₀, σ₀) =
    ((x - x₀) / σ₀^2) * Gaussian(x, x₀, y, y₀, σ₀)

@doc raw"""
    ExplosiveY(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀)
    ExplosiveY(x, x₀, y, y₀, σ₀)

Compute y component of explosive source mexican hat of given frequency with 2D spatial support.

```math    
f = ((y - y₀) / σ₀^2) * Gaussian(x, x₀, y, y₀, σ₀) * Ricker(t, t₀, 𝑓₀)
```

The shorter signature returns the spatial source term.
"""
ExplosiveY(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀) =
    ExplosiveY(x, x₀, y, y₀, σ₀) * Ricker(t, t₀, 𝑓₀)

ExplosiveY(x, x₀, y, y₀, σ₀) =
    ((y - y₀) / σ₀^2) * Gaussian(x, x₀, y, y₀, σ₀)


@doc raw"""
RotationalY(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀, θ)
    RotationalY(x, x₀, y, y₀, σ₀, θ)

Compute the y-component of an oriented pure rotational source.

The shorter signature returns the spatial source term.
"""
RotationalY(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀, θ) =
    RotationalY(x, x₀, y, y₀, σ₀, θ) * Ricker(t, t₀, 𝑓₀)

RotationalY(x, x₀, y, y₀, σ₀, θ) = begin
dx = x - x₀
dy = y - y₀
xp = cos(θ) * dx + sin(θ) * dy
G = Gaussian(x, x₀, y, y₀, σ₀)

dGdx = -(dx / σ₀^2) * G
dψdx = cos(θ) * G + xp * dGdx

-dψdx

end

@doc raw"""
RotationalX(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀, θ)
    RotationalX(x, x₀, y, y₀, σ₀, θ)

Compute the x-component of an oriented pure rotational source.

The source is derived from the stream function

The shorter signature returns the spatial source term.
"""
RotationalX(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀, θ) =
    RotationalX(x, x₀, y, y₀, σ₀, θ) * Ricker(t, t₀, 𝑓₀)

RotationalX(x, x₀, y, y₀, σ₀, θ) = begin
dx = x - x₀
dy = y - y₀
xp = cos(θ) * dx + sin(θ) * dy
G = Gaussian(x, x₀, y, y₀, σ₀)

dGdy = -(dy / σ₀^2) * G
dψdy = sin(θ) * G + xp * dGdy

dψdy

end

@doc raw"""
DoubleCoupleX(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀, θ)
    DoubleCoupleX(x, x₀, y, y₀, σ₀, θ)

Compute the x-component of a rotated double-couple source.

The shorter signature returns the spatial source term.
"""
DoubleCoupleX(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀, θ) =
    DoubleCoupleX(x, x₀, y, y₀, σ₀, θ) * Ricker(t, t₀, 𝑓₀)

DoubleCoupleX(x, x₀, y, y₀, σ₀, θ) = begin
G = Gaussian(x, x₀, y, y₀, σ₀)
dGdx = -((x - x₀) / σ₀^2) * G
dGdy = -((y - y₀) / σ₀^2) * G

Mxx = -sin(2θ)
Mxy =  cos(2θ)

(Mxx * dGdx + Mxy * dGdy)

end

@doc raw"""
DoubleCoupleY(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀, θ)
    DoubleCoupleY(x, x₀, y, y₀, σ₀, θ)

Compute the y-component of a rotated double-couple source.

The shorter signature returns the spatial source term.
"""
DoubleCoupleY(x, x₀, y, y₀, t, t₀, 𝑓₀, σ₀, θ) =
    DoubleCoupleY(x, x₀, y, y₀, σ₀, θ) * Ricker(t, t₀, 𝑓₀)

DoubleCoupleY(x, x₀, y, y₀, σ₀, θ) = begin
G = Gaussian(x, x₀, y, y₀, σ₀)
dGdx = -((x - x₀) / σ₀^2) * G
dGdy = -((y - y₀) / σ₀^2) * G

Myx =  cos(2θ)
Myy =  sin(2θ)

(Myx * dGdx + Myy * dGdy)

end
