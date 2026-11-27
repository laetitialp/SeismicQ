# Standard linear solid: equilibrium spring in parallel with a Maxwell branch.
# A1: scalar constitutive kernels, independent of the spatial discretization.

# Material validation and coefficient construction belong outside the time loop.
function _zener_coefficients(M∞, M₁, η, Δt, factor, scheme)
    M∞, M₁, η, Δt = promote(float(M∞), float(M₁), float(η), float(Δt))
    all(isfinite, (M∞, M₁, η, Δt)) ||
        throw(ArgumentError("Zener parameters must be finite"))
    M∞ >= 0 && M₁ >= 0 && η > 0 && Δt > 0 ||
        throw(ArgumentError("Zener requires nonnegative moduli, positive viscosity and time step"))

    x = (M₁ / η) * Δt
    if scheme === :exact
        a = exp(-x)
        l = -expm1(-x)
    elseif scheme === :backward_euler
        a = inv(one(x) + x)
        l = x <= one(x) ? x * a : inv(one(x) + inv(x))
    else
        throw(ArgumentError("scheme must be :exact or :backward_euler"))
    end

    # Store 1-a separately to avoid cancellation for short time steps.
    return (; elastic = factor * M∞ * Δt, decay = a,
              loss = l, forcing = factor * η * l)
end

"""
    zener_shear_coefficients(G∞, G₁, η, Δt; scheme=:exact)

Precompute the local shear update coefficients of an equilibrium spring
in parallel with a Maxwell branch. G∞ is the relaxed shear modulus,
G₁ is the branch shear modulus, and η its viscosity. The instantaneous
modulus is G∞ + G₁. Use :backward_euler for a backward-Euler local
integration; :exact integrates exactly for a constant strain rate
during the step. The shear convention is tensorial (factor 2).
"""
function zener_shear_coefficients(G∞, G₁, η, Δt; scheme=:exact)
    return _zener_coefficients(G∞, G₁, η, Δt, 2, scheme)
end

"""
    zener_bulk_coefficients(K∞, K₁, η, Δt; scheme=:exact)

Precompute coefficients of the bulk standard linear solid, with
relaxed modulus K∞, Maxwell-branch modulus K₁ and bulk viscosity η.
The instantaneous bulk modulus is K∞ + K₁.
"""
function zener_bulk_coefficients(K∞, K₁, η, Δt; scheme=:exact)
    return _zener_coefficients(K∞, K₁, η, Δt, 1, scheme)
end

@inline function _zener_update(s, q, rate, c)
    drive = c.forcing * rate
    qnew = c.decay * q + drive
    # Compute the stress increment without subtracting nearly equal q values.
    snew = s + (c.elastic * rate + drive - c.loss * q)
    return snew, qnew
end

"""
    zener_shear_update(τ, q, ε̇, c)

Return (τnew, qnew) for one tensor component of deviatoric stress.
q is the stress carried by the Maxwell branch, not the total stress.
ε̇ is the corresponding tensorial deviatoric strain-rate component,
held constant during the step. c is from zener_shear_coefficients.
"""
@inline function zener_shear_update(τ, q, ε̇, c)
    return _zener_update(τ, q, ε̇, c)
end

"""
    zener_bulk_update(P, q, d, c)

Return (Pnew, qnew) for pressure P and Maxwell-branch pressure q,
both positive in compression. d is the velocity divergence, positive
in dilation. c is from zener_bulk_coefficients.
"""
@inline function zener_bulk_update(P, q, d, c)
    return _zener_update(P, q, -d, c)
end
