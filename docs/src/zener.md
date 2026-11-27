# Standard linear solid (Zener)

A spring of relaxed shear modulus G∞ in parallel with a Maxwell branch
(G₁, η) has instantaneous modulus G∞ + G₁ and relaxation time η/G₁.
For one tensorial deviatoric component, let q denote the branch stress.

```math
\tau=2G_\infty\varepsilon+q,\qquad
\dot q+\frac{G_1}{\eta}q=2G_1\dot\varepsilon.
```

Hold the strain rate constant during the local step. With
```math
x=\frac{G_1\Delta t}{\eta},\qquad
a=e^{-x},\qquad l=1-a,
```
the exact local update is
```math
q^{n+1}=a q^n+2\eta l\dot\varepsilon,\qquad
\tau^{n+1}=\tau^n+2G_\infty\Delta t\dot\varepsilon
                    -l q^n+2\eta l\dot\varepsilon.
```

Backward Euler uses instead a = 1/(1+x) and l = x/(1+x). This
allows comparisons at the same local time discretization with a generic
constitutive solver. The exact option is exact for piecewise constant
strain rate, not for the full coupled wave propagation problem.

For the bulk part, replace the shear moduli by K∞ and K₁, use a bulk
viscosity, remove the factor 2, and replace the strain rate by minus the
velocity divergence. P and the bulk branch pressure are positive in
compression.

```math
p^{n+1}=a p^n-\eta l\,d,\qquad
P^{n+1}=P^n-K_\infty\Delta t\,d-lp^n-\eta l\,d,
\quad d=\nabla\cdot\mathbf v.
```

For initially unstressed material, initialize both total stress and branch
stress to zero. For a nonzero initial state, the two stresses must be
consistent with the elastic strain and loading history. Store the branch
stress separately for each active deviatoric component and the bulk
branch pressure at pressure points. No spatial stencil is changed by
these kernels.

## Local analytical checks

For a sudden imposed shear strain ε₀, followed by fixed strain,
```math
\tau(t)=2\varepsilon_0(G_\infty+G_1e^{-G_1t/\eta}).
```
For constant shear strain rate starting from zero stress and strain,
```math
\tau(t)=2G_\infty\dot\varepsilon t+
2\eta\dot\varepsilon(1-e^{-G_1t/\eta}).
```

The tests also check nonzero branch history, bulk pressure signs, the
backward-Euler Maxwell limit, the pure elastic limit and Float32 types.

## Scope

This is a local constitutive implementation only. The existing propagation
examples, CFL calculation, free surface and absorbing boundaries are
unchanged. A wave solver must use the instantaneous moduli for its elastic
CFL estimate and separately verify coupled stability and boundary updates.
An arbitrary number of Maxwell branches can be added later by summing
their stress increments. Existing ηs/θs/χs and bulk functions remain unchanged.

```@docs
zener_shear_coefficients
zener_bulk_coefficients
zener_shear_update
zener_bulk_update
```
