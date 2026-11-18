# Explicit time-step limit for Kelvin bulk rheology

SeismicQ's explicit staggered-grid update has a time-step restriction from both
elastic wave propagation and bulk viscosity. This page derives the limit used
by `SeismicQ.WaveTimeStep(ρ, K, G, ηₖ, Δx, Δy)` for the homogeneous interior.
Omit `Δy` in 1D. Here `ρ` is the density, `K` the bulk modulus, `G` the
elastic shear modulus, and `ηₖ` the Kelvin bulk viscosity in Pa s.

## Discrete pressure and momentum updates

Let ``d^n=\nabla_h\cdot\mathbf v^n`` be the staggered-grid velocity divergence
at the current step. Write `P` for the pressure available at the start of the
step and `P0` for its inherited elastic part. The code first adds back the
previous viscous contribution, ``P_0=P^n+\eta_k d^{n-1}``, then updates the
pressure using the current divergence.

```math
P^{n+1}=P^n-K\Delta t\,d^n-\eta_k(d^n-d^{n-1}).
```

For a 1D longitudinal wave, the elastic deviatoric update adds
``(4G/3)\Delta t\,d^n`` to the normal deviatoric stress. The total normal
stress is ``\sigma=\tau_{xx}-P``, so the combined stress and momentum updates
are

```math
\begin{aligned}
\sigma^{n+1}-\sigma^n
  &= (K+4G/3)\Delta t\,D_h^-v^n + \eta_k D_h^-(v^n-v^{n-1}),\\
v^{n+1}-v^n
  &= \frac{\Delta t}{\rho}\,D_h^+\sigma^{n+1}.
\end{aligned}
```

Here ``D_h^-`` takes the centred difference from velocity to stress points,
and ``D_h^+`` takes the centred difference from stress to velocity points.
Their composition has a nonpositive Fourier symbol. In 2D the same scalar
update holds for the longitudinal Fourier component. The longitudinal
operator ``\nabla_h(\nabla_h\cdot\,)`` takes the place of ``D_h^+D_h^-``.
Transverse components have zero divergence and follow the elastic shear CFL
limit.

## Fourier stability analysis

Define ``c_P^2=(K+4G/3)/\rho`` and ``\nu_k=\eta_k/\rho``. Subtract two
successive momentum updates to eliminate the stress. For a Fourier mode with
staggered wavenumber magnitude ``\kappa_h``, this gives

```math
\widehat v^{n+1}-2\widehat v^n+\widehat v^{n-1}
=-c_P^2\Delta t^2\kappa_h^2\,\widehat v^n
-\nu_k\Delta t\,\kappa_h^2(\widehat v^n-\widehat v^{n-1}),
```

where

```math
\kappa_h^2=
 \frac{4\sin^2(k_x\Delta x/2)}{\Delta x^2}
+\frac{4\sin^2(k_y\Delta y/2)}{\Delta y^2}.
```

Drop the second term in 1D. Set ``a=c_P^2\Delta t^2\kappa_h^2`` and
``b=\nu_k\Delta t\,\kappa_h^2``. With amplification factor ``z``, the
recurrence becomes

```math
z^2+(a+b-2)z+1-b=0.
```

For a nonzero wavenumber with positive bulk viscosity, both roots lie strictly
inside the unit circle when ``a>0``, ``0<b<2``, and ``a+2b<4`` by the
[second-order Jury criterion](https://mnourgwad.github.io/CSE421/lectures/CSE421DigitalControlL08.pdf).
Since ``a>0`` and ``b>0``, the last inequality also enforces ``b<2``.
The limiting mode reaches ``z=-1`` at ``a+2b=4``. For zero bulk viscosity,
the elastic modes are neutrally stable for ``0<a<4``. The spatially constant
mode has zero stress divergence and its velocity stays constant.

At the largest discrete wavenumber, ``\kappa_h^2=4/h^2`` with
``h=(\Delta x^{-2}+\Delta y^{-2})^{-1/2}`` in 2D and ``h=\Delta x`` in 1D.
Thus the step must be below the positive root of

```math
c_P^2\Delta t^2+2\nu_k\Delta t=h^2.
```

## Formula used in SeismicQ

The implementation evaluates the positive root in a form that avoids
subtracting nearly equal terms when the viscous contribution dominates.

```math
\Delta t_{\max}=
\frac{h}{\sqrt{c_P^2+(\nu_k/h)^2}+\nu_k/h}.
```

- For ``\eta_k=0``, this reduces to the elastic CFL limit ``h/c_P``.
- When ``\nu_k/h\gg c_P``, the limit approaches ``h^2/(2\nu_k)``.
  Halving the grid spacing then reduces the admissible time step by a factor
  of about four.

The Kelvin wave examples cap their existing time step at
`0.8 * SeismicQ.WaveTimeStep(...)`. With Maxwell shear, they pass the
unrelaxed shear modulus to estimate the elastic contribution. The derivation
above treats elastic shear and applies to the homogeneous interior stencil.
Free surfaces, absorbing layers, and material interfaces require separate
stability checks.
