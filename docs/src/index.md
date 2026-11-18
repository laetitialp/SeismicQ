# SeismicQ.jl
*Tout ce que vous avez toujours voulu savoir sur le Q.*
## Package Features
- Compute source functions
## Function Documentation: Sources
```@docs
Ricker
Sine
BandLimitedWhiteNoise
```

Run `julia --project=. examples/Wave1D_Sources.jl` from the repository root
for a 1D example with both sources, Maxwell shear at `De_s = 1`, and elastic
bulk response. The shear viscosity is `De_s * G / f₀`, using the 160 Hz sine
as the reference for both sources. Add `--plot` to save the source spectra
and receiver traces. Add `--elastic-shear` to use elastic shear.

The 1D receiver gather accepts `--sine` and `--noise` with Kelvin bulk
rheology. The same options work with the default double couple on the 2D free-surface
grids:

```sh
julia --project=. examples/Wave1D_Sismo_Day6.jl --sine
julia --project=. examples/Wave2D_Makie_free_surface_with_sismo_Enora.jl --kelvin-bulk --noise
```

The noise band spans `0.5𝑓₀` to `1.5𝑓₀` in these receiver-gather examples.
Omit the time-function option to use a Ricker wavelet. Add `--no-plot` to
run without graphics. For a different double-couple angle, include the 2D
example and pass `θ` and `facS=(E=0.0,R=0.0,D=1.0)` to `MainSource`.

## Function Documentation: Rheology
For deviatoric rheology, updates take the form of:
```math  
\tau = \theta_\mathrm{s} \dot\varepsilon + \chi_\mathrm{s} \tau^\mathrm{old}
```
For volumetric rheology, updates take the form of:
```math  
P = P^\mathrm{old} + \theta_\mathrm{b} \nabla V + \chi_\mathrm{b} \nabla V^\mathrm{old}
```
```@docs
θs
χs 
θb
χb
```
## Function Documentation: Treatment
```@docs
Spec
ComputeQgraph
Getfreq
GenAttenuatedRicker
PlotReceiverGather
```
