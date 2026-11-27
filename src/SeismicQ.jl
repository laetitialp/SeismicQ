module SeismicQ

include("Sources.jl")
export Ricker,ExplosiveX,ExplosiveY,Gaussian, 
       DoubleCoupleX, DoubleCoupleY, RotationalX, RotationalY   
export Sine, BandLimitedWhiteNoise

include("Rheology.jl")
export θs, χs, ηs, θb, χb, ηb

include("Zener.jl")
export zener_shear_coefficients, zener_bulk_coefficients
export zener_shear_update, zener_bulk_update

include("Spec.jl")
export Getfreq, Spec, ComputeQgraph

include("GenFakeDataCleanFinal.jl")
export GenAttenuatedRicker

include("PlotReceiverGather.jl")
export PlotReceiverGather

include("io_sismo.jl")
export make_filename
export write_sismo_file
export read_sismo_file

end # module SeismicQ
