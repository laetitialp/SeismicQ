using SeismicQ, Plots, FastBroadcast, Random

function MainSource(; Source=:Ricker, DevRheo=:MaxwellVE, VolRheo=:KelvinVE, visu=true, rng=Xoshiro(42))
    
    # Spatial extent
    Lx   = 50.0

    # Source parameters
    𝑓₀   = 200     # Central frequency of the source [Hz]
    t₀   = 1.2/𝑓₀
    x₀   = Lx/2

    # Mechanical parameters
    ρ₀      = 1500.0
    ν₀      = 0.25
    G₀      = 1.e9
    K₀      = G₀ * 2/3*(1+ν₀) / (1-2*ν₀)
    De_s    = 1e-1 # Shear Deborah number
    ηₘ₀     = De_s*G₀ / 𝑓₀
    Fb_b    = 2e-1 # Bulk Fatboy number
    ηₖ₀     = Fb_b*K₀ / 𝑓₀
    Vp      = sqrt((K₀+4/3*G₀)/ρ₀)
    Vp_min  = DevRheo == :MaxwellVE ? sqrt(K₀/ρ₀) : Vp

    # Discretization
    Np      = 12 # Number of points per wavelength
    𝑓max    = 1.5*𝑓₀ # Upper end of the noise band on the common grid
    Δx_max  = Vp_min/(Np*𝑓max)
    Ncx     = ceil(Int,Lx/Δx_max)
    Δx      = Lx/Ncx
    xv      = LinRange(0,Lx,Ncx+1)
    xc      = LinRange(0-Δx/2,Lx+Δx/2,Ncx+2)
    σ₀      = 4*Δx

    # Time domain
    Δt    = Δx/Vp/5
    if VolRheo == :KelvinVE
        Δt = min(Δt, 0.8*SeismicQ.WaveTimeStep(ρ₀,K₀,G₀,ηₖ₀,Δx))
    end
    T     = Source == :Ricker ? 2*t₀ + (Lx-x₀)/Vp_min + 2/𝑓₀ : 30/𝑓₀
    Nt    = ceil(Int,T/Δt)
    Nout  = max(1,Nt÷100)
    time  = range(-t₀+Δt; step=Δt, length=Nt)
    signal = SeismicQ.SourceTimeFunction(Source,time,t₀,𝑓₀; rng)

    # Parameters for Sismo.
    Xs   = 25:0.5:50   # x_coordinates [m]
    Ns   = size(Xs,1)
    isismo = round.(Int,Xs./Δx).+1
    ds   = abs.(xv[isismo].-x₀)
    velocity_matrix = zeros(Ns, Nt)
    
    # Storage on centers # +2 for ghost nodes for BCs
    szv   = (Ncx+1,)
    szc   = (Ncx+2,)
    # Storage on centroids 
    K     = ones(szc)*K₀ 
    G     = ones(szc)*G₀
    ηₘ    = ones(szc)*ηₘ₀
    ηₖ    = ones(szc)*ηₖ₀
    ε̇     = ( xx=zeros(szc), yy=zeros(szc), zz=zeros(szc), xy=zeros(szc), yz=zeros(szc), xz=zeros(szc) )  
    ∇V    = zeros(Ncx+2)
    P     = zeros(Ncx+2)
    P0    = zeros(Ncx+2)
    τ     = ( xx=zeros(szc), yy=zeros(szc), zz=zeros(szc), xy=zeros(szc), yz=zeros(szc), xz=zeros(szc) )  
    τ0    = ( xx=zeros(szc), yy=zeros(szc), zz=zeros(szc), xy=zeros(szc), yz=zeros(szc), xz=zeros(szc) )  
    ∂Vx∂x = zeros(szc)
    # Storage on vertices
    V     = ( x=zeros(szv), y=zeros(szv), z=zeros(szv))
    ρ     = ones(szv)*ρ₀ 
    f_ext = @. ρ*exp(-((xv-x₀)^2)/(2*σ₀^2))

    # BC
    Lbc        = 2.
    bc_filtW_v = 1.0 .- exp.(-(xv.-0Lx).^2/Lbc.^2)
    bc_filtW_c = 1.0 .- exp.(-(xc.-0Lx).^2/Lbc.^2)
    bc_filtE_v = 1.0 .- exp.(-(xv.- Lx).^2/Lbc.^2)
    bc_filtE_c = 1.0 .- exp.(-(xc.- Lx).^2/Lbc.^2)

    # Select deviatoric rheology
    if DevRheo == :Elastic
        dev = (G,Δt)
     elseif DevRheo == :MaxwellVE
        dev = (G,ηₘ,Δt)
    end

    # Select volumetric rheology
    if VolRheo == :Elastic
        vol = (K,Δt)
    elseif VolRheo == :KelvinVE
        vol = (K,ηₖ,Δt)
    end


    # Time loop
    @time for it=1:Nt

        # Inherited pressure and deviatoric stress
        @. P0    = P + χb(vol...)*∇V
        @. τ0.xx = τ.xx - χs(dev...)*ε̇.xx

        # Time function of the source
        a = signal[it]

        # Velocity gradient components
        @. ∂Vx∂x[2:end-1] = (V.x[2:end] - V.x[1:end-1])/Δx
        
        # Divergence
        @. ∇V   = ∂Vx∂x

        # Deviatoric strain rate 
        @. ε̇.xx = ∂Vx∂x - 1/3*∇V
      
        # Deviatoric stress update
        
        @. τ.xx = ηs(dev...)*ε̇.xx + τ0.xx *θs(dev...)        

        # Pressure update 
        
        @. P    = -ηb(vol...)*∇V + θb(vol...)*P0
        
        # Linear momentum balance
        @. V.x[2:end-1] = V.x[2:end-1] + Δt/ρ[2:end-1]*((τ.xx[3:end-1]-τ.xx[2:end-2])/Δx - (P[3:end-1]-P[2:end-2])/Δx - a*f_ext[2:end-1])

        # Absorbing boundary Cerjean et al. (1985)
        @.  V.x  = V.x  * bc_filtW_v 
        @.  P    = P    * bc_filtW_c 
        @.  τ.xx = τ.xx * bc_filtW_c 
        @.  V.x  = V.x  * bc_filtE_v 
        @.  P    = P    * bc_filtE_c 
        @.  τ.xx = τ.xx * bc_filtE_c 

        if VolRheo == :KelvinVE
            @. ∇V = ∇V * bc_filtW_c * bc_filtE_c
        end

        # Visualisation
        if mod(it, Nout)==0 && visu
            p = plot(xv, V.x,ylim=(-2e-4, 2e-4))
            display(p)
            sleep(0.1)
        end

        # Extract sismo data:
        velocity_matrix[:,it] .= V.x[isismo]
        
    end
    
    # Visualization Receiver Gather
    if visu
        valim = max(abs(maximum(velocity_matrix)),abs(minimum(velocity_matrix)))
        p = heatmap(ds,time,velocity_matrix',color=palette(:RdBu,100,rev=true),
        title="Receiver gather", xlabel="distance to the source [m]",
        ylabel="time [s]",yflip=true,clim=(-valim,+valim))
        display(p)
    end
    return (; time, signal, velocity_matrix, Δt, Δx, ds)

end

if abspath(PROGRAM_FILE) == @__FILE__
    Source = "--sine" in ARGS ? :Sine : "--noise" in ARGS ? :Noise : :Ricker
    MainSource(; Source, visu=!("--no-plot" in ARGS))
end
