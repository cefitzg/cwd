using Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using BifurcationKit
using Accessors
using LinearAlgebra
using Plots

#Chat-GPT 6.2 was used to recreate Figure 2 using BifurcationKit.jl, as I did not have the xpp files from Jim. 

# Figure 2: FitzGerald & Keener, arXiv:2509.00134v4
# Continuation parameter p = rho_i * W, with rho_s/rho_i = 0.5.
# Red: stable equilibria; black dashed: unstable equilibria;
# green: periodic-orbit extrema (BifurcationKit collocation).

#define the model parameters here. 

Base.@kwdef struct Params{T}
    p::T = 0.0 #bifurcation parameter
    r::Float64 = 0.5 #correct 
    K::Float64 = 30.0 #correct 
    gamma_e::Float64 = 1.0 #correct 
    gamma_i::Float64 = 0.1 #correct 
    mu_i::Float64 = 0.6 #correct 
    mu_e::Float64 = 0.2 #correct
    epsilon::Float64 = 0.1 #correct 
    ratio::Float64 = 0.5 #correct
end

#model structure is correct. 
function F!(du, u, q)
    S, I, E = u
    infection = q.gamma_e*S*E + q.gamma_i*S*I
    du[1] = q.r*S*(1-(S+I)/q.K) - infection - q.ratio*q.p*S
    du[2] = infection - (q.mu_i+q.p)*I
    du[3] = q.epsilon*I - q.mu_e*E
    return du
end

# Analytic equilibria, used only as starting points and as cross-checks.
function endemic(q, p)
    gamma = q.epsilon*q.gamma_e + q.gamma_i*q.mu_e
    M = q.mu_i+p
    S = q.mu_e*M/gamma #correct 
    # Solve Sdot = 0 with E = epsilon*I/mu_e
    # At equilibrium, infection = M*I.
    I = (q.mu_e/gamma) *
        (q.r*(q.K*gamma-q.mu_e*q.mu_i) -
        (q.K*gamma*q.ratio+q.mu_e*q.r)*p) /
        (q.K*gamma+q.r*q.mu_e) #was equivalent but changed to match functional form in the paper 
    E = q.epsilon*I/q.mu_e #correct 
    return [S,I,E]
end

disease_free(q,p) = [q.K*(1-q.ratio*p/q.r), 0.0, 0.0] #this is correct, as rho_s = 0.5 rho_i

record_eq(u, q; k...) = (S=u[1], I=u[2], E=u[3])
q = Params()
pmax = 1.2

#set up the bifurcation problem and do the numerical continuation

# Continue the endemic, disease-free, and extinction branches.
function branch_at(u0, p0; ds=0.001, steps=2500)
    q0 = Params(p=p0)
    prob = BifurcationProblem(F!, u0, q0, @optic _.p;
        inplace=true, record_from_solution=record_eq)
    opts = ContinuationPar(ds=ds, dsmax=0.005, dsmin=1e-6,
        p_min=0.0, p_max=pmax, max_steps=steps,
        detect_bifurcation=3, nev=3)
    return continuation(prob, PALC(), opts)
end

#give bifurcation_kit.jl a point on each equilibrium branch. 

br_endemic = branch_at(endemic(q,0.0), 0.0)
br_dfe = branch_at(disease_free(q,0.0), 0.0)
br_extinct = branch_at([0.0,0.0,0.0], 0.0)
println("Endemic special points: ", br_endemic.specialpoint)
println("Disease-free special points: ", br_dfe.specialpoint)
println("Extinction special points: ", br_extinct.specialpoint)

#this function that plots the branches and labels stability. 

# Extract stability and values directly from BifurcationKit.
function draw_branch!(plt, br, var; p_range=(0.0, Inf), labelstable="", labelunstable="")
    p = collect(br.branch.param)
    v = collect(getproperty(br.branch, var))
    st = collect(br.branch.stable)
    # Break lines at changes in stability, avoiding false diagonal connections.
    for isstable in (true, false)
        yy = [(st[j] === isstable) && (p_range[1] - 1e-8 <= p[j] <= p_range[2] + 1e-8) && v[j] >= -1e-8 ? max(v[j],0.0) : NaN for j in eachindex(v)]
        plot!(plt,p,yy,color=isstable ? :red : :black,
            linestyle=isstable ? :solid : :dot, 
	    linewidth=isstable ? 2.5 : 2.5,
            label=isstable ? labelstable : labelunstable)
    end
end

#grab the hopf point and determining the min and max of the oscillation

# -----------------------------
# Periodic orbit continuation from the endemic Hopf point
# -----------------------------
hopf_index = findfirst(sp -> sp.type == :hopf, br_endemic.specialpoint)
hopf_index === nothing && error("No Hopf point detected on endemic branch")
println("Hopf point p = ", br_endemic.specialpoint[hopf_index].param)

# The callback receives the collocation solution and its continuation
# context. Extract the two variables independently (not the default :max).
function record_cycle(x, opt; k...)
    orbit = get_periodic_orbit(opt.prob, x, opt.p)
    S = orbit[1, :]
    I = orbit[2, :]
    return (Smin=minimum(S), Smax=maximum(S),
            Imin=minimum(I), Imax=maximum(I),
            period=x[end])
end

opts_po = ContinuationPar(
    ds=0.001, dsmax=0.005, dsmin=1e-6,
    p_min=0.0, p_max=0.30,
    max_steps=500, detect_bifurcation=0,
    nev=3
)

# The stable cycles lie on the low-p side of this Hopf bifurcation.
# BifurcationKit's normal-form branch switch determines the initial
# direction; ds can be negated if it initially moves the wrong way.
br_po = continuation(
    br_endemic, hopf_index, opts_po, Collocation(30, 5);
    nev=3,
    autodiff_nf=true,
    use_normal_form=true,
    record_from_solution=record_cycle
)

println("Computed periodic-orbit points: ", length(br_po.branch.param))
println("Periodic-orbit stability flags: ", unique(br_po.branch.stable))
if any(s -> s === nothing, br_po.branch.stable)
    @warn "Some periodic-orbit stability flags are nothing; green points include unclassified cycles. Floquet stability has not been verified for those points."
end

# Use each collocation solution's recorded extrema; no ODE integration.
cycles = (
    p=collect(br_po.branch.param),
    Smin=collect(br_po.branch.Smin),
    Smax=collect(br_po.branch.Smax),
    Imin=collect(br_po.branch.Imin),
    Imax=collect(br_po.branch.Imax),
    stable=collect(br_po.branch.stable)
)

#plot the diagram here. 

function panel(var, low, high, ylab)
    plt=plot(xlim=(0,1.2),ylim=(0,16),xlabel="ρᵢ W",ylabel=ylab,
        legend=false,grid=false,framestyle=:box,size=(900,360))
    # Exclude mathematically valid but biologically negative equilibria.
    # Endemic I,E become negative above p = 87/95.
    # Disease-free S becomes negative above p = r/ratio = 1.
    draw_branch!(plt,br_endemic,var; p_range=(0.0, 87.0/95.0))
    draw_branch!(plt,br_dfe,var; p_range=(0.0, q.r/q.ratio))
    # Only the stable extinction equilibrium belongs in Region IV.
    # Do not draw its unstable continuation in Regions I–III.
    pext = collect(br_extinct.branch.param)
    vext = collect(getproperty(br_extinct.branch, var))
    sext = collect(br_extinct.branch.stable)
    yext = [sext[j] === true && pext[j] >= q.r/q.ratio - 1e-8 ? max(vext[j],0.0) : NaN for j in eachindex(pext)]
    plot!(plt, pext, yext, color=:red, linestyle=:solid, linewidth=2.5, label="")
    # Show attracting periodic orbits as green dots, as in Figure 2.
    # BifurcationKit may return `nothing` when Floquet stability is
    # not calculated. Never use `nothing` directly in Boolean masks.
    # Include unclassified orbits for visualization, but do not claim
    # they are proven stable.
    valid_range = (cycles.p .>= 0.0) .& (cycles.p .<= pmax)
    good = map(s -> s !== false, cycles.stable) .& valid_range
    scatter!(plt, cycles.p[good], getproperty(cycles,low)[good],
        color=:green, markersize=2.2, markerstrokewidth=0, label="")
    scatter!(plt, cycles.p[good], getproperty(cycles,high)[good],
        color=:green, markersize=2.2, markerstrokewidth=0, label="")
    # Vertical boundaries between the four dynamical regions.
    # Use the numerically detected Hopf point and the two analytic thresholds.
    region_boundaries = (
        br_endemic.specialpoint[hopf_index].param,
        87.0 / 95.0,
        q.r / q.ratio,
    )
    for boundary in region_boundaries
        vline!(plt, [boundary], color=:gray, linestyle=:solid,
               linewidth=2.5, label="")
    end
    for (x,s) in [(0.065,"III"),(0.5,"II"),(0.958,"I"),(1.1,"IV")]
        annotate!(plt,x,12.5,text(s,12,:black))
    end
    return plt
end

pS = panel(:S, :Smin, :Smax, "S")
pI = panel(:I, :Imin, :Imax, "I")

fig = plot(pS, pI,
    layout = (1,2),
    size = (505,337),
    margin = 5Plots.mm
)

# Save vector PDF
savefig(fig, joinpath(@__DIR__, "figure2_reproduction.pdf"))

display(fig)