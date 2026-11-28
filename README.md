# The effect of predation on the dynamics of Chronic Wasting Disease in deer code. 

## /code/julia-identifiability-code

Code used to perform a structural identifiability analysis on Eqs. 78-81 in the Discussion. 

- ident_cwd_c_obs.jl performs a structural identifiability analysis of Eqs. 78-81 assuming C is observed. 
- ident_cwd_e_c_obs.jl performs a structural identifiability analysis of Eqs. 78-81 assuming E and C are observed. 
- ident_cwd_s_i_c_obs.jl performs a structural identifiability analysis of Eqs. 78-81 assuming S, I, and C are observed.
- ident_cwd_reparameterization.jl finds a reparameterization of Eqs. 78-81 that is structurally identifiable. 
- ident_cwd_rescaled.jl shows that the reparameterized model is structurally identifiable. 
- z_create_cwd_model.m creates Eqs. 78-81 for the STRIKE-GOLD (v4.0) and can be used to find the scaling symmetry in Eqs. 78-81 or can be used to reparameterize the model to break the identifiability issue. 
- Project.toml and Manifest.toml included for rerunning the code. Julia Version: "1.13.0-rc1"

## /code/julia-bifurcation-code

Code used to generate a bifurcation diagram (Figure 2) of Eqs. 7-9. 

- figure2.jl generates a bifurcation diagram of Eqs. 7-9 as a function of \rho_i W. This code was recreated using Chat-GPT 6.2 after an original XPP file was lost. 
- Project.toml and Manifest.toml included for rerunning the code. Julia Version: "1.13.0-rc1"

## /code/maple-code

Code used to confirm symbolic calculations. Maple version: 2022. 

- sharp_and_pastor_hopf_curve.mw finds the Hopf bifurcation curve associated with Eqs. 1-3 (Eq. 14).
- sie_hopf_curve.mw finds the Hopf bifurcation curve associated with Eqs. 7-9 (Eq. 15). 
- sie_ss.mw finds the equilibria of Eqs. 7-9. 
- siew_ss.mw finds the equilibria of Eqs. 42-45. 

## /code/matlab-code

Code used to produce many of the figures in the paper. MATLAB version: 2026a. 

- det_sie_and_hopf.m deterministic simulation of Eq. 7-9 for variable \rho_i W (Figure 3) and plots the different regions of parameter space found through the bifurcation analysis (Figure 1). 
- sie_gillespie.m stochastic simulation of Eq. 7-9 for varied \rho_i W as described in the paper. This script generates Figures 4-7. 
- sie_gillespie_elim_prob.m Calculates the probability of the long-term survival of the disease through repeated stochastic simulation of Eq. 7-9 for varied \rho_i W. This script generates Figure 8. 
- sie_gillespie_delay_control.m stochastic simulation of Eq. 7-9 for varied \rho_i W with wolves introudced after a delay (when the infected animals hit 1/20th of the carrying capacity) instead of at the start of the simulation. This script generates Figures 9, 10. 
- det_siew_sim.m deterministic simulation of Eq. 42-45 for variable omega. This script generates Figure 11. 
- siew_gillespie.m stochastic simulation of Eq. 42-45 for varied omega as described in the paper. This script generates Figures 12.
- siew_gillespie_elim_prob.m Calculates the probability of the long-term survival of the disease through repeated stochastic simulation of Eq. 42-45 for varied omega. This script generates Figure 13.


