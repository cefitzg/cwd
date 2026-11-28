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

