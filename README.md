# The effect of predation on the dynamics of Chronic Wasting Disease in deer code. 

## /code/julia-identifiability-code

Code used to perform a structural identifiability analysis on Eqs. 78-81 in the Discussion. 

- ident_cwd_c_obs.jl performs a structural identifiability analysis of Eqs. 78-81 assuming C is observed. 
- ident_cwd_e_c_obs.jl performs a structural identifiability analysis of Eqs. 78-81 assuming E and C are observed. 
- ident_cwd_s_i_c_obs.jl performs a structural identifiability analysis of Eqs. 78-81 assuming S, I, and C are observed.
- ident_cwd_reparameterization.jl finds a reparameterization of Eqs. 78-81 that is structurally identifiable. 
- ident_cwd_rescaled.jl shows that the reparameterized model is structurally identifiable. 
- z_create_cwd_model.m creates Eqs. 78-81 for the STRIKE-GOLD implementation referenced in the article and can be used to find the scaling symmetry in Eqs. 78-81 or can be used to reparameterize the model to break the identifiability issue. 
- Project.toml and Manifest.toml included for rerunning the code. Julia Version: "1.13.0-rc1"

