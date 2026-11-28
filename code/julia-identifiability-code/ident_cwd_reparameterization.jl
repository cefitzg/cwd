using StructuralIdentifiability

using Logging


Logging.disable_logging(Logging.Info);

cwd_model= @ODEmodel(

    S'(t) = a -S*(b*J+g*E+m),

    J'(t) = S*(b*J+g*E)-J*(m+mu),

    E'(t) = ep*J-tau*E,

    C'(t) = mu*J,

    y1(t) = C(t)


    )

Logging.disable_logging(Logging.BelowMinLevel);

new_ode, new_vars, relations = reparametrize_global(
    cwd_model; loglevel = Logging.Error)

println(new_ode)
println(new_vars)
println(relations)