using StructuralIdentifiability


cwd_model= @ODEmodel(

    S'(t) = a -S*(b*J+Et+m),

    J'(t) = S*(b*J+Et)-J*(m+mu),

    Et'(t) = ept*J-tau*Et,

    C'(t) = mu*J,

    y1(t) = C(t)


    )

print(assess_identifiability(cwd_model))