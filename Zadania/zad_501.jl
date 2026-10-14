##
using Plots

r(θ) = exp(sin(θ)) - 2*cos(4θ) + (sin((2θ-π)/24))^5

plot(r ,0,24π, proj=:polar, title="Krzywa Motylkowa")

##
@gif for i in 0:240
    plot(θ->r(θ), 0,π*i/10, ylims=(0,5),
    proj=:polar, title="Krzywa Motylkowa", linecolor =:red)
end
##