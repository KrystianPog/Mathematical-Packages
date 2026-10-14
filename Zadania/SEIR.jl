# SEIR

using DifferentialEquations, Plots

function SEIR(du, u, time, args)
    S, E, I, R = u
    args = beta, sigma, gamma
    N = S + E + I + R
    du[1] = -beta*S*I/N
    du[2] = beta*S*I/N - sigma*E
    du[3] = sigma*E - gamma*I
    du[4] = gamma*I
end

u0 = [999, 1, 0, 0]
tspan=(0.0,100.0)
beta = 1.34
sigma = 0.19
gamma = 0.34
args = (beta, sigma, gamma)

prob = ODEProblem(SEIR, u0, tspan, args)

sol = solve(prob,Tsit5())
plot(sol, title = "Model SEIR", lw = 3, label = ["Susceptible (S)" "Exposed (E)" "Infected (I)" "Recovered (R)"],
xlabel = ("Time"), ylabel = ("Number of __ per 100 people"))