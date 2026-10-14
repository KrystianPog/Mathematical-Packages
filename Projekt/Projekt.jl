# SYMULACJA POPULACJI LUDZKIEJ

using DifferentialEquations, Plots, LinearAlgebra


## DYSKRETNY MODEL MALTHUSA

n = 35 #liczba iteracji
t0 = 0 #początkowy czas
m0 = 10 #wielkość początkowa populacji
r = 0.2 #wspolczynnik rozrodczości populacji
s = 0.02 #wspolczynnik smiertelności 
K = 1000 #maksymalna wielkość populacji

function growthMalthus(n,t0,m0,r)
    malthus = zeros(n,2)
    malthus[1,1] = t0
    malthus[1,2] = m0
    for i in range(1,n-1)
        malthus[i+1,1] = malthus[i,1] + 1
        malthus[i+1,2] = r*malthus[i,2] + malthus[i,2]
    end
    plot(malthus[:,1],malthus[:,2],label="brak śmiertelności")
end

function growthMalthus_s(n,t0,m0,r,s)
    malthus = zeros(n,2)
    malthus[1,1] = t0
    malthus[1,2] = m0
    for i in range(1,n-1)
        malthus[i+1,1] = malthus[i,1] + 1
        malthus[i+1,2] = (r-s)*malthus[i,2] + malthus[i,2]
    end
    plot!(title=" Model Malthusa",malthus[:,1],malthus[:,2],label="śmiertelność")
end

growthMalthus(n,t0,m0,r)
growthMalthus_s(n,t0,m0,r,s)


## DYSKRETNY MODEL VERHULSTA

n = 50

function growthVerhulst(n,t0,m0,r,K)
    Verhulst = zeros(n,2)
    Verhulst[1,1] = t0
    Verhulst[1,2] = m0
    for i in range(1,n-1)
        Verhulst[i+1,1] = Verhulst[i,1] + 1
        Verhulst[i+1,2] = r*Verhulst[i,2]*(1-Verhulst[i,2]/K) + Verhulst[i,2]
    end
    plot(Verhulst[:,1],Verhulst[:,2],label="brak śmiertelności")
end

function growthVerhulst_s(n,t0,m0,r,s,K)
    Verhulst = zeros(n,2)
    Verhulst[1,1] = t0
    Verhulst[1,2] = m0
    for i in range(1,n-1)
        Verhulst[i+1,1] = Verhulst[i,1] + 1
        Verhulst[i+1,2] = (r-s)*Verhulst[i,2]*(1-Verhulst[i,2]/K) + Verhulst[i,2]
    end
    plot!(title=" Model Verhulsta",Verhulst[:,1],Verhulst[:,2],label="śmiertelność")
end

growthVerhulst(n,t0,m0,r,K)
growthVerhulst_s(n,t0,m0,r,s,K)


## DYSKRETNY MODEL RICKERA

n = 50

function growthRicker(n,t0,m0,r,K)
    Ricker = zeros(n,2)
    Ricker[1,1] = t0
    Ricker[1,2] = m0
    a=1/(1+r)
    b=(1-a)/K
    for i in range(1,n-1)
        Ricker[i+1,1] = Ricker[i,1] + 1
        Ricker[i+1,2] = Ricker[i,2]/(a+b*Ricker[i,2])
    end
    plot(Ricker[:,1],Ricker[:,2],label="brak śmiertelności")
end

function growthRicker_s(n,t0,m0,r,s,K)
    Ricker = zeros(n,2)
    Ricker[1,1] = t0
    Ricker[1,2] = m0
    a=1/(1+(r-s))
    b=(1-a)/K
    for i in range(1,n-1)
        Ricker[i+1,1] = Ricker[i,1] + 1
        Ricker[i+1,2] = Ricker[i,2]/(a+b*Ricker[i,2])
    end
    plot!(title="Model Rickera",Ricker[:,1],Ricker[:,2],label="śmiertelność")
end

growthRicker(n,t0,m0,r,K)
growthRicker_s(n,t0,m0,r,s,K)


## EFEKT ALLEGO

t0 = 0 #początkowy czas
m0 = 20 #wielkość początkowa populacji
r = 1 #wspolczynnik rozrodczości populacji
K = 100 #maksymalna wielkość populacji
A = 40 #pułapka drapieżnictwa 

function allee(du,u,p,t)
    du[1] = r*u[1]*(1-u[1]/K)*(u[1]-A)
   end

   u0 = [m0]
tspan = (t0,0.3)
prob = ODEProblem(allee,u0,tspan)
sol = solve(prob)

plot(sol,vars=(0,1),label="m0<A")

A = 20
prob = ODEProblem(allee,u0,tspan)
sol = solve(prob)

plot!(sol,vars=(0,1),label="m0=A")

A = 19
prob = ODEProblem(allee,u0,tspan)
sol = solve(prob)

plot!(sol,vars=(0,1),label="m0>A",xlabel=false)


## MODEL Z OPÓŹNIENIEM

function delay_model(du,u,h,p,t)
    r,k = p
    hist = h(p, t-tau)[1]
    du[1] = r * u[1] * (1-hist/k)
end

h(p, t) = ones(1)
tau = π
lags = [tau]
r = 0.5; k = 1
p = (r,k)
tspan = (0.0,100.0)
u0 = [0.8]

prob = DDEProblem(delay_model,u0,h,tspan,p; constant_lags=lags)
sol = solve(prob,MethodOfSteps(BS3()))
p1 = plot(sol, title="tau=2πr")

tau = 3
prob = DDEProblem(delay_model,u0,h,tspan,p; constant_lags=lags)
sol = solve(prob,MethodOfSteps(BS3()))
p2 = plot(sol, title="tau<2πr")

tau = 4
prob = DDEProblem(delay_model,u0,h,tspan,p; constant_lags=lags)
sol = solve(prob,MethodOfSteps(BS3()))
p3 = plot(sol, title="tau>2πr")
plotly()
plot(p1,p2,p3,legend=false)


## MACIERZE LESLIEGO

L1=[0.5 0.5 1 0; 0.5 0 0 0; 0 0.5 0 0; 0 0 0.5 0]  #[rozrodczość każdej grupy; przeżywalność 1; przeżywalność 2; przeżywalność 3]
L2=[0.4 1.5 1.3 0; 0.5 0 0 0; 0 0.5 0 0; 0 0 0.5 0]
L3=[0.5 0.2  0.5 0; 0.5 0 0 0; 0 0.5 0 0; 0 0 0.5 0] 
n = [20.0; 10.0; 40.0; 30.0]  #liczebności początkowe

x=LinRange(0,7,8)
function lesliematrix(L::Array{Float64, 2}, n::Array{Float64, 1}, t::Int64)
    return L^t*n
end

a=[]
b=[]
c=[]

for i in range(0,7)
    append!(a, lesliematrix(L1, n, i))
    append!(b, lesliematrix(L2, n, i))
    append!(c, lesliematrix(L3, n, i))
end


##

p1=plot(x,a[1:4:end],title = maximum(real(eigvals(L1)))) #dominującej rzeczywistej wartości własnej
plot!(x,a[2:4:end])
plot!(x,a[3:4:end])
plot!(x,a[4:4:end])

p2=plot(x,b[1:4:end],title = maximum(real(eigvals(L2))))
plot!(x,b[2:4:end])
plot!(x,b[3:4:end])
plot!(x,b[4:4:end])

p3=plot(x,c[1:4:end],title = maximum(real(eigvals(L3))))
plot!(x,c[2:4:end])
plot!(x,c[3:4:end])
plot!(x,c[4:4:end])

plot(p1,p2,p3,legend=false)


##

L=[0.0 2.0; 0.5 0.0]
n = [20.0; 30.0]
x=LinRange(0,10,11)

function lesliematrix(L::Array{Float64, 2}, n::Array{Float64, 1}, t::Int64)
    return L^t*n
end

a=[]
for i in range(0,10)
    append!(a, lesliematrix(L, n, i))
end

plot(x,a[1:2:end],legend=false)
plot!(title="Cykliczne zachowanie macierzy lesliego",x,a[2:2:end])


## LOTKA VOLTERRA

function lotka_volterra(du,u,p,t)
    prey, pred  = u
    birth_prey, mort_prey, birth_pred, mort_pred = p  
    du[1] = birth_prey * prey - mort_prey * prey * pred
    du[2] = mort_prey * mort_pred * prey * pred - birth_pred * pred
end

p = [0.7, 0.5, 0.5, 0.3] #rozrodczosc ofiar/ szansa upolowania/ rozrodczosc drapieznik/ smiertelnosc drapieznik
u0 = [2,3] #ofiara/ drapieznik
tspan=(0.0,40.0)
prob = ODEProblem(lotka_volterra,u0,tspan,p)

sol = solve(prob,Tsit5())
p1=plot(sol)
p2=plot(sol,vars=(1,2))

plotly()
plot(p1,p2,label=["ofiara" "drapieznik" "ilosc drapieznikow od ofiar"])


## UWZGLĘDNIENIE POJEMNOŚCI ŚRODOWISKA

K=10 #pojemność srodowiska ofiar

function lotka_volterra(du,u,p,t)
    prey, pred  = u
    birth_prey, mort_prey, birth_pred, mort_pred = p  
    du[1] = birth_prey * prey * (1 - prey/K) - mort_prey * prey * pred
    du[2] = - birth_pred * pred + mort_prey * mort_pred * prey * pred
end

p = [0.7, 0.5, 0.5, 0.3] #rozrodczosc ofiar/ szansa upolowania/ rozrodczosc drapieznik/ smiertelnosc drapieznik
u0 = [3,3] #ofiara/ drapieznik
tspan=(0.0,100.0)
prob = ODEProblem(lotka_volterra,u0,tspan,p)

sol = solve(prob,Tsit5())
p1=plot(sol)
p2=plot(sol,vars=(1,2))

plotly()
plot(p1,p2,label=["ofiara" "drapieznik" "ilosc drapieznikow od ofiar"])


## UWZGLĘDNIENIE KRYJÓWEK DLA OFIAR

K=10 #kryjówki dla ofiar

function lotka_volterra(du,u,p,t)
    prey, pred  = u
    birth_prey, mort_prey, birth_pred, mort_pred = p  
    du[1] = birth_prey * prey - mort_prey * (prey - K) * pred
    du[2] = -1 * birth_pred * pred + mort_prey * mort_pred * (prey - K) * pred
end

p = [0.7, 0.5, 0.5, 0.3] #rozrodczosc ofiar/ szansa upolowania/ rozrodczosc drapieznik/ smiertelnosc drapieznik
u0 = [2,3] #ofiara/ drapieznik
tspan=(0.0,20.0)
prob = ODEProblem(lotka_volterra,u0,tspan,p)

sol = solve(prob,Tsit5())
p1=plot(sol)
p2=plot(sol,vars=(1,2))

plotly()
plot(p1,p2,label=["ofiara" "drapieznik" "ilosc drapieznikow od ofiar"])


# KONKURENCJA MIĘDZY DWOMA ŚRODOWISKAMI

function func(du,u,p,t)
    N1 , N2  = u
    b1, v12, b2, v21 = p  
    du[1] = b1 * N1 * (1 - N1/K1 - v12 * N2/K2)
    du[2] = b2 * N2 * (1 - N2/K2 - v21 * N1/K1)
end
K1 = 10 #pojemność srodowiska 1
K2 = 10 #pojemność srodowiska 2
p = [2.0, 0.8, 0.6, 0.7] #rozrodczosc 1/ ubytek energii 1 w spotkaniu z 2/ rozrodczosc 2/ ubytek energii 2 w spotkaniu z 1
u0 = [2,3] #ilosc 1/ ilosc 2
tspan=(0.0,60.0)
prob = ODEProblem(func,u0,tspan,p)

sol1 = solve(prob,Tsit5())
p1=plot(sol1)
sol2 =solve(prob)
p2=plot(sol1,vars=(1,2))

plotly()
plot(p1,p2,label=["gatunek1" "gatunek2" "ilosc gatunku2 od gatunku1"])


## DODANIE PASYWNEGO ŚRODOWISKA

function func(du,u,p,t)
    N1 , N2 , N3 = u
    b1, v12, b2, v21, b3 = p  
    du[1] = b1 * N1 * (1 - N1/K1 - v12 * N2/K2)
    du[2] = b2 * N2 * (1 - N2/K2 - v21 * N1/K1)
    du[3] = b3 * N3 * (1 - N3/K3)
end
K1 = 10 #pojemność srodowiska 1
K2 = 10 #pojemność srodowiska 2
K3 = 10 #pojemność srodowiska 3
p = [2.0, 0.8, 0.6, 0.4, 0.2] #rozrodczosc 1/ ubytek 1 w spotkaniu z 2/ rozrodczosc 2/ ubytek 2 w spotkaniu z 1/ rozrodczosc 3
u0 = [2,3,1] #ilosc 1/ ilosc 2
tspan=(0.0,60.0)
prob = ODEProblem(func,u0,tspan,p)

sol = solve(prob,Tsit5())
plot(sol,label=["gatunek1" "gatunek2" "gatunek3"])


## KONKURENCJA MIĘDZY TRZEMA ŚRODOWISKAMI

function func(du,u,p,t)
    N1 , N2 , N3 = u
    b1, v12, v13, b2, v21, v23, b3, v31, v32= p  
    du[1] = b1 * N1 * (1 - N1/K1 - v12 * N2/K2 - v13 * N3/K3)
    du[2] = b2 * N2 * (1 - N2/K2 - v21 * N1/K1 - v23 * N3/K3)
    du[3] = b3 * N3 * (1 - N3/K3 - v31 * N1/K1 - v32 * N2/K2)
end
K1 = 10 #pojemność srodowiska 1
K2 = 10 #pojemność srodowiska 2
K3 = 10 #pojemność srodowiska 3
p = [2.0, 0.8, 0.5, 0.3, 0.8, 0.5, 0.8, 0.5, 0.7] #rozrodczosc 1/ ubytek 1 w spotkaniu z 2/ ubytek 1 w spotkaniu z 3/ rozrodczosc 2/ ubytek 2 w spotkaniu z 1/ ubytek 2 w spotkaniu z 3/ rozrodczosc 3/ ubytek 3 w spotkaniu z 1/ ubytek 3 w spotkaniu z 2
u0 = [5,3,4] #ilosc 1/ ilosc 2
tspan=(0.0,60.0)
prob = ODEProblem(func,u0,tspan,p)

sol = solve(prob,Tsit5())
plotly()
plot(sol,label=["gatunek1" "gatunek2" "gatunek3"])


# SEIR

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


# MODEL COVIDA NA PODSTAWIE SEIR

function SEIR(du, u, args,t)
    S, E, Ia, Is, R, P = u
    b, μ, μp, α1, α2, β1, β2, δ, ψ, ω, σ, γs, γa, ηs, ηa = args
    du[1] = b - (β1*S*P)/(1+α1*P) - (β2*S*(Ia+Is))/(1+α2*(Ia+Is)) + ψ*E - μ*S
    du[2] = (β1*S*P)/(1+α1*P) + (β2*S*(Ia+Is))/(1+α2*(Ia+Is)) - ψ*E - μ*E - ω*E
    du[3] = (1-δ)*ω*E - (μ+σ)*Ia - γa*Ia
    du[4] = δ*ω*E - (μ+σ)*Is - γs*Is
    du[5] = γs*Is + γa*Ia - μ*R
    du[6] = ηa*Ia + ηs*Is - μp*P
end

u0 = [93000.0, 1000.0, 50.0, 50.0, 0.0, 500.0]
tspan=(0.0,200.0)
b=0.00018 #rozrodczosc populacji ludzkiej
μ=0.00004563 #naturalna smiertelnosc
μp=0.1724 #naturalna śmiertelność patogenów w środowisku
α1=0.1 #proporcja interakcji ze środowiskiem zakaźnym
α2=0.1 #proporcja interakcji z osobą zakaźną
β1=0.00414 #szybkość przejścia od S do E z powodu kontaktu z P
β2=0.0115 #szybkość przejścia z S do E z powodu kontaktu z Ia i/lub Is
δ=0.7 #odsetek objawowych osób zakaźnych
ψ=0.0051 #tempo progresji od E z powrotem do S ze względu na silny układ odpornościowy
ω=0.09 #wskaźnik progresji od E do Ia lub Is
σ=0.0018 #śmiertelność z powodu koronawirusa
γs=0.05 #wskaźnik powrotu do zdrowia populacji objawowej
γa=0.0714 #wskaźnik powrotu do zdrowia populacji bezobjawowej
ηs=0.1 #szybkość rozprzestrzeniania się wirusa do środowiska przez objawowe osobniki zakaźne
ηa=0.05 #szybkość rozprzestrzeniania się wirusa do środowiska przez bezobjawowe osoby zakaźne
args = (b, μ, μp, α1, α2, β1, β2, δ, ψ, ω, σ, γs, γa ,ηs, ηa)

prob = ODEProblem(SEIR, u0, tspan, args)

sol = solve(prob)
plotly()
plot(sol, title = "model SEIR COVID-19 w izolowacji",xlabel = ("Dni"), 
label=["podatne" "narażone" "bezobiawowe zakaźnie" "objawowe zakaźne" "wyzdrowiałe" "patogen w środowisku"])