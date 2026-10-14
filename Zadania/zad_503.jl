##
using Plots

function T(x,w,n)

    s(a) = min(abs(a-floor(a)),abs(a-ceil(a)))

    f(k) = ((w)^k) * (s(x*(2^k)))
    
    return sum(f(i) for i in 0:n)
end

xs = LinRange(0,1,1000)
plot(xs, T.(xs, 1/2, 6))

##
lens!([0.25, 0.5], [0.5, 0.7], 
    framestyle=:box,
    inset=(1, bbox(0.25,0.5,0.4,0.4))
    )

##
plot(xs, T.(xs, 1/3, 100))
plot(xs, T.(xs, 1/4, 100))
plot(xs, T.(xs, 0.9, 100))
##
@gif for i in 1:100
    xs = LinRange(0,1,1000)
    frame = plot(xs,T.(xs,1/2,i))
end

##
