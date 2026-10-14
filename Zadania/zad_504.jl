##
using Plots

im_ln(x,y) = log(x+y*im).im
re_ln(x,y) = log(x+y*im).re

xs = ys = LinRange(-5,5,1000)

plotly()
surface(xs,ys,re_ln)
surface(xs,ys,im_ln)
##
contour(xs,ys,re_ln, fill=true)
contour(xs,ys,im_ln, fill=true)
##
heatmap(xs,ys,re_ln)
heatmap(xs,ys,im_ln)
##