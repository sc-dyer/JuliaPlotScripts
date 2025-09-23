
#using AlgebraOfGraphics
using DataFrames
using CSV
# using GLMakie
using CairoMakie
using Clustering
using Distances
using NearestNeighbors
using CurveFit
using Distributions

colourchoice = 2
#colourscheme = ["#FF8CA6","#6D8FFF","#F9C52A","#A9EFA5", "#E6A7FB","#000000","#FF0000","#008000","#0000FF","#4B0082","#FF8C00"]
include("PlotDefaults.jl")


function clusterXY!(zrnMeas::DataFrame, numClust::Integer)
    xyPos = Matrix(zrnMeas[!,r"(mm)"])
    distMat = pairwise(Euclidean(),transpose(xyPos),dims=2)
    
    # xyClust = hclust(distMat,:single)
    # clustIndex = cutree(xyClust,k=numClust)
    # zrnMeas[!,:Cluster] = clustIndex

    xyClust = kmedoids(distMat,numClust)
    zrnMeas[!,:Cluster] = xyClust.assignments

    # xyClust = kmeans(distMat,numClust)
    # zrnMeas[!,:Cluster] = assignments(xyClust)

end

function plotValues(zrnMeas::DataFrame, xVar::String, yVar::String, ax::Axis,fig::Figure,fileName::String;clustIndex::Int=0)
    empty!(ax)
    ax.xlabel = xVar
    ax.ylabel = yVar
    # zrnMeas = dropmissing(zrnMeas)
    if clustIndex == 0
        clustVal = 1
        iClust = filter(:Cluster=>==(clustVal),zrnMeas)
        while nrow(iClust) > 0
            scatter!(iClust[!,Symbol(xVar)],iClust[!,Symbol(yVar)], color =colourscheme[clustVal])
            
            clustVal +=1
            iClust = filter(:Cluster=>==(clustVal),zrnMeas)
        end
    else
        iClust = filter(:Cluster=>==(clustIndex),zrnMeas)
        scatter!(iClust[!,Symbol(xVar)],iClust[!,Symbol(yVar)], color =colourscheme[clustIndex])
    end
    # save("ZrnPlots//"*fileName*".svg",fig)
    
end

function nn_distance(df)
    points = transpose([df[!,"X (mm)"] df[!,"Y (mm)"]])
    kdtree = KDTree(points)
    idxs, dists = knn(kdtree, points, 2)
  
    return [dists[i][1] for i=1:lastindex(dists)]
end

function rangesearch(df,threshold_distance)
    points = transpose([df[!,"X (mm)"] df[!,"Y (mm)"]])
    kdtree = KDTree(points)
    counts = inrangecount(kdtree,points,threshold_distance) .- 1
    return counts
end

function model_icg!(ax,b,start,stop; kwargs...)
    μ = mean([start,stop])
    σ = μ *2/3
    d = Truncated(Normal(μ,σ),start,stop)
    x = rand(d, 200)
    y = x .+ b
    scatter!(ax,x,y;kwargs...)
end

function model_icg!(ax,b,xs; kwargs...)
    y = xs .+ b
    scatter!(ax,xs,y;kwargs...)
end

function model_dcg!(ax,b,start,stop; kwargs...)
    μ = mean([start,stop])
    σ = μ *2/3
    d = Truncated(Normal(μ,σ),start,stop)
    x = rand(d, 200)
    y = sqrt.(x.^2 .+ b)
    scatter!(ax,x,y;kwargs...)
end

function model_dcg!(ax,b,xs; kwargs...)
    y = sqrt.(xs.^2 .+ b)
    scatter!(ax,xs,y;kwargs...)
end
# GLMakie.activate!()
set_theme!(myTheme)

zrnData =  DataFrame(CSV.File(raw"/home/scdyer/Documents/Waterloo/SEM/Zircon CL/ZrnMeasurements/20SD06.csv"))
# zrnData = dropmissing(zrnData)

fig = Figure()
ax = Axis(fig[1,1],aspect=1.0)
# hist!(zrnData[!,"a (μm)"], strokewidth = 1, strokecolor = :black, bins = 20)

# zrnData[!,:nndist] = nn_distance(zrnData)
# zrnData[!,:nncounts] = rangesearch(zrnData,4.0)
# zrnData = dropmissing(zrnData)
# # scatter!(ax,nndist, zrnData[!,"a-a0"])
# # boxplot!(ax,zrnData[!,:nncounts],zrnData[!,"a-a0"])
# clusterXY!(zrnData,6)
# # plotValues(zrnData, "Core Area (μm^2)", "Rim Area (μm^2)",ax,fig,"20SD06_Areas1",clustIndex = 0)
# # plotValues(zrnData, "Co   re Area (μm^2)", "Rim Area (μm^2)",ax,fig,"20SD06_Areas2",clustIndex = 2)
# # plotValues(zrnData, "Core Area (μm^2)", "Rim Area (μm^2)",ax,fig,"20SD06_Areas3",clustIndex = 3)
# # plotValues(zrnData, "Core Area (μm^2)", "Rim Area (μm^2)",ax,fig,"20SD06_Areas4",clustIndex = 4)
# # plotValues(zrnData, "Core Area (μm^2)", "Rim Area (μm^2)",ax,fig,"20SD06_Areas5",clustIndex = 5)
# # plotValues(zrnData, "Core Area (μm^2)", "Rim Area (μm^2)",ax,fig,"20SD06_Areas6",clustIndex = 6)

# plotValues(zrnData, "a0 (μm)", "a-a0",ax,fig,"20SD06_a1",clustIndex = 4)
# plotValues(zrnData, "a0 (μm)", "a-a0",ax,fig,"20SD06_a2",clustIndex = 2)
# plotValues(zrnData, "a0 (μm)", "a-a0",ax,fig,"20SD06_a3",clustIndex = 3)
# plotValues(zrnData, "a0 (μm)", "a-a0",ax,fig,"20SD06_a4",clustIndex = 4)
# plotValues(zrnData, "a0 (μm)", "a-a0",ax,fig,"20SD06_a5",clustIndex = 5)
# plotValues(zrnData, "a0 (μm)", "a-a0",ax,fig,"20SD06_a6",clustIndex = 6)

# # plotValues(zrnData, "a0 (μm)", "a-a0",ax,fig,"20SD06_Areas")
# plotValues(zrnData, "X (mm)", "Y (mm)",ax,fig,"20SD06_XY")

# zrnData2 =  DataFrame(CSV.File(raw"/home/scdyer/Documents/Waterloo/SEM/Zircon CL/ZrnMeasurements/20SD06_reduced.csv"))
# scatter!(zrnData[!,"X (mm)"],zrnData[!,"Y (mm)"],color =colourscheme[2])
# scatter!(zrnData2[!,"X (mm)"],zrnData2[!,"Y (mm)"],color =colourscheme[3])
# text!(zrnData2[!,"X (mm)"],zrnData2[!,"Y (mm)"].+0.2,text=zrnData2[!,:Zircon],align = (:center,:bottom))
# ax.xlabel = "X (mm)"
# ax.ylabel = "Y (mm)"
dropmissing!(zrnData,"Core Area (μm^2)")
lines!(ax,[0,250],[0,250],color=:black,linestyle=:dash)
scatter!(zrnData[!,"a0 (μm)"],zrnData[!,"a (μm)"],markersize =8,strokewidth = 0.5)
text!(ax, 0.05,0.87,text="n = 165",fontsize=24,space = :relative,offset = (4, -2))
xlims!(ax,0,250)
ylims!(ax,0,250)
fit = linear_fit(zrnData[!,"a0 (μm)"],zrnData[!,"a (μm)"])
y_fit = fit[1].+fit[2].*range(0.0,250.0)
lines!(ax,range(0.0,250.0),y_fit,color =colourscheme[4], linestyle =:dashdot)
linestring = "a = "*string(round(fit[2],digits=2))*"a0 + "*string(round(fit[1],digits = 2))
text!(ax, 125,200,text = linestring,fontsize=16,space=:data,color=colourscheme[4])
ax.xlabel = "Zircon core size (a0 (μm))"
ax.ylabel = "Total zircon size (a (μm))"

icg_ax = Axis(fig[1,1],
                title = "Ideal ICG",
                titlesize = 8,
                aspect = 1,
                xticklabelsvisible = false,
                yticklabelsvisible = false,
                xticksize = 4,
                xtickwidth = 1,
                yticksize = 4,
                ytickwidth = 1,
                xminorticksize = 3,
                xminortickwidth = 0.75,
                yminorticksize = 3,
                yminortickwidth = 0.75,
                width =Relative(0.25), 
                height = Relative(0.25),
                halign = 0.8, 
                valign = 0.1, 
                backgroundcolor=:white)

model_icg!(icg_ax,12,zrnData[!,"a0 (μm)"];markersize = 3,strokewidth = 0.1, color =colourscheme[3])
xlims!(icg_ax,0,250)
ylims!(icg_ax,0,250)
lines!(icg_ax,[0,250],[0,250],color=:black,linestyle=:dash, linewidth = 1)

dcg_ax = Axis(fig[1,1],
                title = "Ideal DCG",
                titlesize = 8,
                aspect = 1,
                xticklabelsvisible = false,
                yticklabelsvisible = false,
                xticksize = 4,
                xtickwidth = 1,
                yticksize = 4,
                ytickwidth = 1,
                xminorticksize = 3,
                xminortickwidth = 0.75,
                yminorticksize = 3,
                yminortickwidth = 0.75,
                width =Relative(0.25), 
                height = Relative(0.25),
                halign = 0.55, 
                valign = 0.1, 
                backgroundcolor=:white)

model_dcg!(dcg_ax,5000,zrnData[!,"a0 (μm)"];markersize = 3,strokewidth = 0.1,color = colourscheme[3])
xlims!(dcg_ax,0,250)
ylims!(dcg_ax,0,250)
lines!(dcg_ax,[0,250],[0,250],color=:black,linestyle=:dash, linewidth = 1)

save("ZrnPlots/20SD06_miyazakiplotC.svg",fig)