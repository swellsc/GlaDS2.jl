
save_fig = true
input_dir   = @__DIR__() * "/output/"
output_dir  = @__DIR__() * "/output/"

@load input_dir * "nolake_realtopo.jld2" nx ny xc yc xv yv ϕ h hᵍ Δh Sx Sʷx Sy Sʷy qx qy Qx Qy pʷ t_end_days
curve_pts = [(-178e3, yc[end]), (-183e3, -2323e3), (-187e3, -2334e3), (-195e3, -2341e3), (-205e3, -2347e3), (-239e3, -2360e3), (-249e3, -2363.5e3), (xc[1], -2363.5e3)] 
n_curve = 200
pts_x = [p[1] for p in curve_pts]
pts_y = [p[2] for p in curve_pts]
pts_dist = cumsum([0; [sqrt((pts_x[i+1]-pts_x[i])^2 + (pts_y[i+1]-pts_y[i])^2)
                for i in 1:length(pts_x)-1]])
itp_x = interpolate((pts_dist,), pts_x, Gridded(Linear()))
itp_y = interpolate((pts_dist,), pts_y, Gridded(Linear()))
c_dist = LinRange(0, pts_dist[end], n_curve)
c_x = itp_x.(c_dist)
c_y = itp_y.(c_dist)

@views av_x(A) = 0.5  .* (A[1:end-1, :] .+ A[2:end, :]) 
@views av_y(A) = 0.5  .* (A[:, 1:end-1] .+ A[:, 2:end])

Q_cell = abs.(av_x(Qx)) .+ abs.(av_y(Qy))

fig = Figure(size = (500, 340), fontsize = 14)
ax  = Axis(fig[1, 1], xlabel="x (km)", ylabel="y (km)", aspect=DataAspect())
plt = heatmap!(ax, xc ./ 1e3, yc ./ 1e3, Q_cell .+ NaN .* (H .== 0), colorscale = Makie.pseudolog10)
lines!(ax, c_x/1e3, c_y/1e3, linestyle=:dash, color=:grey, linewidth=1.5)
lake = scatter!(ax, [-183.083], [-2323.387], 
            marker = :utriangle,   # :utriangle = up, :dtriangle = down
            color = :magenta, 
            markersize = 10,   
        )
Colorbar(fig[1, 2], plt, label="Q (m³ s⁻¹)", ticks = ([0, 5, 10, 20, 40, 80], ["0", "5", "10", "20", "40", "80"]), tellheight=false)
Legend(fig[1,1], 
        [lake],             
        ["North Lake"], 
        halign = :left,   
        valign = :top,            
        backgroundcolor = (:white, 0.4),
        labelsize = 11,
        patchsize = (15, 10), 
        patchlabelgap = 3,                
        padding = (4, 4, 4, 4),
        tellwidth = false, 
        tellheight = false,
        margin = (10, 5, 5, 8)  
    )
Label(fig[1, 1, TopLeft()], "b", font = :bold, halign = :left, valign = :top, tellheight = false)


display(fig)

if save_fig
    filename_fig = output_dir * "realtopo_channels_$(t_end_days)days.png"
    if isfile(filename_fig)
        @warn "Figure $filename_fig already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig))
        save(filename_fig, fig)
        println("Saved $filename_fig")
    end  
end