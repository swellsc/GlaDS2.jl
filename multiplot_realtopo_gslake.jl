
save_figs = true
channelzoom = true
fig_str = channelzoom ? "_channelzoom" : ""
input_dir   = @__DIR__() * "/output/"
output_dir  = @__DIR__() * "/output/"

filename = input_dir * "gslake_realtopo_multiplot.jld2"

@load(filename, xc, yc, xv, yv, ϕᵐ, ϕ, ϕ⁰, h, hᵍ, Δh, Sx, Sʷx, Sy, Sʷy, pʷ, H, ρⁱg, nx, ny, t_end_h, plot_output, plot_times, curve_pts)

fig_heatmaps, fig_lines = multiplot_2d_gslake_along_curve_withzoom(xc, yc, xv, yv, ϕᵐ, ϕ⁰, H, ρⁱg, plot_output, plot_times, curve_pts)
display(fig_heatmaps)
display(fig_lines)


if save_figs
    filename_fig_heatmaps = output_dir * "gslake_realtopo_heatmaps.png"
    filename_fig_lines = output_dir * "gslake_realtopo_lines.png"

    if isfile(filename_fig_heatmaps)
        @warn "Figure $filename_fig_heatmaps already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig_heatmaps))
        save(filename_fig_heatmaps, fig_heatmaps)
        println("Saved $filename_fig_heatmaps")
    end    
    
    if isfile(filename_fig_lines)
        @warn "Figure $filename_fig_lines already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig_lines))
        save(filename_fig_lines, fig_lines)
        println("Saved $filename_fig_lines")
    end
end