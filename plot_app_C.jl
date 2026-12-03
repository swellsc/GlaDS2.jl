## Fig C1:

save_fig = true

input_dir = @__DIR__() * "/output/"
output_dir = @__DIR__() * "/output/"
filename = "gslake_synth_multiplot.jld2"

@load(input_dir * filename, xc, yc, xv, yv, ϕᵐ, ϕ, ϕ⁰, h, hᵍ, Δh, Sx, Sʷx, Sy, Sʷy, pʷ, H, ρⁱg, nx, ny, i, t_end_h, plot_output, plot_times)

fig_lines = multiplot_logplot_synth(xc, xv, H, i, plot_output, plot_times)
display(fig_lines)


if save_figs
    filename_fig_lines = output_dir * "gslake_synth_logplots.png"
    
    if isfile(filename_fig_lines)
        @warn "Figure $filename_fig_lines already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig_lines))
        save(filename_fig_lines, fig_lines)
        println("Saved $filename_fig_lines")
    end
end

#____________________________________________________________________
## Fig C2:

save_fig = true

input_dir   = @__DIR__() * "/output/"
output_dir  = @__DIR__() * "/output/"
filename = "gslake_realtopo_multiplot.jld2"

@load(input_dir * filename, xc, yc, pʷ, H, ρⁱg, nx, ny, t_end_h, plot_output, plot_times, curve_pts)

fig_heatmaps = multiplot_zoom_realtopo_blisters(xc, yc, H, ρⁱg, plot_output, plot_times, curve_pts)
display(fig_heatmaps)

if save_figs
    filename_fig_heatmaps = output_dir * "gslake_realtopo_zoomblister.png"
    if isfile(filename_fig_heatmaps)
        @warn "Figure $filename_fig_heatmaps already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig_heatmaps))
        save(filename_fig_heatmaps, fig_heatmaps)
        println("Saved $filename_fig_heatmaps")
    end    
end

#____________________________________________________________________
## Fig C3:


input_dir   = @__DIR__() * "/output/"
output_dir  = @__DIR__() * "/output/"
filename    = "gslake_realtopo_multiplot.jld2"

@load(input_dir * filename, xc, yc, xv, yv, ϕᵐ, ϕ, ϕ⁰, h, hᵍ, Δh, Sx, Sʷx, Sy, Sʷy, pʷ, H, ρⁱg, nx, ny, t_end_h, plot_output, plot_times, curve_pts)

fig_lines = multiplot_logplot_realtopo(xc, yc, xv, yv, H, plot_output, plot_times, curve_pts)
display(fig_lines)

if save_figs
    filename_fig_lines = output_dir * "gslake_realtopo_logplots.png"
    if isfile(filename_fig_lines)
        @warn "Figure $filename_fig_lines already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig_lines))
        save(filename_fig_lines, fig_lines)
        println("Saved $filename_fig_lines")
    end
end
