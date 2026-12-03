
save_figs = true
input_dir   = @__DIR__() * "/original-glads-comparison/output/"
output_dir  = @__DIR__() * "/output/"


@views function glads_comparison()
    og_glads = matopen(input_dir * "glads2comp_l_mesh6.mat")
    # println(keys(og_glads))
    # ["p_w", "time", "Qy", "x", "h_sheet", "xs", "qy", "N", "phi", "qx", "dx", "ys", "y", "Qx", "Sx", "Sy"]

    xc = vec(read(og_glads, "x"))
    yc = vec(read(og_glads, "y"))
    xv = vec(read(og_glads, "xs"))
    yv = vec(read(og_glads, "ys"))
    # Qx = read(og_glads, "Qx")

    ρʷ  = 1000
    ρⁱ  =  910 
    g   = 9.81
    ρʷg = ρʷ*g
    ρⁱg = ρⁱ*g
    nx, ny = length(xc), length(yc)
    B       = zeros(nx, ny)
    H       = zeros(nx, ny)
    @. B = 200 - xc / 250 + 0*yc'
    @. H = max(- 4.8e-7 * xc^2 + 0.004 * xc + 900, 0) + 0*yc'
    Hvx = vcat(H[1:end-1, :].+H[2:end, :].> 0)   # H mask at xv
    Hvy = hcat(H[:, 1:end-1].+H[:, 2:end].> 0)   # H mask at yv

    ϕᵐ = ρʷg * B         #--> B = ϕᵐ / ρʷg
    ϕ⁰ = ϕᵐ + ρⁱg * H    #--> H = (ϕ⁰ - ϕᵐ) / ρⁱg

    ϕ = read(og_glads, "phi")
    h = read(og_glads, "h_sheet")
    Sx = read(og_glads, "Sx")
    Sy = read(og_glads, "Sy")
    pʷ = read(og_glads, "p_w")

    i = [1, ny ÷ 3, ny ÷ 2, ny ÷ 2 + 1, ny][4]  

    all_times = read(og_glads, "time")
    plot_id = 1
    plot_times = 3600 .* [0, 2, 10, 40, 90, 300] 
    plot_output = Vector{NamedTuple}(undef, length(plot_times))

    max_ff = 1  # max flotation fraction for plotting color scale
    min_ff = 0  # min
    for (ii, ii_t) in enumerate(all_times)
        if plot_id <= length(plot_times) && ii_t == plot_times[plot_id]
            # filter proglacial (empty) values
            @. ϕ[(H == 0)', ii] = NaN
            @. h[(H == 0)', ii] = NaN
            @. Sx[(Hvx == 0)', ii] = NaN
            @. Sy[(Hvy == 0)', ii] = NaN
            @. pʷ[(H == 0)', ii] = NaN
            plot_output[plot_id] = (
                ϕ = ϕ[:, :, ii]',
                h = h[:, :, ii]',
                Sx = Sx[:, :, ii]',
                Sy = Sy[:, :, ii]',
                pʷ = pʷ[:, :, ii]',
            )
            current_max_ff = maximum(filter(!isnan, pʷ[:, :, ii]' ./ (ρⁱg.*H)))
            max_ff = max(current_max_ff, max_ff)
            current_min_ff = minimum(filter(!isnan, pʷ[:, :, ii]' ./ (ρⁱg.*H)))
            min_ff = min(current_min_ff, max_ff)
            plot_id += 1
        end
    end

    fig_heatmaps, fig_lines = multiplot_2d_gslake_glads(xc, yc, xv, ϕᵐ, ϕ⁰, H, ρⁱg, i, plot_output, plot_times, min_ff, max_ff)
    display(fig_heatmaps)
    display(fig_lines)
    return fig_heatmaps, fig_lines
end

fig_heatmaps, fig_lines = glads_comparison()

if save_figs
    filename_fig_heatmaps = output_dir * "gslake_synth_heatmaps_glads.png"
    filename_fig_lines = output_dir * "gslake_synth_lines_glads.png"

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

