
function plot_2d_HSW(xc, yc, xv, ϕᵐ, ϕ⁰, ϕ, Sx, Sʷx, h, hᵍ, Δh, qxW, Qx, pʷ, H, ρⁱg, i, idi; minband=1e-5)
    fig = Figure(; size=(500, 600))
    axs = (Axis(fig[1, 1], ylabel="ϕ (MPa)"),
           Axis(fig[2, 1], ylabel=rich("h, h", subscript("g"),", Δh (cm)")),
           Axis(fig[3, 1], ylabel=rich("S, S", subscript("w")," (m²)")),
           Axis(fig[4, 1], ylabel= "Q (m³/s)"),
           Axis(fig[5, 1]; xlabel="x (km)", ylabel="y(m)"))#, aspect = DataAspect()))

           Smax_idi = [0.01, 0.01, 3, 7][idi]
           ylims!(axs[3], 0-0.05*Smax_idi, Smax_idi)

    lns = (
        (
            ice = band!(axs[1], xc/1e3, ϕᵐ[:, i]/1e6, ϕ⁰[:, i]/1e6; color=:lightblue, label=rich("ϕ", subscript("0"))), # ice
            phi = lines!(axs[1], xc/1e3, ϕ[:, i]/1e6; color=:blue, label="ϕ"), # water sheet
            bed = band!(axs[1], xc/1e3, (minimum(ϕᵐ[:, i]) .-0.1)/1e6, ϕᵐ[:, i]/1e6; color=:grey, label=rich("ϕ", subscript("m"))), # bedrock
            phi_ref = lines!(axs[1], xc/1e3, zeros(length(xc)); color=:red, alpha=0.0, linewidth=1)
        ),(
            h = lines!(axs[2], xc/1e3, h[:, i]*100, label="h"),
            hg = lines!(axs[2], xc/1e3, hᵍ[:, i]*100, linestyle=:dot, color=:black, label=rich("h", subscript("g"))),
            hband = band!(axs[2], xc/1e3, max.(minband, hᵍ[:, i] .+ h[:, i].*0)*100, (hᵍ[:, i] .+ Δh[:, i])*100 ; color=:grey, alpha=0.4, label="Δh"), # to allow for scalar hᵍ
            h_ref = lines!(axs[2], xc/1e3, zeros(length(xc)); color=:red, alpha=0.0, linewidth=1),
            hʷ_ref = lines!(axs[2], xc/1e3, zeros(length(xc)); color=:red, alpha=0.0, linewidth=1)
        ),(
            Sx = lines!(axs[3], xv/1e3, Sx[:, i], linestyle=:dot, color=:orange, label="S"),
            Sʷx = lines!(axs[3], xv/1e3, Sʷx[:, i], color=:orange, label=rich("S", subscript("w"))),
            S_ref = lines!(axs[3], xv/1e3, zeros(length(xv)); color=:red, alpha=0.0, linewidth=1),
            Sʷ_ref = lines!(axs[3], xv/1e3, zeros(length(xv)); color=:red, alpha=0.0, linewidth=1)
        
        ), (
            qxW = lines!(axs[4], xv/1e3, qxW[:, i], label="Sheet"),
            Qx = lines!(axs[4], xv/1e3, Qx[:, i], color=:orange, label="Channel"),
            Q_ref = lines!(axs[4], xv/1e3, zeros(length(xv)); color=:red, alpha=0.0, linewidth=1),
            qW_ref = lines!(axs[4], xv/1e3, zeros(length(xv)); color=:red, alpha=0.0, linewidth=1)
        
        ),(
            pw = heatmap!(axs[5], xc/1e3, yc, (H.>0) .* pʷ ./ (ρⁱg.*H), colorrange=(0, 1)),
            uplift = contour!(axs[5], xc/1e3, yc, (H.>0) .* pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=:black, linewidth=1),
            section1d = lines!(axs[5], xc/1e3, 0*xc .+ yc[i], linestyle=:dash, color=:red, linewidth=1)
        )
    )
    Legend(fig[1, 2], axs[1])
    Legend(fig[2, 2], axs[2])
    Legend(fig[3, 2], axs[3])
    Legend(fig[4, 2], axs[4])
    Colorbar(fig[5, 2], colorrange=(0, 1), label = rich("p", subscript("w"), " / p", subscript("i")))

    return fig, axs, lns
end

function plot_2d_HSW!(lns, ϕᵐ, ϕ⁰, ϕ, Sx, Sʷx, h, hᵍ, Δh, qxW, Qx, pʷ, H, ρⁱg, i; minband=1e-5)
    lns[1].phi[2] = ϕ[:, i]/1e6
    lns[1].ice[2] = ϕᵐ[:, i]/1e6
    lns[1].ice[3] = ϕ⁰[:, i]/1e6
    lns[2].hband[2] = max.(minband, hᵍ[:, i])*100
    lns[2].hband[3] = (hᵍ[:, i] .+ Δh[:, i])*100
    lns[2].h[2] = h[:, i]*100
    lns[2].hg[2] = hᵍ[:, i]*100
    lns[3].Sx[2] = Sx[:, i]
    lns[3].Sʷx[2] = Sʷx[:, i]
    lns[4].qxW[2] = qxW[:, i]
    lns[4].Qx[2] = Qx[:, i]
    lns[5].pw[3] = (H.>0) .* pʷ ./ (ρⁱg.*H)
    lns[5].uplift[3] = (H.>0) .* pʷ ./ (ρⁱg.*H)
end


function plot_all_main_HSW_overlaid(file_idi_3_sheetonly, file_idi_3, file_idi_2, ref_idi_3_sheetonly, ref_idi_3, ref_idi_2)
    fig = Figure(; size=(1000, 400), fontsize = 14)

        axs = (Axis(fig[1, 1], ylabel="ϕ (MPa)", title="m = 20 mm d⁻¹, sheet only", titlefont = :regular, titlealign=:left),
           Axis(fig[2, 1], xlabel = "x (km)", ylabel=rich("h, h", subscript("g"), " (cm)")),
           Axis(fig[1, 2], title="m = 20 mm d⁻¹", titlefont = :regular, titlealign=:left),
           Axis(fig[2, 2]),
           Axis(fig[3, 2], ylabel=rich("S, S", subscript("w"), " (m²)")),
           Axis(fig[4, 2], xlabel = "x (km)", ylabel= "Q (m³/s)"),
           Axis(fig[1, 3], title="m = 5 mm d⁻¹", titlefont = :regular, titlealign=:left),
           Axis(fig[2, 3]),
           Axis(fig[3, 3]),
           Axis(fig[4, 3], xlabel = "x (km)")
           )

    # remove xticks
    for ax_id in [1; 3:5; 7:9] 
        hidexdecorations!(axs[ax_id], grid = false)
    end

    lw_ref = 1
    color_ref = :red

    lw = 2.5
    color_1 = "#4063D8" # default julia blue
    color_2 = :black

    rowgap!(fig.layout, 2, -25)
    colgap!(fig.layout, 1, 0)

    axs[10].yticks =  WilkinsonTicks(4)


    filenames = [file_idi_3_sheetonly; file_idi_3; file_idi_2]
    file_idis = [3; 3; 2]
    refnames  = [ref_idi_3_sheetonly; ref_idi_3; ref_idi_2]

    # static values
    @load file_idi_2 ϕᵐ ϕ⁰ i xc xv

    for (id, ax_id) in enumerate([1, 3, 7])

        band!(axs[ax_id], xc/1e3, ϕᵐ[:, i]/1e6, ϕ⁰[:, i]/1e6; color=:lightblue, label=rich("ϕ", subscript("0")))
        band!(axs[ax_id], xc/1e3, (minimum(ϕᵐ[:, i]) .-0.1)/1e6, ϕᵐ[:, i]/1e6; color=:grey, label=rich("ϕ", subscript("m")))

        ref = CSV.read(refnames[id], DataFrame)
        x_ref, ϕ_ref = ref.x, ref.phi
        lines!(axs[ax_id], x_ref, ϕ_ref; color=color_ref, linewidth=lw_ref) 

        filename = filenames[id]
        @load filename ϕ
        lines!(axs[ax_id], xc/1e3, ϕ[:, i]/1e6; linestyle=:dot, color=color_1, label="ϕ", linewidth=lw) 
    end
    
    # h, hᵍ
    for (id, ax_id) in enumerate([2, 4, 8])
        ref = CSV.read(refnames[id], DataFrame)
        x_ref, h_ref, hʷ_ref = ref.x, ref.h, ref.hw
        lines!(axs[ax_id], x_ref, h_ref; color=color_ref, linewidth=lw_ref)
        lines!(axs[ax_id], x_ref, hʷ_ref; color=color_ref, linewidth=lw_ref)

        filename = filenames[id]
        @load filename h hᵍ 
        lines!(axs[ax_id], xc/1e3, h[:, i]*100, linestyle=:dot, color=color_1, label="h", linewidth=lw)
        lines!(axs[ax_id], xc/1e3, hᵍ[:, i]*100, linestyle=:dot, color=color_2, label=rich("h", subscript("g")), linewidth=lw)
        ylims!(axs[ax_id], low=0-0.05*10) 
    end

    # S, Sʷ
    for (id, ax_id) in enumerate([5, 9])
        id += 1
        ref = CSV.read(refnames[id], DataFrame)
        x_ref, S_ref, Sʷ_ref = ref.x, ref.S, ref.Sw
        lines!(axs[ax_id], x_ref, S_ref; color=color_ref, linewidth=lw_ref)
        lines!(axs[ax_id], x_ref, Sʷ_ref; color=color_ref, linewidth=lw_ref)

        filename = filenames[id]
        @load filename Sx Sʷx
        lines!(axs[ax_id], xv/1e3, Sx[:, i], linestyle=:dot, color=color_2, label="S", linewidth=lw)
        lines!(axs[ax_id], xv/1e3, Sʷx[:, i], linestyle=:dot, color=color_1, label=rich("S", subscript("w")), linewidth=lw)

        idi = file_idis[id]
        Smax_idi = [0.01, 0.01, 3, 7][idi]
        ylims!(axs[ax_id], 0-0.05*Smax_idi, Smax_idi)
    end

    # Q
    for (id, ax_id) in enumerate([6, 10])
        id += 1
        ref = CSV.read(refnames[id], DataFrame)
        x_ref, Q_ref, qW_ref = ref.x, ref.Q, ref.qW
        lines!(axs[ax_id], x_ref, Q_ref; color=color_ref, linewidth=lw_ref)
        lines!(axs[ax_id], x_ref, qW_ref; color=color_ref, linewidth=lw_ref)

        filename = filenames[id]
        @load filename Qx qxW
        lines!(axs[ax_id], xv/1e3, qxW[:, i], linestyle=:dot, color=color_2, label="Sheet", linewidth=lw)
        lines!(axs[ax_id], xv/1e3, Qx[:, i], linestyle=:dot, color=color_1, label="Channel", linewidth=lw)
    end

    ref_element = LineElement(color = :red, linewidth = lw_ref)
    Legend(fig[4, 1], [ref_element], 
            ["Schoof et al. (2012)\n& Hewitt et al. (2012)"],
            halign = :left,
            valign = :bottom,
            tellwidth = false,
            # margin = (-70, 0, 0, -20), 
            framevisible = false)


    Legend(fig[1, 4], axs[1], halign = :left, tellwidth = true, framevisible = false)
    Legend(fig[2, 4], axs[2], halign = :left, framevisible = false)
    Legend(fig[3, 4], axs[5], halign = :left, framevisible = false)
    Legend(fig[4, 4], axs[6], halign = :left, framevisible = false)

    # m = [1, 5, 20, 40][idi]
    # title = Label(fig[0, 1], "m = $(m) mm d⁻¹\n", fontsize=14, font=:bold, tellwidth=false, tellheight=false, valign = :bottom)

    Label(fig[1, 1, TopLeft()], "a", font = :bold, halign = -0.4, valign = :top, tellheight = false)
    Label(fig[2, 1, TopLeft()], "b", font = :bold, halign = -0.4, valign = :top, tellheight = false)
    Label(fig[3, 1, TopLeft()], "c", font = :bold, halign = -0.4, valign = :top, tellheight = false)
    Label(fig[4, 1, TopLeft()], "d", font = :bold, halign = -0.4, valign = :top, tellheight = false)


    return fig, axs
end


function plot_2d_gslake(xc, yc, xv, ϕᵐ, ϕ⁰, ϕ, Sx, Sʷx, h, hᵍ, Δh, qx, Qx, pʷ, H, ρⁱg, i, t; minband=1e-5)
    # for synthetic topo:
    fig = Figure(; size=(500, 500))
    # for real topo:
    # fig = Figure(; size=(500, 600))

    axs = (Axis(fig[1, 1], ylabel="ϕ (MPa)"),
           Axis(fig[2, 1], ylabel=rich("h, h", subscript("g"), ", Δh (m)")),
           Axis(fig[3, 1], ylabel=rich("S, S", subscript("w"), " (m²)")),
        #    Axis(fig[4, 1], ylabel= "Q (m³/s)"),
           Axis(fig[4, 1]; xlabel="x (km)", ylabel="y (km)", aspect = DataAspect()))
    
    # for synthetic topo:
    rowsize!(fig.layout, 1, Relative(0.2))
    rowsize!(fig.layout, 2, Relative(0.2)) 
    rowsize!(fig.layout, 3, Relative(0.2)) 
    rowsize!(fig.layout, 4, Relative(0.4))

    # for real topo:
    # rowsize!(fig.layout, 1, Relative(0.15))
    # rowsize!(fig.layout, 2, Relative(0.15)) 
    # rowsize!(fig.layout, 3, Relative(0.15)) 
    # rowsize!(fig.layout, 4, Relative(0.55))

    lw = 2.5
    Scolor = RGBf(0.9, 0.6, 0.3)


    lns = (
        (
            ice = band!(axs[1], xc/1e3, ϕᵐ[:, i]/1e6, ϕ⁰[:, i]/1e6; color=:lightblue, label=rich("ϕ", subscript("0"))), # ice
            phi = lines!(axs[1], xc/1e3, ϕ[:, i]/1e6; linewidth=lw, color=:blue, label="ϕ"), # water sheet
            bed = band!(axs[1], xc/1e3, (minimum(ϕᵐ[:, i]) .-0.1)/1e6, ϕᵐ[:, i]/1e6; color=:gray, label=rich("ϕ", subscript("m"))), # bedrock
        ),(
            h = lines!(axs[2], xc/1e3, h[:, i], linewidth=lw, label="h"),
            hg = lines!(axs[2], xc/1e3, hᵍ[:, i], linewidth=lw, linestyle=:dot, color=:black, label=rich("h", subscript("g"))),
            hband = band!(axs[2], xc/1e3, max.(minband, hᵍ[:, i] .+ h[:, i].*0), (hᵍ[:, i] .+ Δh[:, i]) ; color=:grey, alpha=0.4, label="Δh") # to allow for scalar hᵍ
        ),(
            Sx = lines!(axs[3], xv/1e3, Sx[:, i], linewidth=lw, linestyle=:dot, color=Scolor, label="S"),
            Sʷx = lines!(axs[3], xv/1e3, Sʷx[:, i], linewidth=lw, color=Scolor, label=rich("S", subscript("w")))
        
        ),(
            pw = heatmap!(axs[4], xc/1e3, yc/1e3, (H.>0) .* pʷ ./ (ρⁱg.*H), colorrange=(0, 1)),
            uplift = contour!(axs[4], xc/1e3, yc/1e3, (H.>0) .* pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=:black, linewidth=1.5),
            section1d = lines!(axs[4], xc/1e3, 0*xc .+ yc[i]/1e3, linestyle=:dash, color=:red, linewidth=1.5),
        )
    )
    Legend(fig[1, 2], axs[1])
    Legend(fig[2, 2], axs[2])
    Legend(fig[3, 2], axs[3])
    # Legend(fig[4, 2], axs[4])
    Colorbar(fig[4, 2], colorrange=(0, 1), label = rich("p", subscript("w"), " / p", subscript("i")))

    title = Label(fig[0, :], "t = $(Int(round(t/3600))) hours", fontsize=16, font=:bold)

    return fig, axs, lns, title
end

function plot_2d_gslake!(lns, title, ϕᵐ, ϕ⁰, ϕ, Sx, Sʷx, h, hᵍ, Δh, qx, Qx, pʷ, H, ρⁱg, i, t; minband=1e-5)
    lns[1].phi[2] = ϕ[:, i]/1e6
    lns[1].ice[2] = ϕᵐ[:, i]/1e6
    lns[1].ice[3] = ϕ⁰[:, i]/1e6
    lns[2].hband[2] = max.(minband, hᵍ[:, i])
    lns[2].hband[3] = (hᵍ[:, i] .+ Δh[:, i])
    lns[2].h[2] = h[:, i]
    lns[2].hg[2] = hᵍ[:, i]
    lns[3].Sx[2] = Sx[:, i]
    lns[3].Sʷx[2] = Sʷx[:, i]
    lns[4].pw[3] = (H.>0) .* pʷ ./ (ρⁱg.*H)
    lns[4].uplift[3] = (H.>0) .* pʷ ./ (ρⁱg.*H)
    title.text[] = "t = $(Int(round(t/3600))) hours"
end


function plot_2d_gslake_along_curve(xc, yc, xv, yv, ϕᵐ, ϕ⁰, ϕ, Sx, Sʷx, Sy, Sʷy, h, hᵍ, Δh, qxW, Qx, pʷ, H, ρⁱg, t, curve_pts; minband=1e-5)
    # for synthetic topo:
    # fig = Figure(; size=(500, 500))
    # for real topo:
    fig = Figure(; size=(500, 600))

    axs = (Axis(fig[1, 1], ylabel="ϕ (MPa)"),
           Axis(fig[2, 1], ylabel=rich("h, h", subscript("g"), ", Δh (m)"), yscale=[identity, log10][1]),
           Axis(fig[3, 1], ylabel=rich("S, S", subscript("w"), " (m²)"), xlabel= "distance (km)"),
        #   Axis(fig[4, 1], ylabel= "Q (m³/s)"),
           Axis(fig[4, 1]; xlabel="x (km)", ylabel="y (km)", aspect = DataAspect()))
    
    # for synthetic topo:
    # rowsize!(fig.layout, 1, Relative(0.2))
    # rowsize!(fig.layout, 2, Relative(0.2)) 
    # rowsize!(fig.layout, 3, Relative(0.2)) 
    # rowsize!(fig.layout, 4, Relative(0.4))

    # for real topo:
    rowsize!(fig.layout, 1, Relative(0.15))
    rowsize!(fig.layout, 2, Relative(0.15)) 
    rowsize!(fig.layout, 3, Relative(0.15)) 
    rowsize!(fig.layout, 4, Relative(0.55))

    lw = 2.5
    Scolor = RGBf(0.9, 0.6, 0.3)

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

    itp_ϕ = interpolate((xc, yc), ϕ, Gridded(Linear()))
    c_ϕ = [itp_ϕ(x, y) for (x, y) in zip(c_x, c_y)]

    itp_ϕᵐ = interpolate((xc, yc), ϕᵐ, Gridded(Linear()))
    c_ϕᵐ = [itp_ϕᵐ(x, y) for (x, y) in zip(c_x, c_y)]

    itp_ϕ⁰ = interpolate((xc, yc), ϕ⁰, Gridded(Linear()))
    c_ϕ⁰ = [itp_ϕ⁰(x, y) for (x, y) in zip(c_x, c_y)]

    itp_h = interpolate((xc, yc), h, Gridded(Linear()))
    c_h = [itp_h(x, y) for (x, y) in zip(c_x, c_y)]

    itp_hᵍ = interpolate((xc, yc), hᵍ, Gridded(Linear()))
    c_hᵍ = [itp_hᵍ(x, y) for (x, y) in zip(c_x, c_y)]

    itp_Δh = interpolate((xc, yc), Δh, Gridded(Linear()))
    c_Δh = [itp_Δh(x, y) for (x, y) in zip(c_x, c_y)]

    itp_Sx = interpolate((xv, yc), Sx, Gridded(Linear()))
    itp_Sy = interpolate((xc, yv), Sy, Gridded(Linear()))
    itp_Sʷx = interpolate((xv, yc), Sʷx, Gridded(Linear()))
    itp_Sʷy = interpolate((xc, yv), Sʷy, Gridded(Linear()))

    c_Sx = [itp_Sx(x, y) for (x, y) in zip(c_x, c_y)]
    c_Sy = [itp_Sy(x, y) for (x, y) in zip(c_x, c_y)]
    c_Sʷx = [itp_Sʷx(x, y) for (x, y) in zip(c_x, c_y)]
    c_Sʷy = [itp_Sʷy(x, y) for (x, y) in zip(c_x, c_y)]

    # tangent vectors from finite differences of the curve
    c_dx = diff(c_x)
    c_dy = diff(c_y)
    c_ds = sqrt.(c_dx.^2 .+ c_dy.^2)
    c_tg_x = c_dx ./ c_ds
    c_tg_y = c_dy ./ c_ds

    # dot product with tangent — gives scalar S along curve
    # note: diff gives n-1 points, so repeat last one
    c_S = [abs.(c_tg_x); abs.(c_tg_x[end])] .* c_Sx .+ [abs.(c_tg_y); abs.(c_tg_y[end])] .* c_Sy
    c_Sʷ = [abs.(c_tg_x); abs(c_tg_x[end])] .* c_Sʷx .+ [abs.(c_tg_y); abs(c_tg_y[end])] .* c_Sʷy
    

    lns = (
        (
            ice = band!(axs[1], c_dist/1e3, c_ϕᵐ/1e6, c_ϕ⁰/1e6; color=:lightblue, label=rich("ϕ", subscript("0"))), # ice
            phi = lines!(axs[1], c_dist/1e3, c_ϕ/1e6; linewidth=lw, color=:blue, label="ϕ"), # water sheet
            bed = band!(axs[1], c_dist/1e3, (minimum(c_ϕᵐ) .-0.1)/1e6, c_ϕᵐ/1e6; color=:gray, label=rich("ϕ", subscript("m"))), # bedrock
        ),(
            h = lines!(axs[2], c_dist/1e3, c_h, linewidth=lw, label="h"),
            hg = lines!(axs[2], c_dist/1e3, c_hᵍ, linewidth=lw, linestyle=:dot, color=:black, label=rich("h", subscript("g"))),
            hband = band!(axs[2], c_dist/1e3, max.(minband, c_hᵍ), (c_hᵍ .+ c_Δh) ; color=:grey, alpha=0.4, label="Δh") # to allow for scalar hᵍ
        ),(
            S = lines!(axs[3], c_dist/1e3, c_S, linewidth=lw, linestyle=:dot, color=Scolor, label="S"),
            Sʷ = lines!(axs[3], c_dist/1e3, c_Sʷ, linewidth=lw, color=Scolor, label=rich("S", subscript("w")))
        
        ),(
        #     qxW = lines!(axs[4], xv/1e3, qxW[:, i], label="Sheet"),
        #     Qx = lines!(axs[4], xv/1e3, Qx[:, i], color=:orange, label="Channel")
        
        # ),(
            pw = heatmap!(axs[4], xc/1e3, yc/1e3, (H.>0) .* pʷ ./ (ρⁱg.*H), colorrange=(0, 1)),
            uplift = contour!(axs[4], xc/1e3, yc/1e3, (H.>0) .* pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=:black, linewidth=1.5),
            fsf = contour!(axs[4], xc/1e3, yc/1e3, pʷ; levels=[0+1e-6], color=:white, linewidth=1.5),
            section1d = lines!(axs[4], c_x/1e3, c_y/1e3, linestyle=:dash, color=:red, linewidth=1.5),
        )
    )
    Legend(fig[1, 2], axs[1])
    Legend(fig[2, 2], axs[2])
    Legend(fig[3, 2], axs[3])
    # Legend(fig[4, 2], axs[4])
    Colorbar(fig[4, 2], colorrange=(0, 1), label = rich("p", subscript("w"), " / p", subscript("i")))

    title = Label(fig[0, :], "t = $(Int(round(t/3600))) hours", fontsize=16, font=:bold)

    return fig, axs, lns, title, c_x, c_y
end

function plot_2d_gslake_along_curve!(lns, title, xc, yc, xv, yv, ϕᵐ, ϕ⁰, ϕ, Sx, Sʷx, Sy, Sʷy, h, hᵍ, Δh, qxW, Qx, pʷ, H, ρⁱg, t, c_x, c_y; minband=1e-5)

    itp_ϕ = interpolate((xc, yc), ϕ, Gridded(Linear()))
    c_ϕ = [itp_ϕ(x, y) for (x, y) in zip(c_x, c_y)]

    itp_ϕᵐ = interpolate((xc, yc), ϕᵐ, Gridded(Linear()))
    c_ϕᵐ = [itp_ϕᵐ(x, y) for (x, y) in zip(c_x, c_y)]

    itp_ϕ⁰ = interpolate((xc, yc), ϕ⁰, Gridded(Linear()))
    c_ϕ⁰ = [itp_ϕ⁰(x, y) for (x, y) in zip(c_x, c_y)]

    itp_h = interpolate((xc, yc), h, Gridded(Linear()))
    c_h = [itp_h(x, y) for (x, y) in zip(c_x, c_y)]

    itp_hᵍ = interpolate((xc, yc), hᵍ, Gridded(Linear()))
    c_hᵍ = [itp_hᵍ(x, y) for (x, y) in zip(c_x, c_y)]

    itp_Δh = interpolate((xc, yc), Δh, Gridded(Linear()))
    c_Δh = [itp_Δh(x, y) for (x, y) in zip(c_x, c_y)]

    itp_Sx = interpolate((xv, yc), Sx, Gridded(Linear()))
    itp_Sy = interpolate((xc, yv), Sy, Gridded(Linear()))
    itp_Sʷx = interpolate((xv, yc), Sʷx, Gridded(Linear()))
    itp_Sʷy = interpolate((xc, yv), Sʷy, Gridded(Linear()))

    c_Sx = [itp_Sx(x, y) for (x, y) in zip(c_x, c_y)]
    c_Sy = [itp_Sy(x, y) for (x, y) in zip(c_x, c_y)]
    c_Sʷx = [itp_Sʷx(x, y) for (x, y) in zip(c_x, c_y)]
    c_Sʷy = [itp_Sʷy(x, y) for (x, y) in zip(c_x, c_y)]
    
    c_dx = diff(c_x)
    c_dy = diff(c_y)
    c_ds = sqrt.(c_dx.^2 .+ c_dy.^2)
    c_tg_x = c_dx ./ c_ds
    c_tg_y = c_dy ./ c_ds

    c_S = [abs.(c_tg_x); abs(c_tg_x[end])] .* c_Sx .+ [abs.(c_tg_y); abs(c_tg_y[end])] .* c_Sy
    c_Sʷ = [abs.(c_tg_x); abs(c_tg_x[end])] .* c_Sʷx .+ [abs.(c_tg_y); abs(c_tg_y[end])] .* c_Sʷy
    

    lns[1].phi[2] = c_ϕ/1e6
    lns[1].ice[2] = c_ϕᵐ/1e6
    lns[1].ice[3] = c_ϕ⁰/1e6
    lns[2].hband[2] = max.(minband, c_hᵍ)
    lns[2].hband[3] = (c_hᵍ .+ c_Δh)
    lns[2].h[2] = c_h
    lns[2].hg[2] = c_hᵍ
    lns[3].S[2] = c_S
    lns[3].Sʷ[2] = c_Sʷ
    # lns[4].qxW[2] = qxW[:, i]
    # lns[4].Qx[2] = Qx[:, i]
    lns[4].pw[3] = (H.>0) .* pʷ ./ (ρⁱg.*H)
    lns[4].uplift[3] = (H.>0) .* pʷ ./ (ρⁱg.*H)
    lns[4].fsf[3] = pʷ
    title.text[] = "t = $(Int(round(t/3600))) hours"
end



function multiplot_2d_gslake_along_curve_withzoom(xc, yc, xv, yv, ϕᵐ, ϕ⁰, H, ρⁱg, plot_output, plot_times, curve_pts; minband=1e-5)

    # plotting curve calculations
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

    itp_ϕᵐ = interpolate((xc, yc), ϕᵐ, Gridded(Linear()))
    c_ϕᵐ = [itp_ϕᵐ(x, y) for (x, y) in zip(c_x, c_y)]

    itp_ϕ⁰ = interpolate((xc, yc), ϕ⁰, Gridded(Linear()))
    c_ϕ⁰ = [itp_ϕ⁰(x, y) for (x, y) in zip(c_x, c_y)]

    itp_H = interpolate((xc, yc), H, Gridded(Linear()))
    c_H = [itp_H(x, y) for (x, y) in zip(c_x, c_y)]

    lw = 2.5
    color_gradient = cgrad([
        "#002B36",  # L* ≈ 16  dark teal (end)
        "#00697A",  # L* ≈ 40  deep teal
        "#2FB5A0",  # L* ≈ 66  bright teal
        "#5CD6C8",  # L* ≈ 79  blue-ish mint
        "#F2C100",  # L* ≈ 81  yellow (center)
        "#FF9100",  # L* ≈ 70  orange
        "#E05A00",  # L* ≈ 55  deep orange
        "#8A3300",  # L* ≈ 32  burnt orange
    ])
    COLORS = [color_gradient[i_color] for i_color in range(0.0, 1.0, length=length(plot_times))]


    fig_heatmaps = Figure(size = (1000, 550), fontsize=14)
    fig_lines = Figure(size = (1000, 600), fontsize=14)
    axs_lines   = [Axis(fig_lines[1, 1], ylabel= "ϕ (MPa)", xticks=0:20:140, xminorticksvisible = true,),
                   Axis(fig_lines[2, 1], ylabel= rich("h, h", subscript("g"), ", Δh (m)"), yscale=[identity, log10][1], xticks=0:20:140, xminorticksvisible = true,),
                   Axis(fig_lines[3, 1], ylabel= rich("S, S", subscript("w"), " (m²)"), xlabel= "distance (km)", xticks=0:20:140, xminorticksvisible = true,)]
            
    ylims!(axs_lines[2], -0.5, 9 + 0.5)
    # for channel zoom:
    ylims!(axs_lines[3], -0.001, 0.016)

    # static potentials
    band!(axs_lines[1], c_dist/1e3, c_ϕᵐ/1e6, c_ϕ⁰/1e6; color=:lightblue, alpha=0.7, label=rich("ϕ", subscript("0")))
    band!(axs_lines[1], c_dist/1e3, (minimum(c_ϕᵐ) .-0.1)/1e6, c_ϕᵐ/1e6; color=:gray, label=rich("ϕ", subscript("m")))
    
    lake_x, lake_y = -183083, -2323387
    lake_c_dist = c_dist[argmin(@. (c_x - lake_x)^2 + (c_y - lake_y)^2)]
    
    vlines!(axs_lines[1], lake_c_dist/1e3, color = :magenta, linewidth = 1.5)
    vlines!(axs_lines[2], lake_c_dist/1e3, color = :magenta, linewidth = 1.5)
    vlines!(axs_lines[3], lake_c_dist/1e3, color = :magenta, linewidth = 1.5)
    id_ter = findlast(>(5e-2), c_H)
    c_dist_ter = c_dist[id_ter]
    vlines!(axs_lines[1], c_dist_ter/1e3, color = :magenta, linestyle = :dash, linewidth = 1.5)
    vlines!(axs_lines[2], c_dist_ter/1e3, color = :magenta, linestyle = :dash, linewidth = 1.5)
    vlines!(axs_lines[3], c_dist_ter/1e3, color = :magenta, linestyle = :dash, linewidth = 1.5)


    lake = nothing
    # time-varying variables
    for (id, (time, output)) in enumerate(zip(plot_times, plot_output))
        row, col = divrem(id - 1, 3)
        ax_heatmaps = Axis(fig_heatmaps[row + 1, col + 1], title = "t = $(Int(round(time/3600))) h", xlabel="x (km)", ylabel="y (km)", aspect = DataAspect())
        if id < 4; hidexdecorations!(ax_heatmaps, grid = false); end
        if id != 1 && id != 4; hideydecorations!(ax_heatmaps, grid = false); end
        heatmap!(ax_heatmaps, xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H), colorrange=(0, 1))
        lines!(ax_heatmaps, c_x/1e3, c_y/1e3, linestyle=:dash, color=:grey, linewidth=1.5)
        lake = scatter!(ax_heatmaps, [-183.083], [-2323.387], 
            marker = :utriangle,   # :utriangle = up, :dtriangle = down
            color = :magenta, 
            markersize = 10,   
        )
        contour!(ax_heatmaps, xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=:black, linewidth=1.5)
        contour!(ax_heatmaps, xc/1e3, yc/1e3, output.pʷ; levels=[0+1e-6], color=:white, linewidth=1.5)
        

        itp_ϕ = interpolate((xc, yc), output.ϕ, Gridded(Linear()))
        c_ϕ = [itp_ϕ(x, y) for (x, y) in zip(c_x, c_y)]

        itp_h = interpolate((xc, yc), output.h, Gridded(Linear()))
        c_h = [itp_h(x, y) for (x, y) in zip(c_x, c_y)]

        itp_hᵍ = interpolate((xc, yc), output.hᵍ, Gridded(Linear()))
        c_hᵍ = [itp_hᵍ(x, y) for (x, y) in zip(c_x, c_y)]

        itp_Δh = interpolate((xc, yc), output.Δh, Gridded(Linear()))
        c_Δh = [itp_Δh(x, y) for (x, y) in zip(c_x, c_y)]

        itp_Sx = interpolate((xv, yc), output.Sx, Gridded(Linear()))
        itp_Sy = interpolate((xc, yv), output.Sy, Gridded(Linear()))
        itp_Sʷx = interpolate((xv, yc), output.Sʷx, Gridded(Linear()))
        itp_Sʷy = interpolate((xc, yv), output.Sʷy, Gridded(Linear()))

        c_Sx = [itp_Sx(x, y) for (x, y) in zip(c_x, c_y)]
        c_Sy = [itp_Sy(x, y) for (x, y) in zip(c_x, c_y)]
        c_Sʷx = [itp_Sʷx(x, y) for (x, y) in zip(c_x, c_y)]
        c_Sʷy = [itp_Sʷy(x, y) for (x, y) in zip(c_x, c_y)]

        c_dx = diff(c_x)
        c_dy = diff(c_y)
        c_ds = sqrt.(c_dx.^2 .+ c_dy.^2)
        c_tg_x = c_dx ./ c_ds
        c_tg_y = c_dy ./ c_ds

        c_S = [abs.(c_tg_x); abs(c_tg_x[end])] .* c_Sx .+ [abs.(c_tg_y); abs(c_tg_y[end])] .* c_Sy
        c_Sʷ = [abs.(c_tg_x); abs(c_tg_x[end])] .* c_Sʷx .+ [abs.(c_tg_y); abs(c_tg_y[end])] .* c_Sʷy


        lines!(axs_lines[1], c_dist/1e3, c_ϕ/1e6; linewidth=lw, color=COLORS[id], label="ϕ") # water sheet
        lines!(axs_lines[2], c_dist/1e3, c_h, linewidth=lw, color=COLORS[id], label="h")
        lines!(axs_lines[2], c_dist/1e3, c_hᵍ, linewidth=lw, linestyle=:dot, color=COLORS[id], label=rich("h", subscript("g")))
        band!(axs_lines[2], c_dist/1e3, max.(minband, c_hᵍ), (c_hᵍ .+ c_Δh) ; color=COLORS[id], alpha=0.15, label="Δh") # to allow for scalar hᵍ
        lines!(axs_lines[3], c_dist/1e3, c_S, linewidth=lw, linestyle=:dot, color=COLORS[id], label="S")
        lines!(axs_lines[3], c_dist/1e3, c_Sʷ, linewidth=lw, color=COLORS[id], label=rich("S", subscript("w")))

    end
    Colorbar(fig_heatmaps[2, 4]; colormap = :viridis, colorrange=(0, 1), label = rich("p", subscript("w"), " / p", subscript("i")))
    
    Legend(fig_heatmaps[1,1], 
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

    h_zoom_xlims = (112, 118.5)
    h_zoom_ylims = (0, 0.2)

    h_box_x = [h_zoom_xlims[1], h_zoom_xlims[2], h_zoom_xlims[2], h_zoom_xlims[1], h_zoom_xlims[1]]
    h_box_y = [h_zoom_ylims[1], h_zoom_ylims[1], h_zoom_ylims[2], h_zoom_ylims[2], h_zoom_ylims[1]]
    lines!(axs_lines[2], h_box_x, h_box_y, color=:black, linewidth=1.5)

    h_inset_bbox = BBox(500, 750, 300, 370)
    Box(fig_lines, bbox = h_inset_bbox, color = (:white, 0.8), strokewidth = 0)
    ax_h_inset = Axis(fig_lines, bbox = h_inset_bbox)

    vlines!(ax_h_inset, c_dist_ter/1e3, color = :magenta, linestyle = :dash, linewidth = 1.5)

    for (id, (time, output)) in enumerate(zip(plot_times, plot_output))
        itp_h = interpolate((xc, yc), output.h, Gridded(Linear()))
        c_h = [itp_h(x, y) for (x, y) in zip(c_x, c_y)]

        itp_hᵍ = interpolate((xc, yc), output.hᵍ, Gridded(Linear()))
        c_hᵍ = [itp_hᵍ(x, y) for (x, y) in zip(c_x, c_y)]

        itp_Δh = interpolate((xc, yc), output.Δh, Gridded(Linear()))
        c_Δh = [itp_Δh(x, y) for (x, y) in zip(c_x, c_y)]

        lines!(ax_h_inset, c_dist/1e3, c_h, linewidth=lw, color=COLORS[id], label="h")
        lines!(ax_h_inset, c_dist/1e3, c_hᵍ, linewidth=lw, linestyle=:dot, color=COLORS[id], label=rich("h", subscript("g")))
        band!(ax_h_inset, c_dist/1e3, max.(minband, c_hᵍ), (c_hᵍ .+ c_Δh) ; color=COLORS[id], alpha=0.15, label="Δh") # to allow for scalar hᵍ
        # lines!(axs_lines[3], c_dist/1e3, c_S, linewidth=lw, linestyle=:dot, color=COLORS[id], label="S")
        # lines!(axs_lines[3], c_dist/1e3, c_Sʷ, linewidth=lw, color=COLORS[id], label=rich("S", subscript("w")))

    end

    xlims!(ax_h_inset, h_zoom_xlims)
    ylims!(ax_h_inset, h_zoom_ylims)

    # inset zoom lines
    lines!(axs_lines[2], 
        [h_zoom_xlims[1], 64], [h_zoom_ylims[1], 3.1],
        color = :gray, linewidth = 1
    )
    lines!(axs_lines[2], 
        [h_zoom_xlims[2], 107.6], [h_zoom_ylims[2], 7.8], 
        color = :gray, linewidth = 1
    )



    # subplot style legends 
    Legend(fig_lines[1, 1],
        [PolyElement(color=(:lightblue,0.7)),
         LineElement(color=:black, linestyle=:solid),
         PolyElement(color=(:gray))],
        [rich("ϕ", subscript("0")), "ϕ", rich("ϕ", subscript("m"))],
        framevisible = true,
        backgroundcolor      = (:white, 0.9),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[2, 1],
        [LineElement(color=:black, linestyle=:solid),
         LineElement(color=:black, linestyle=:dot),
         PolyElement(color=(:black,0.18))],
        ["h", rich("h", subscript("g")), "Δh"],
        framevisible = true,
        backgroundcolor      = (:white, 0.9),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[3, 1],
        [LineElement(color=:black, linestyle=:solid),
            LineElement(color=:black, linestyle=:dot)],
        [rich("S", subscript("w")), "S"],
        framevisible = true,
        backgroundcolor      = (:white, 0.9),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[1, 1],
        [LineElement(color=:magenta), LineElement(color=:magenta, linestyle = :dash)],
        ["North Lake", "Glacier terminus"],
        framevisible = true,
        halign = :right,   
        valign = :top,            
        backgroundcolor = (:white, 0.9),
        labelsize = 11,
        patchsize = (15, 10), 
        patchlabelgap = 3,                
        padding = (4, 4, 4, 4),
        tellwidth = false, 
        tellheight = false,
        margin = (5, 60, 5, 5)) 

    # all-subplot time legend
    Legend(fig_lines[1:3, 2],
        [LineElement(color=COLORS[id], linewidth=3) for id in eachindex(plot_times)],
        ["t = $(Int(round(t/3600, digits=1))) h" for t in plot_times],
        framevisible = false,
        tellheight   = false)


    Label(fig_heatmaps[1, 1, TopLeft()], "a", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[1, 1, TopLeft()], "b", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[2, 1, TopLeft()], "c", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[3, 1, TopLeft()], "d", font = :bold, halign = :left, valign = :top, tellheight = false)



    return fig_heatmaps, fig_lines

end


function multiplot_2d_gslake_withzoom(xc, yc, xv, yv, ϕᵐ, ϕ⁰, H, ρⁱg, i, plot_output, plot_times; minband=1e-5)

    lw = 2.5
    color_gradient = cgrad([
        "#002B36",  # L* ≈ 16  dark teal (end)
        "#00697A",  # L* ≈ 40  deep teal
        "#2FB5A0",  # L* ≈ 66  bright teal
        "#5CD6C8",  # L* ≈ 79  blue-ish mint
        "#F2C100",  # L* ≈ 81  yellow (center)
        "#FF9100",  # L* ≈ 70  orange
        "#E05A00",  # L* ≈ 55  deep orange
        "#8A3300",  # L* ≈ 32  burnt orange
    ])
    COLORS = [color_gradient[i_color] for i_color in range(0.0, 1.0, length=length(plot_times))]

    fig_heatmaps = Figure(size = (1000, 300), fontsize=14)
    fig_lines = Figure(size = (1000, 600), fontsize=14)
    axs_lines   = [Axis(fig_lines[1, 1], ylabel= "ϕ (MPa)", xticks = 0:10:50, xminorticksvisible=true),
                   Axis(fig_lines[2, 1], ylabel= rich("h, h", subscript("g"), ", Δh (m)"), xticks = 0:10:50, xminorticksvisible=true),
                   Axis(fig_lines[3, 1], ylabel= rich("S, S", subscript("w"), " (m²)"), xlabel= "x (km)", xticks = 0:10:50, xminorticksvisible=true)]

    # static potentials
    band!(axs_lines[1], xc/1e3, ϕᵐ[:, i]/1e6, ϕ⁰[:, i]/1e6; color=:lightblue, alpha=0.7, label=rich("ϕ", subscript("0")))
    band!(axs_lines[1], xc/1e3, (minimum(ϕᵐ[:, i]) .-0.1)/1e6, ϕᵐ[:, i]/1e6; color=:gray, label=rich("ϕ", subscript("m")))
    vlines!(axs_lines[1], 10, color = :magenta, linewidth = 1.5)
    vlines!(axs_lines[2], 10, color = :magenta, linewidth = 1.5)
    vlines!(axs_lines[3], 10, color = :magenta, linewidth = 1.5)
    id_ter = findlast(>(0), @view H[:, i])
    x_ter = xc[id_ter]
    vlines!(axs_lines[1], x_ter/1e3, color = :magenta, linestyle = :dash, linewidth = 1.5)
    vlines!(axs_lines[2], x_ter/1e3, color = :magenta, linestyle = :dash, linewidth = 1.5)
    vlines!(axs_lines[3], x_ter/1e3, color = :magenta, linestyle = :dash, linewidth = 1.5)
    
    lake = nothing
    # time-varying variables
    for (id, (time, output)) in enumerate(zip(plot_times, plot_output))
        row, col = divrem(id - 1, 3)
        ax_heatmaps = Axis(fig_heatmaps[row + 1, col + 1], title = "t = $(Int(round(time/3600))) h", xlabel="x (km)", ylabel="y (km)", aspect = DataAspect())
        if id < 4; hidexdecorations!(ax_heatmaps, grid = false); end
        if id != 1 && id != 4; hideydecorations!(ax_heatmaps, grid = false); end
        heatmap!(ax_heatmaps, xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H), colorrange=(0, 1))
        lines!(ax_heatmaps, xc/1e3, 0*xc .+yc[i]/1e3, linestyle=:dash, color=:grey, linewidth=1.5)
        lake = scatter!(ax_heatmaps, [10], [7.25], 
            marker = :utriangle,   # :utriangle = up, :dtriangle = down
            color = :magenta, 
            markersize = 12,    
        )
        contour!(ax_heatmaps, xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=:black, linewidth=1.5)
        contour!(ax_heatmaps, xc/1e3, yc/1e3, output.pʷ; levels=[0+1e-6], color=:white, linewidth=1.5)
        

        lines!(axs_lines[1], xc/1e3, output.ϕ[:, i]/1e6; linewidth=lw, color=COLORS[id], label="ϕ") # water sheet
        lines!(axs_lines[2], xc/1e3, output.h[:, i], linewidth=lw, color=COLORS[id], label="h")
        lines!(axs_lines[2], xc/1e3, output.hᵍ[:, i], linewidth=lw, linestyle=:dot, color=COLORS[id], label=rich("h", subscript("g")))
        band!(axs_lines[2], xc/1e3, max.(minband, output.hᵍ[:, i]), (output.hᵍ[:, i] .+ output.Δh[:, i]) ; color=COLORS[id], alpha=0.4, label="Δh") # to allow for scalar hᵍ
        lines!(axs_lines[3], xv/1e3, output.Sx[:, i], linewidth=lw, linestyle=:dot, color=COLORS[id], label="S")
        lines!(axs_lines[3], xv/1e3, output.Sʷx[:, i], linewidth=lw, color=COLORS[id], label=rich("S", subscript("w")))

    end
    Colorbar(fig_heatmaps[2, 4]; colormap = :viridis, colorrange=(0, 1), label = rich("p", subscript("w"), " / p", subscript("i")))

    Legend(fig_heatmaps[1,1], 
        [lake],             
        ["Supraglacial lake"], 
        halign = :left,   
        valign = :top,            
        backgroundcolor = (:white, 0.4),
        labelsize = 11,
        patchsize = (15, 10), 
        patchlabelgap = 3,                
        padding = (4, 4, 4, 4),
        tellwidth = false, 
        tellheight = false,
        margin = (5, 5, 5, 5)  
    )

    h_zoom_xlims = (41, 50)
    h_zoom_ylims = (0, 0.2)

    h_box_x = [h_zoom_xlims[1], h_zoom_xlims[2], h_zoom_xlims[2], h_zoom_xlims[1], h_zoom_xlims[1]]
    h_box_y = [h_zoom_ylims[1], h_zoom_ylims[1], h_zoom_ylims[2], h_zoom_ylims[2], h_zoom_ylims[1]]
    lines!(axs_lines[2], h_box_x, h_box_y, color=:black, linewidth=1.5)

    h_inset_bbox = BBox(530, 780, 310, 380)
    Box(fig_lines, bbox = h_inset_bbox, color = (:white, 0.8), strokewidth = 0)
    ax_h_inset = Axis(fig_lines, bbox = h_inset_bbox)

    vlines!(ax_h_inset, x_ter/1e3, color = :magenta, linestyle = :dash, linewidth = 1.5)

    for (id, (time, output)) in enumerate(zip(plot_times, plot_output))

        lines!(ax_h_inset, xc/1e3, output.h[:, i], linewidth=lw, color=COLORS[id], label="h")
        lines!(ax_h_inset, xc/1e3, output.hᵍ[:, i], linewidth=lw, linestyle=:dot, color=COLORS[id], label=rich("h", subscript("g")))
        band!(ax_h_inset, xc/1e3, max.(minband, output.hᵍ[:, i]), (output.hᵍ[:, i] .+ output.Δh[:, i]) ; color=COLORS[id], alpha=0.15, label="Δh") # to allow for scalar hᵍ
    end

    xlims!(ax_h_inset, h_zoom_xlims)
    ylims!(ax_h_inset, h_zoom_ylims)

    # inset zoom lines
    lines!(axs_lines[2], 
        [h_zoom_xlims[1], 29], [h_zoom_ylims[1], 3.0],
        color = :gray, linewidth = 1
    )
    lines!(axs_lines[2], 
        [h_zoom_xlims[2], 46.1], [h_zoom_ylims[2], 6.8], 
        color = :gray, linewidth = 1
    )



    # subplot style legends 
    Legend(fig_lines[1, 1],
        [PolyElement(color=(:lightblue,0.7)),
         LineElement(color=:black, linestyle=:solid),
         PolyElement(color=(:gray))],
        [rich("ϕ", subscript("0")), "ϕ", rich("ϕ", subscript("m"))],
        framevisible = true,
        backgroundcolor      = (:white, 0.7),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[2, 1],
        [LineElement(color=:black, linestyle=:solid),
         LineElement(color=:black, linestyle=:dot),
         PolyElement(color=(:black,0.18))],
        ["h", rich("h", subscript("g")), "Δh"],
        framevisible = true,
        backgroundcolor      = (:white, 0.7),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[3, 1],
        [LineElement(color=:black, linestyle=:solid),
            LineElement(color=:black, linestyle=:dot)],
        [rich("S", subscript("w")), "S"],
        framevisible = true,
        backgroundcolor      = (:white, 0.7),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[1, 1],
        [LineElement(color=:magenta), LineElement(color=:magenta, linestyle = :dash)],
        ["Supraglacial lake", "Glacier terminus"],
        framevisible = true,
        halign = :right,   
        valign = :top,            
        backgroundcolor = (:white, 0.9),
        labelsize = 11,
        patchsize = (15, 10), 
        patchlabelgap = 3,                
        padding = (4, 4, 4, 4),
        tellwidth = false, 
        tellheight = false,
        margin = (5, 60, 5, 5))  


    # all-subplot time legend
    Legend(fig_lines[1:3, 2],
        [LineElement(color=COLORS[id], linewidth=3) for id in eachindex(plot_times)],
        ["t = $(Int(round(t/3600, digits=1))) h" for t in plot_times],
        framevisible = false,
        tellheight   = false)

    Label(fig_heatmaps[1, 1, TopLeft()], "a", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[1, 1, TopLeft()], "b", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[2, 1, TopLeft()], "c", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[3, 1, TopLeft()], "d", font = :bold, halign = :left, valign = :top, tellheight = false)


    return fig_heatmaps, fig_lines

end



function blisterplot_2d_gslake_evs(file_ev_1e_6, file_ev_1e_5, file_ev_1e_4, file_ev_1e_3, file_ev_1e_2, plot_times)

    fig = Figure(size = (500, 820), fontsize = 14)
    axs = (Axis(fig[1, 1], title = rich("   eᵥ = 10", superscript("-6")), titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect()),
           Axis(fig[2, 1], title = rich("   eᵥ = 10", superscript("-5")), titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect()),
           Axis(fig[3, 1], title = rich("   eᵥ = 10", superscript("-4")), titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect()),
           Axis(fig[4, 1], title = rich("   eᵥ = 10", superscript("-3")), titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect()),
           Axis(fig[5, 1], title = rich("   eᵥ = 10", superscript("-2")), titlefont = :regular, titlealign=:left, xlabel="x (km)", ylabel="y (km)", aspect = DataAspect()),
           Axis(fig[6, 1], ylabel = "blister vol. (m³)", xlabel = "t (h)"))
           

    hidexdecorations!(axs[1], grid = false)
    hidexdecorations!(axs[2], grid = false)
    hidexdecorations!(axs[3], grid = false)
    hidexdecorations!(axs[4], grid = false)
    for i in 1:4
        rowgap!(fig.layout, i, 10) 
    end
    rowgap!(fig.layout, 5, 10)

    lw = 2

    color_gradient = cgrad([
        "#002B36",  # L* ≈ 16  dark teal (end)
        "#00697A",  # L* ≈ 40  deep teal
        "#2FB5A0",  # L* ≈ 66  bright teal
        "#5CD6C8",  # L* ≈ 79  blue-ish mint
        "#F2C100",  # L* ≈ 81  yellow (center)
        "#FF9100",  # L* ≈ 70  orange
        "#E05A00",  # L* ≈ 55  deep orange
        "#8A3300",  # L* ≈ 32  burnt orange
    ])
    COLORS = [color_gradient[i_color] for i_color in range(0.0, 1.0, length=length(plot_times))]
    vol_colors = [  "#050C42",  # 1 Deep Midnight Navy (Dark enough to stand out)
                    "#0F3CD6",  # 2 Vibrant Royal Blue (High saturation, distinct from 1)
                    "#1175E2",  # 3 True Medium Blue (Smooth transition)
                    "#43B3EE",  # 4 Vivid Sky Blue 
                    "#8FE3F4",  # 5 Bright Cyan/Ice Blue
                ]

    @load file_ev_1e_5 xc yc all_times H ρⁱg
    filenames = [file_ev_1e_6; file_ev_1e_5; file_ev_1e_4; file_ev_1e_3; file_ev_1e_2]

    vol_lns = Vector{Any}(undef, 5)
    for ev_id in 1:5
        file_ev_id = filenames[ev_id]
        plot_output = load(file_ev_id, "all_output")
        for (id, time) in enumerate(plot_times)
            id_time = findfirst(==(time), all_times)
            output = plot_output[id_time]
            contour!(axs[ev_id], xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=COLORS[id], linewidth=lw)
        end
        vol_output = [out.vol_blister for out in plot_output]
        vol_lns[ev_id] = lines!(axs[6], all_times[1:102]./3600, vol_output[1:102], color=vol_colors[ev_id], linewidth=lw)
    end
    

    # time color legend
    Legend(fig[1:5, 2],
        [LineElement(color=COLORS[id], linewidth=3) for id in eachindex(plot_times)],
        ["t = $(Int(round(t/3600, digits=1))) h" for t in plot_times],
        framevisible = false,
        tellheight   = false)

    vol_labels = ["eᵥ = 10⁻⁶", "eᵥ = 10⁻⁵", "eᵥ = 10⁻⁴", "eᵥ = 10⁻³", "eᵥ = 10⁻²"]
    Legend(fig[6, 2], vol_lns, vol_labels,
        framevisible = false,
        tellheight   = true)

    for (i, label) in zip(1:6, ["a1", "a2", "a3", "a4", "a5", "b"])
    Label(fig[i, 1, TopLeft()], label,
          font      = :bold,
          halign    = 0.25,
          padding   = (0,0,0,0))  # (left, right, bottom, top)
    end
   

    return fig

end


function blisterplot_2d_gslake_k(file_k_5e_3, file_k_1e_2, file_k_2e_2, plot_times)

    fig = Figure(size = (500, 600), fontsize = 14)
    axs = (Axis(fig[1, 1], title = rich("   k = 5 × 10", superscript("-3"), " m⁷ᐟ⁴ kg⁻¹ᐟ²"), titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect(), xticks=0:10:50),
           Axis(fig[2, 1], title = rich("   k = 1 × 10", superscript("-2"), " m⁷ᐟ⁴ kg⁻¹ᐟ²"), titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect(), xticks=0:10:50),
        #    Axis(fig[3, 1], title = rich("   eᵥ = 10", superscript("-4")), titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect()),
        #    Axis(fig[4, 1], title = rich("   eᵥ = 10", superscript("-3")), titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect()),
           Axis(fig[3, 1], title = rich("   k = 2 × 10", superscript("-2"), " m⁷ᐟ⁴ kg⁻¹ᐟ²"), titlefont = :regular, titlealign=:left, xlabel="x (km)", ylabel="y (km)", aspect = DataAspect(), xticks=0:10:50),
           Axis(fig[4, 1], ylabel = "blister vol. (m³)", xlabel = "t (h)", xticks=0:25:200))
           

    hidexdecorations!(axs[1], grid = false)
    hidexdecorations!(axs[2], grid = false)
    for i in 1:2
        rowgap!(fig.layout, i, 10) 
    end
    rowgap!(fig.layout, 3, 10)

    lw = 2

    color_gradient = cgrad([
        "#002B36",  # L* ≈ 16  dark teal (end)
        "#00697A",  # L* ≈ 40  deep teal
        "#2FB5A0",  # L* ≈ 66  bright teal
        "#5CD6C8",  # L* ≈ 79  blue-ish mint
        "#F2C100",  # L* ≈ 81  yellow (center)
        "#FF9100",  # L* ≈ 70  orange
        "#E05A00",  # L* ≈ 55  deep orange
        "#8A3300",  # L* ≈ 32  burnt orange
    ])
    COLORS = [color_gradient[i_color] for i_color in range(0.0, 1.0, length=length(plot_times))]
    vol_colors = [  "#050C42",  # 1 Deep Midnight Navy (Dark enough to stand out)
                    # "#0F3CD6",  # 2 Vibrant Royal Blue (High saturation, distinct from 1)
                    "#1175E2",  # 3 True Medium Blue (Smooth transition)
                    # "#43B3EE",  # 4 Vivid Sky Blue 
                    "#8FE3F4",  # 5 Bright Cyan/Ice Blue
                ]

    @load file_k_1e_2 xc yc all_times H ρⁱg
    filenames = [file_k_5e_3; file_k_1e_2; file_k_2e_2]

    vol_lns = Vector{Any}(undef, 3)
    for k_id in 1:3
        file_k_id = filenames[k_id]
        plot_output = load(file_k_id, "all_output")
        for (id, time) in enumerate(plot_times)
            id_time = findfirst(==(time), all_times)
            output = plot_output[id_time]
            contour!(axs[k_id], xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=COLORS[id], linewidth=lw)
        end
        vol_output = [out.vol_blister for out in plot_output]
        vol_lns[k_id] = lines!(axs[4], all_times[1:112]./3600, vol_output[1:112], color=vol_colors[k_id], linewidth=lw)
    end
    

    # time color legend
    Legend(fig[1:3, 2],
        [LineElement(color=COLORS[id], linewidth=3) for id in eachindex(plot_times)],
        ["t = $(Int(round(t/3600, digits=1))) h" for t in plot_times],
        framevisible = false,
        tellheight   = false)

    vol_labels = ["k = 5×10⁻³", "k = 1×10⁻²", "k = 2×10⁻²"]
    Legend(fig[4, 2], vol_lns, vol_labels,
        framevisible = false,
        tellheight   = true)

    for (i, label) in zip(1:6, ["a1", "a2", "a3", "b"])
    Label(fig[i, 1, TopLeft()], label,
          font      = :bold,
          halign    = 0.25,
          padding   = (0,0,0,0))  # (left, right, bottom, top)
    end

    return fig

end


function blisterplot_2d_gslake_channels(file_channelized, file_unchannelized, plot_times)

    fig = Figure(size = (500, 460), fontsize = 14)

    y_positions = [5.0e6, 1.0e7, 1.5e7, 2.0e7]
    y_labels    = ["5.0×10⁶", "1.0×10⁷", "1.5×10⁷", "2.0×10⁷"]
    axs = (Axis(fig[1, 1], title = "m = 20 mm d⁻¹, channelized", titlefont = :regular, titlealign=:left, ylabel="y (km)", aspect = DataAspect()),
           Axis(fig[2, 1], title = "m = 1 mm d⁻¹, unchannelized", titlefont = :regular, titlealign=:left, xlabel="x (km)", ylabel="y (km)", aspect = DataAspect()),
           Axis(fig[3, 1], ylabel = "blister vol. (m³)", xlabel = "t (h)", yticks = (y_positions, y_labels)))
           
    hidexdecorations!(axs[1], grid = false)

    # rowgap!(fig.layout, 1, 10) 
    rowgap!(fig.layout, 2, 5)
    rowsize!(fig.layout, 3, Relative(0.36))

    lw = 2

    color_gradient = cgrad([
        "#002B36",  # L* ≈ 16  dark teal (end)
        "#00697A",  # L* ≈ 40  deep teal
        "#2FB5A0",  # L* ≈ 66  bright teal
        "#5CD6C8",  # L* ≈ 79  blue-ish mint
        "#F2C100",  # L* ≈ 81  yellow (center)
        "#FF9100",  # L* ≈ 70  orange
        "#E05A00",  # L* ≈ 55  deep orange
        "#8A3300",  # L* ≈ 32  burnt orange
    ])
    COLORS = [color_gradient[i_color] for i_color in range(0.0, 1.0, length=length(plot_times))]
    vol_color_gradient = cgrad([  "#050C42",  # 1 Deep Midnight Navy (Dark enough to stand out)
                    "#0F3CD6",  # 2 Vibrant Royal Blue (High saturation, distinct from 1)
                    "#1175E2",  # 3 True Medium Blue (Smooth transition)
                    "#43B3EE",  # 4 Vivid Sky Blue 
                    "#8FE3F4",  # 5 Bright Cyan/Ice Blue
                ])
    vol_colors = [vol_color_gradient[i_color] for i_color in range(0.0, 1.0, 5)]

    @load file_channelized xc yc all_times H ρⁱg Qx Qy
    filenames = [file_channelized; file_unchannelized]


    # add channels 

    nx = length(xc)
    ny = length(yc)

    Yh  = repeat(yc'./1e3, nx-1, 1)                # (ny, nx+1)
    Xh1 = repeat(xc[1:end-1]./1e3, 1, ny)      
    Xh2 = repeat(xc[2:end]./1e3,   1, ny)      

    Xv = repeat(xc./1e3, 1, ny-1)                  # (nx+1, ny)
    Yv1 = repeat(yc[1:end-1]'./1e3, nx, 1)     
    Yv2 = repeat(yc[2:end]'./1e3,   nx, 1)     

    segments_h = collect(zip(vec(Point2f.(Xh1, Yh)),
                            vec(Point2f.(Xh2, Yh))))

    segments_v = collect(zip(vec(Point2f.(Xv, Yv1)),
                         vec(Point2f.(Xv, Yv2))))

    segments = vcat(segments_h, segments_v)
    mag = vcat(abs.(vec(Qx[2:end-1, :])), abs.(vec(Qy[:, 2:end-1])))
    mag_norm = mag .> 1     #mag ./ 1
    α = mag_norm            #sqrt.(mag_norm)
    basecolors = RGBAf.(0, 0, 0, α)
    # duplicate each color twice (one per endpoint)
    ch_colors = repeat(basecolors, inner=2)
    linesegments!(axs[1], segments; color = ch_colors, linewidth=1)
        

    # remove uplift after 45km since that is at terminus and not the blister
    vol_lns = Vector{Any}(undef, 2)
    for ch_id in 1:2
        file_id = filenames[ch_id]
        plot_output = load(file_id, "all_output")
        for (id, time) in enumerate(plot_times)
            id_time = findfirst(==(time), all_times)
            output = plot_output[id_time]
            contour!(axs[ch_id], xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H) .* (xc .< 45e3); levels=[1-1e-3], color=COLORS[id], linewidth=lw)
        end
        h_output    = [out.h for out in plot_output]
        hᵍ_output   = [out.hᵍ for out in plot_output]
        pʷ_output   = [out.pʷ for out in plot_output]

        eᵥ = 1e-4; ρʷg = 1e3*9.81
        dx, dy = abs(xc[end] - xc[end-1]), abs(yc[end] - yc[end-1])
        hᵉ_output   = eᵥ .* pʷ_output ./ ρʷg
        hʷ_output   = h_output .- hᵉ_output
        hᵘ_output   = [max.(0, (w .- g) .* (xc .< 45*1e3)) for (w, g) in zip(hʷ_output, hᵍ_output)]

        vol_output  = [sum((hᵘ .> 0) .* hᵘ .* dx .* dy) for hᵘ in hᵘ_output]

        vol_lns[ch_id] = lines!(axs[3], all_times[1:102]./3600, vol_output[1:102], color=vol_colors[2*ch_id], linewidth=lw)
    end
    

    # time color legend
    Legend(fig[1:2, 2],
        [LineElement(color=COLORS[id], linewidth=3) for id in eachindex(plot_times)],
        ["t = $(Int(round(t/3600, digits=1))) h" for t in plot_times],
        framevisible = false,
        tellheight   = false)

    vol_labels = ["chann.", "unchann."]
    Legend(fig[3, 2], vol_lns, vol_labels,
        # valign      = :top,
        # halign      = :right,
        framevisible = false,
        tellheight   = false,
        tellwidth   = false)

    for (i, label) in zip(1:2, ["a1", "a2"])
    Label(fig[i, 1, TopLeft()], label,
          font      = :bold,
          halign    = 0.25,
          valign    = :top,
          padding   = (0,0,0,0))  # (left, right, bottom, top)
    end

    Label(fig[3, 1, TopLeft()], "b",
          font      = :bold,
          halign    = 0.25,
          valign    = :top,
          padding   = (0,0,5,0))  # (left, right, bottom, top)
   
   

    return fig

end


function plot_app_HSW_overlaid(file_idi_4, file_idi_1, ref_idi_4, ref_idi_1)
    fig = Figure(; size=(900, 400), fontsize = 14)

        axs = (Axis(fig[1, 1], ylabel="ϕ (MPa)", title="m = 40 mm d⁻¹", titlefont = :regular, titlealign=:left),
           Axis(fig[2, 1], ylabel=rich("h, h", subscript("g"), " (cm)")),
           Axis(fig[3, 1], ylabel=rich("S, S", subscript("w"), " (m²)")),
           Axis(fig[4, 1], xlabel = "x (km)", ylabel= "Q (m³/s)"),
           Axis(fig[1, 2], title="m = 1 mm d⁻¹", titlefont = :regular, titlealign=:left),
           Axis(fig[2, 2]),
           Axis(fig[3, 2]),
           Axis(fig[4, 2], xlabel = "x (km)")
           )

    # remove xticks
    for ax_id in [1:3; 5:7] 
        hidexdecorations!(axs[ax_id], grid = false)
    end

    lw_ref = 1
    color_ref = :red

    lw = 2.5
    color_1 = "#4063D8" # default julia blue
    color_2 = :black

    filenames = [file_idi_4; file_idi_1]
    file_idis = [4; 1]
    refnames  = [ref_idi_4; ref_idi_1]

    # static values
    @load file_idi_4 ϕᵐ ϕ⁰ i xc xv

    for (id, ax_id) in enumerate([1, 5])
        band!(axs[ax_id], xc/1e3, ϕᵐ[:, i]/1e6, ϕ⁰[:, i]/1e6; color=:lightblue, label=rich("ϕ", subscript("0")))
        band!(axs[ax_id], xc/1e3, (minimum(ϕᵐ[:, i]) .-0.1)/1e6, ϕᵐ[:, i]/1e6; color=:grey, label=rich("ϕ", subscript("m")))

        ref = CSV.read(refnames[id], DataFrame)
        x_ref, ϕ_ref = ref.x, ref.phi
        lines!(axs[ax_id], x_ref, ϕ_ref; color=color_ref, linewidth=lw_ref) 

        filename = filenames[id]
        @load filename ϕ
        lines!(axs[ax_id], xc/1e3, ϕ[:, i]/1e6; linestyle=:dot, color=color_1, label="ϕ", linewidth=lw) 
    end
    
    # h, hᵍ
    for (id, ax_id) in enumerate([2, 6])
        ref = CSV.read(refnames[id], DataFrame)
        x_ref, h_ref, hʷ_ref = ref.x, ref.h, ref.hw
        lines!(axs[ax_id], x_ref, h_ref; color=color_ref, linewidth=lw_ref)
        lines!(axs[ax_id], x_ref, hʷ_ref; color=color_ref, linewidth=lw_ref)

        filename = filenames[id]
        @load filename h hᵍ 
        lines!(axs[ax_id], xc/1e3, h[:, i]*100, linestyle=:dot, color=color_1, label="h", linewidth=lw)
        lines!(axs[ax_id], xc/1e3, hᵍ[:, i]*100, linestyle=:dot, color=color_2, label=rich("h", subscript("g")), linewidth=lw)
        ylims!(axs[ax_id], low=0-0.05*10) 
    end

    # S, Sʷ
    for (id, ax_id) in enumerate([3, 7])
        # id += 1
        ref = CSV.read(refnames[id], DataFrame)
        x_ref, S_ref, Sʷ_ref = ref.x, ref.S, ref.Sw
        lines!(axs[ax_id], x_ref, S_ref; color=color_ref, linewidth=lw_ref)
        lines!(axs[ax_id], x_ref, Sʷ_ref; color=color_ref, linewidth=lw_ref)

        filename = filenames[id]
        @load filename Sx Sʷx
        lines!(axs[ax_id], xv/1e3, Sx[:, i], linestyle=:dot, color=color_2, label="S", linewidth=lw)
        lines!(axs[ax_id], xv/1e3, Sʷx[:, i], linestyle=:dot, color=color_1, label=rich("S", subscript("w")), linewidth=lw)

        idi = file_idis[id]
        Smax_idi = [0.01, 0.01, 3, 7][idi]
        ylims!(axs[ax_id], 0-0.05*Smax_idi, Smax_idi)
        ylims!(axs[ax_id], 0-0.05*Smax_idi, Smax_idi)
    end

    # Q
    for (id, ax_id) in enumerate([4, 8])
        # id += 1
        ref = CSV.read(refnames[id], DataFrame)
        x_ref, Q_ref, qW_ref = ref.x, ref.Q, ref.qW
        lines!(axs[ax_id], x_ref, Q_ref; color=color_ref, linewidth=lw_ref)
        lines!(axs[ax_id], x_ref, qW_ref; color=color_ref, linewidth=lw_ref)

        filename = filenames[id]
        @load filename Qx qxW
        lines!(axs[ax_id], xv/1e3, qxW[:, i], linestyle=:dot, color=color_2, label="Sheet", linewidth=lw)
        lines!(axs[ax_id], xv/1e3, Qx[:, i], linestyle=:dot, color=color_1, label="Channel", linewidth=lw)
    end

    ref_element = LineElement(color = :red, linewidth = lw_ref)
    Legend(fig[1, 4], [ref_element], 
            ["Hewitt et al. (2012)"],
            halign = :left,
            valign = :top,
            tellwidth = true,
            margin = (-30, 0, 0, -10), 
            framevisible = false)


    Legend(fig[1, 3], axs[1], halign = :left, tellwidth = true, framevisible = false)
    Legend(fig[2, 3], axs[2], halign = :left, framevisible = false)
    Legend(fig[3, 3], axs[3], halign = :left, framevisible = false)
    Legend(fig[4, 3], axs[4], halign = :left, framevisible = false)

    Label(fig[1, 1, TopLeft()], "a", font = :bold, halign = -0.3, valign = :top, tellheight = false)
    Label(fig[2, 1, TopLeft()], "b", font = :bold, halign = -0.3, valign = :top, tellheight = false)
    Label(fig[3, 1, TopLeft()], "c", font = :bold, halign = -0.3, valign = :top, tellheight = false)
    Label(fig[4, 1, TopLeft()], "d", font = :bold, halign = -0.3, valign = :top, tellheight = false)

    return fig, axs
end


function multiplot_2d_gslake_glads(xc, yc, xv, ϕᵐ, ϕ⁰, H, ρⁱg, i, plot_output, plot_times, min_ff, max_ff)

    # v0, v1 = get(ColorSchemes.viridis, 0.0), get(ColorSchemes.viridis, 1.0)
    # lowcolor  = RGB(0.75,0.60,0.95) 
    # highcolor = RGB(0.65,0,0.05) 
    # lo, hi = min_ff, max_ff
    # function extmap(x; lo, hi)
    #     x < 0  && return convert(RGB, weighted_color_mean(1-clamp((x-lo)/-lo,0,1), Lab(lowcolor), Lab(v0)))
    #     x > 1  && return convert(RGB, weighted_color_mean(1-clamp((x-1)/(hi-1),0,1), Lab(v1), Lab(highcolor)))
    #     return get(ColorSchemes.viridis, clamp(x,0,1))
    # end
    # xs = range(lo, hi, length=256)
    # cm = cgrad([extmap(x; lo=lo, hi=hi) for x in xs])
    # cmap = cm

    cmap = :viridis

    lw = 2.5
    color_gradient = cgrad([
        "#002B36",  # L* ≈ 16  dark teal (end)
        "#00697A",  # L* ≈ 40  deep teal
        "#2FB5A0",  # L* ≈ 66  bright teal
        "#5CD6C8",  # L* ≈ 79  blue-ish mint
        "#F2C100",  # L* ≈ 81  yellow (center)
        "#FF9100",  # L* ≈ 70  orange
        "#E05A00",  # L* ≈ 55  deep orange
        "#8A3300",  # L* ≈ 32  burnt orange
    ])
    COLORS = [color_gradient[i_color] for i_color in range(0.0, 1.0, length=length(plot_times))]

    fig_heatmaps = Figure(size = (1000, 300), fontsize=14)
    fig_lines = Figure(size = (1000, 600), fontsize=14)
    axs_lines   = [Axis(fig_lines[1, 1], ylabel= "ϕ (MPa)", xticks=0:10:50, xminorticksvisible=true),
                   Axis(fig_lines[2, 1], ylabel= "h (m)", xticks=0:10:50, xminorticksvisible=true),
                   Axis(fig_lines[3, 1], ylabel= "S (m²)", xlabel= "x (km)", xticks=0:10:50, xminorticksvisible=true)]
    linkxaxes!(axs_lines[1], axs_lines[2], axs_lines[3])

    # static potentials
    band!(axs_lines[1], xc/1e3, ϕᵐ[:, i]/1e6, ϕ⁰[:, i]/1e6; color=:lightblue, alpha=0.7, label=rich("ϕ", subscript("0")))
    band!(axs_lines[1], xc/1e3, (minimum(ϕᵐ[:, i]) .-0.1)/1e6, ϕᵐ[:, i]/1e6; color=:grey, label=rich("ϕ", subscript("m")))
    vlines!(axs_lines[1], 10, color = :magenta, linewidth = 1.5)
    vlines!(axs_lines[2], 10, color = :magenta, linewidth = 1.5)
    vlines!(axs_lines[3], 10, color = :magenta, linewidth = 1.5)
    id_ter = findlast(>(0), @view H[:, i])
    x_ter = xc[id_ter]
    vlines!(axs_lines[1], x_ter/1e3, color = :magenta, linestyle =:dash, linewidth = 1.5)
    vlines!(axs_lines[2], x_ter/1e3, color = :magenta, linestyle =:dash, linewidth = 1.5)
    vlines!(axs_lines[3], x_ter/1e3, color = :magenta, linestyle =:dash, linewidth = 1.5)
    
    lake = nothing
    # time-varying variables
    for (id, (time, output)) in enumerate(zip(plot_times, plot_output))

        row, col = divrem(id - 1, 3)
        ax_heatmaps = Axis(fig_heatmaps[row + 1, col + 1], title = "t = $(Int(round(time/3600))) h", xlabel="x (km)", ylabel="y (km)", aspect = DataAspect(), xticks=0:10:50)
        if id < 4; hidexdecorations!(ax_heatmaps, grid = false); end
        if id != 1 && id != 4; hideydecorations!(ax_heatmaps, grid = false); end
        heatmap!(ax_heatmaps, xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H), colorrange = (0, 1), colormap = cmap, lowclip   = colorant"#12001F", highclip  = colorant"#FFFBC8")
        contour!(ax_heatmaps, xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=:black, linewidth=1.5)
        contour!(ax_heatmaps, xc/1e3, yc/1e3, output.pʷ; levels=[0+1e-6], color=:white, linewidth=1.5)
        lines!(ax_heatmaps, xc/1e3, 0*xc .+yc[i]/1e3, linestyle=:dash, color=:grey, linewidth=1.5)
        lake = scatter!(ax_heatmaps, [10], [7.25], 
            marker = :utriangle,   # :utriangle = up, :dtriangle = down
            color = :magenta, 
            markersize = 12,    
        )
        lines!(axs_lines[1], xc/1e3, output.ϕ[:, i]/1e6; linewidth=lw, color=COLORS[id], label="ϕ") # water sheet
        lines!(axs_lines[2], xc/1e3, output.h[:, i], linewidth=lw, color=COLORS[id], label="h")
        lines!(axs_lines[3], xv/1e3, output.Sx[:, i], linewidth=lw, color=COLORS[id], label="S")

    end
    Colorbar(fig_heatmaps[1:2, 4]; colormap = cmap, colorrange = (0, 1), ticks = collect(ceil(Int, min_ff):floor(Int, max_ff)), label = rich("p", subscript("w"), " /  p", subscript("i")), lowclip   = colorant"#12001F", highclip  = colorant"#FFFBC8")

    # subplot style legends 
    Legend(fig_lines[1, 1],
        [PolyElement(color=(:lightblue,0.7)),
         LineElement(color=:black, linestyle=:solid),
         PolyElement(color=(:grey))],
        [rich("ϕ", subscript("0")), "ϕ", rich("ϕ", subscript("m"))],
        framevisible = true,
        backgroundcolor      = (:white, 0.7),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_heatmaps[1,1], 
        [lake],             
        ["Supraglacial lake"], 
        halign = :left,   
        valign = :top,            
        backgroundcolor = (:white, 0.4),
        labelsize = 11,
        patchsize = (15, 10), 
        patchlabelgap = 3,                
        padding = (4, 4, 4, 4),
        tellwidth = false, 
        tellheight = false,
        margin = (5, 5, 5, 5)  
    )

    Legend(fig_lines[1, 1],
        [LineElement(color=:magenta), LineElement(color = :magenta, linestyle=:dash,)],
        ["Supraglacial lake", "Glacier terminus"],
        framevisible = true,
        halign = :right,   
        valign = :top,            
        backgroundcolor = (:white, 0.9),
        labelsize = 11,
        patchsize = (15, 10), 
        patchlabelgap = 3,                
        padding = (4, 4, 4, 4),
        tellwidth = false, 
        tellheight = false,
        margin = (5, 60, 5, 5))  

    # all-subplot time legend
    Legend(fig_lines[1:3, 2],
        [LineElement(color=COLORS[id], linewidth=3) for id in eachindex(plot_times)],
        ["t = $(Int(round(t/3600, digits=1))) h" for t in plot_times],
        framevisible = false,
        tellheight   = false)

    Label(fig_heatmaps[1, 1, TopLeft()], "a", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[1, 1, TopLeft()], "b", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[2, 1, TopLeft()], "c", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[3, 1, TopLeft()], "d", font = :bold, halign = :left, valign = :top, tellheight = false)

    return fig_heatmaps, fig_lines

end


function multiplot_zoom_realtopo_blisters(xc, yc, H, ρⁱg, plot_output, plot_times, curve_pts)

    # plotting curve calculations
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

    fig_heatmaps = Figure(size = (1000, 550), fontsize=14)


    lake = nothing
    # time-varying variables
    for (id, (time, output)) in enumerate(zip(plot_times, plot_output))
        row, col = divrem(id - 1, 3)
        ax_heatmaps = Axis(fig_heatmaps[row + 1, col + 1], title = "t = $(Int(round(time/3600))) h", xlabel="x (km)", ylabel="y (km)", aspect = DataAspect(), xticks=-200:10:-170)
        if id < 4; hidexdecorations!(ax_heatmaps, grid = false); end
        if id != 1 && id != 4; hideydecorations!(ax_heatmaps, grid = false); end
        heatmap!(ax_heatmaps, xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H), colorrange=(0, 1))
        lines!(ax_heatmaps, c_x/1e3, c_y/1e3, linestyle=:dash, color=:grey, linewidth=1.5)
        lake = scatter!(ax_heatmaps, [-183.083], [-2323.387], 
            marker = :utriangle,   # :utriangle = up, :dtriangle = down
            color = :magenta, 
            markersize = 11,   
        )
        contour!(ax_heatmaps, xc/1e3, yc/1e3, (H.>0) .* output.pʷ ./ (ρⁱg.*H); levels=[1-1e-3], color=:black, linewidth=1.5)
        contour!(ax_heatmaps, xc/1e3, yc/1e3, output.pʷ; levels=[0+1e-6], color=:white, linewidth=1.5)
        xlims!(ax_heatmaps, -205, -165)
        ylims!(ax_heatmaps, -2345, -2312)
    end
    Colorbar(fig_heatmaps[2, 4]; colormap = :viridis, colorrange=(0, 1), label = rich("p", subscript("w"), " / p", subscript("i")))
    
    Legend(fig_heatmaps[1,1], 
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

    Label(fig_heatmaps[1, 1, TopLeft()], "a", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[1, 1, TopLeft()], "b", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[2, 1, TopLeft()], "c", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[3, 1, TopLeft()], "d", font = :bold, halign = :left, valign = :top, tellheight = false)



    return fig_heatmaps

end

function multiplot_logplot_realtopo(xc, yc, xv, yv, H, plot_output, plot_times, curve_pts; minband=1e-5)

    # plotting curve calculations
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

    itp_H = interpolate((xc, yc), H, Gridded(Linear()))
    c_H = [itp_H(x, y) for (x, y) in zip(c_x, c_y)]

    lw = 2.5
    color_gradient = cgrad([
            "#002B36",  # L* ≈ 16  dark teal (end)
            "#00697A",  # L* ≈ 40  deep teal
            "#2FB5A0",  # L* ≈ 66  bright teal
            "#5CD6C8",  # L* ≈ 79  blue-ish mint
            "#F2C100",  # L* ≈ 81  yellow (center)
            "#FF9100",  # L* ≈ 70  orange
            "#E05A00",  # L* ≈ 55  deep orange
            "#8A3300",  # L* ≈ 32  burnt orange
    ])
    COLORS = [color_gradient[i_color] for i_color in range(0.0, 1.0, length=length(plot_times))]


    fig_lines = Figure(size = (1000, 400), fontsize=14)
    axs_lines   = [Axis(fig_lines[1, 1], ylabel= rich("h, h", subscript("g"), ", Δh (m)"), yscale=[identity, log10][2], xticks=0:20:140, xminorticksvisible = true,),
                   Axis(fig_lines[2, 1], ylabel= rich("S, S", subscript("w"), " (m²)"), xlabel= "distance (km)", yscale=[identity, log10][2], xticks=0:20:140, xminorticksvisible = true,)]

    ylims!(axs_lines[1], 1e-3, 50)
    ylims!(axs_lines[2], 1e-6, 1e2)


    lake_x, lake_y = -183083, -2323387
    lake_c_dist = c_dist[argmin(@. (c_x - lake_x)^2 + (c_y - lake_y)^2)]
    
    vlines!(axs_lines[1], lake_c_dist/1e3, color = :magenta, linewidth = 1.5)
    vlines!(axs_lines[2], lake_c_dist/1e3, color = :magenta, linewidth = 1.5)
    id_ter = findlast(>(0), c_H)#findlast(>(5e-2), c_H)
    c_dist_ter = c_dist[id_ter]
    vlines!(axs_lines[1], c_dist_ter/1e3, color = color=:magenta, linestyle=:dash, linewidth = 1.5)
    vlines!(axs_lines[2], c_dist_ter/1e3, color = color=:magenta, linestyle=:dash, linewidth = 1.5)

    # time-varying variables
    for (id, output) in enumerate(plot_output)

        itp_h = interpolate((xc, yc), output.h, Gridded(Linear()))
        c_h = [itp_h(x, y) for (x, y) in zip(c_x, c_y)]

        itp_hᵍ = interpolate((xc, yc), output.hᵍ, Gridded(Linear()))
        c_hᵍ = [itp_hᵍ(x, y) for (x, y) in zip(c_x, c_y)]

        itp_Δh = interpolate((xc, yc), output.Δh, Gridded(Linear()))
        c_Δh = [itp_Δh(x, y) for (x, y) in zip(c_x, c_y)]

        itp_Sx = interpolate((xv, yc), output.Sx, Gridded(Linear()))
        itp_Sy = interpolate((xc, yv), output.Sy, Gridded(Linear()))
        itp_Sʷx = interpolate((xv, yc), output.Sʷx, Gridded(Linear()))
        itp_Sʷy = interpolate((xc, yv), output.Sʷy, Gridded(Linear()))

        c_Sx = [itp_Sx(x, y) for (x, y) in zip(c_x, c_y)]
        c_Sy = [itp_Sy(x, y) for (x, y) in zip(c_x, c_y)]
        c_Sʷx = [itp_Sʷx(x, y) for (x, y) in zip(c_x, c_y)]
        c_Sʷy = [itp_Sʷy(x, y) for (x, y) in zip(c_x, c_y)]

        c_dx = diff(c_x)
        c_dy = diff(c_y)
        c_ds = sqrt.(c_dx.^2 .+ c_dy.^2)
        c_tg_x = c_dx ./ c_ds
        c_tg_y = c_dy ./ c_ds

        c_S = [abs.(c_tg_x); abs(c_tg_x[end])] .* c_Sx .+ [abs.(c_tg_y); abs(c_tg_y[end])] .* c_Sy
        c_Sʷ = [abs.(c_tg_x); abs(c_tg_x[end])] .* c_Sʷx .+ [abs.(c_tg_y); abs(c_tg_y[end])] .* c_Sʷy


        lines!(axs_lines[1], c_dist/1e3, c_h, linewidth=lw, color=COLORS[id], label="h")
        lines!(axs_lines[1], c_dist/1e3, c_hᵍ, linewidth=lw, linestyle=:dot, color=COLORS[id], label=rich("h", subscript("g")))
        band!(axs_lines[1], c_dist/1e3, max.(minband, c_hᵍ), (c_hᵍ .+ c_Δh) ; color=COLORS[id], alpha=0.15, label="Δh") # to allow for scalar hᵍ
        lines!(axs_lines[2], c_dist/1e3, c_S, linewidth=lw, linestyle=:dot, color=COLORS[id], label="S")
        lines!(axs_lines[2], c_dist/1e3, c_Sʷ, linewidth=lw, color=COLORS[id], label=rich("S", subscript("w")))

    end

    # subplot style legends 

    Legend(fig_lines[1, 1],
        [LineElement(color=:black, linestyle=:solid),
         LineElement(color=:black, linestyle=:dot),
         PolyElement(color=(:black,0.18))],
        ["h", rich("h", subscript("g")), "Δh"],
        framevisible = true,
        backgroundcolor      = (:white, 0.7),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[2, 1],
        [LineElement(color=:black, linestyle=:solid),
            LineElement(color=:black, linestyle=:dot)],
        [rich("S", subscript("w")), "S"],
        framevisible = true,
        backgroundcolor      = (:white, 0.7),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[1, 1],
        [LineElement(color=:magenta), LineElement(color = :magenta, linestyle=:dash,)],
        ["North lake", "Glacier terminus"],
        framevisible = true,
        halign = :right,   
        valign = :top,            
        backgroundcolor = (:white, 0.9),
        labelsize = 11,
        patchsize = (15, 10), 
        patchlabelgap = 3,                
        padding = (4, 4, 4, 4),
        tellwidth = false, 
        tellheight = false,
        margin = (5, 60, 5, 5))  


    # all-subplot time legend
    Legend(fig_lines[1:2, 2],
        [LineElement(color=COLORS[id], linewidth=3) for id in eachindex(plot_times)],
        ["t = $(Int(round(t/3600, digits=1))) h" for t in plot_times],
        framevisible = false,
        tellheight   = false)

    Label(fig_lines[1, 1, TopLeft()], "c", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[2, 1, TopLeft()], "d", font = :bold, halign = :left, valign = :top, tellheight = false)


    return fig_lines

end

function multiplot_logplot_synth(xc, xv, H, i, plot_output, plot_times; minband=1e-5)

    lw = 2.5
    color_gradient = cgrad([
            "#002B36",  # L* ≈ 16  dark teal (end)
            "#00697A",  # L* ≈ 40  deep teal
            "#2FB5A0",  # L* ≈ 66  bright teal
            "#5CD6C8",  # L* ≈ 79  blue-ish mint
            "#F2C100",  # L* ≈ 81  yellow (center)
            "#FF9100",  # L* ≈ 70  orange
            "#E05A00",  # L* ≈ 55  deep orange
            "#8A3300",  # L* ≈ 32  burnt orange
    ])
    COLORS = [color_gradient[i_color] for i_color in range(0.0, 1.0, length=length(plot_times))]

    fig_lines = Figure(size = (1000, 400), fontsize=14)
    axs_lines   = [Axis(fig_lines[1, 1], ylabel= rich("h, h", subscript("g"),", Δh (m)"), yscale = log10, xticks = 0:10:50, xminorticksvisible=true),
                   Axis(fig_lines[2, 1], ylabel= rich("S, S", subscript("w"), " (m²)"), yscale = log10, xlabel= "x (km)", xticks = 0:10:50, xminorticksvisible=true)]

    ylims!(axs_lines[1], 8e-3, 2e1)
    ylims!(axs_lines[2], 5e-7, 0.5)
    
    vlines!(axs_lines[1], 10, color = :magenta, linewidth = 1.5)
    vlines!(axs_lines[2], 10, color = :magenta, linewidth = 1.5)
    id_ter = findlast(>(0), @view H[:, i])
    x_ter = xc[id_ter]
    vlines!(axs_lines[1], x_ter/1e3, color = :magenta, linestyle=:dash, linewidth = 1.5)
    vlines!(axs_lines[2], x_ter/1e3, color = :magenta, linestyle=:dash, linewidth = 1.5)


    # time-varying variables
    for (id, output) in enumerate(plot_output)
        
        lines!(axs_lines[1], xc/1e3, output.h[:, i], linewidth=lw, color=COLORS[id], label="h")
        lines!(axs_lines[1], xc/1e3, output.hᵍ[:, i], linewidth=lw, linestyle=:dot, color=COLORS[id], label=rich("h", subscript("g")))
        band!(axs_lines[1], xc/1e3, max.(minband, output.hᵍ[:, i]), (output.hᵍ[:, i] .+ output.Δh[:, i]) ; color=COLORS[id], alpha=0.4, label="Δh") # to allow for scalar hᵍ
        lines!(axs_lines[2], xv/1e3, output.Sx[:, i], linewidth=lw, linestyle=:dot, color=COLORS[id], label="S")
        lines!(axs_lines[2], xv/1e3, output.Sʷx[:, i], linewidth=lw, color=COLORS[id], label=rich("S", subscript("w")))

    end

    # subplot style legends 

    Legend(fig_lines[1, 1],
        [LineElement(color=:black, linestyle=:solid),
         LineElement(color=:black, linestyle=:dot),
         PolyElement(color=(:black,0.18))],
        ["h", rich("h", subscript("g")), "Δh"],
        framevisible = true,
        backgroundcolor      = (:white, 0.7),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[2, 1],
        [LineElement(color=:black, linestyle=:solid),
            LineElement(color=:black, linestyle=:dot)],
        [rich("S", subscript("w")), "S"],
        framevisible = true,
        backgroundcolor      = (:white, 0.7),
        halign       = :right,
        valign       = :top,
        tellwidth    = false,
        tellheight   = false,
        labelsize    = 11)

    Legend(fig_lines[1, 1],
        [LineElement(color=:magenta), LineElement(color = :magenta, linestyle=:dash,)],
        ["Supraglacial lake", "Glacier terminus"],
        framevisible = true,
        halign = :right,   
        valign = :top,            
        backgroundcolor = (:white, 0.9),
        labelsize = 11,
        patchsize = (15, 10), 
        patchlabelgap = 3,                
        padding = (4, 4, 4, 4),
        tellwidth = false, 
        tellheight = false,
        margin = (5, 60, 5, 5))  


    # all-subplot time legend
    Legend(fig_lines[1:2, 2],
        [LineElement(color=COLORS[id], linewidth=3) for id in eachindex(plot_times)],
        ["t = $(Int(round(t/3600, digits=1))) h" for t in plot_times],
        framevisible = false,
        tellheight   = false)

    Label(fig_lines[1, 1, TopLeft()], "c", font = :bold, halign = :left, valign = :top, tellheight = false)
    Label(fig_lines[2, 1, TopLeft()], "d", font = :bold, halign = :left, valign = :top, tellheight = false)


    return fig_lines

end