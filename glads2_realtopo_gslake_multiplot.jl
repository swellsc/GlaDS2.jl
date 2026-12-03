
save_output = true

@views av_x(A) = 0.5  .* (A[1:end-1, :] .+ A[2:end, :])
@views av_y(A) = 0.5  .* (A[:, 1:end-1] .+ A[:, 2:end]) 

# pʷ (aka Temperature) in terms of h (aka Energy)
eos_pw(h, H, hᵍ, Δh, ρⁱg) = H.*ρⁱg .* clamp.((h .- hᵍ) ./ Δh, 0, 1)

@views function lake_drain(t, xc, yc, dx, dy)
    V = 44e6                # supraglacial lake volume
    T = 1.4 * 3600          # total drainage time
    LX = 10                 # x-length of lake input area
    LY = 10                 # y-length of lake input area
    X = -183083             # center position of lake input
    Y = -2323387 

    lake_drain = zeros(length(xc), length(yc))
    lake_idx = zeros(length(xc), length(yc))
    pt_drainage = 0
    lake_idx = ((X - LX/2) .< xc) .& (xc .< (X + LX/2)) .& ((Y - LY/2) .< yc') .& (yc' .< (Y + LY/2))
    if all(iszero, lake_idx)
        lake_idx[argmin(abs.(X .- xc)), argmin(abs.(Y .- yc))] = true
    end
    t_start = 0 * 3600

    if t > t_start
        pt_drainage = max(0, 6V / T^3 * (t-t_start) * (T - (t-t_start)) / (LX*LY))
        @. lake_drain[lake_idx] = pt_drainage
    end
    A_cells = sum(lake_idx) * dx * dy   # area taken up by cells in lake_idx

    return lake_drain * LX*LY / A_cells
end


@views function glads2()

    # physics
    day = 24*3600
    year= 365day
    # lx  = 50 * 1e3
    # ly  = 15 * 1e3
    k   = 0.01    
    ρʷ  = 1000
    ρⁱ  =  910
    g   = 9.81
    # m   = 0.01/day * 0.1
    L   = 3.34e5

    # nonlinear flow law
    αflow = 5/4
    βflow = 3/2

    # useful abbreviations
    ρʷg = ρʷ*g
    ρⁱg = ρⁱ*g

    # sheet
    hʳ  = 0.1
    A   = 5e-25
    u_l = 100/year/2        # ub/lr
    nᵍ  = 3                 # Glen's n
    eᵥ  = 1e-4                         

    # channels
    kᶜ = 0.1                # channel conductivity
    lᶜ = 2                  # width of sheet that contributes to channel onset
    cᵗ = -7.5 * 1e-8        # Clapeyron slope
    cʷ = 4.22 * 1e3         # heat capacity of water
    Aᶜ = A                  # ice flow constant in channels

    # numerics
    t_end  = 3600 * 300
    dt_vis = 3600 * 1
    t_vis = 0

    # grid
    # x_start = -257000 #-222000
    # x_end = -165000  #-174000
    # y_start = -2369000 #-2331000
    # y_end = -2296000 #-2307000 #-2295000
    # nx = 100
    # ny = Int(round(nx * 70/100))
    # dx, dy = (x_end-x_start) / nx, (y_end-y_start) / ny

    x_start = -260000 
    x_end = -165000 
    y_start = -2370000 
    y_end = -2292000 
    dx, dy = 1e3, 1e3                 # target resolution (depending on domain, might be exact or approximate)
    nx, ny = Int(round((x_end-x_start) / dx)), Int(round((y_end-y_start) / dy))
    dx, dy = (x_end-x_start) / nx, (y_end-y_start) / ny     # actual resolution
    @show dx, dy
    xv = LinRange(x_start, x_end, nx+1)
    yv = LinRange(y_start, y_end, ny+1)
    xc = 0.5 * (xv[1:end-1] + xv[2:end])
    yc = 0.5 * (yv[1:end-1] + yv[2:end])

    # arrays
    h       = zeros(nx, ny)             # water sheet height
    hᵍ      = zeros(nx, ny)             # gap height
    Δh      = zeros(nx, ny)             # englacial storage
    hᵉ      = zeros(nx, ny)             # part of h in englacial storage
    hʷ      = zeros(nx, ny)             # part of h flowing
    ϕ₀      = zeros(nx, ny)             # advective hyd pot
    ϕ₁      = zeros(nx, ny)             # diffusive hyd pot
    ϕ       = zeros(nx, ny)             # hydraulic potential
    dϕ_dx   = zeros(nx+1, ny)           # hyd pot derivative in x, on (xv, yc)
    dϕ_dy   = zeros(nx, ny+1)           # hyd pot derivative in y, on (xc, yv)
    abs∇ϕx  = zeros(nx-1, ny)           # abs of gradphi on inner (xv, yc)
    abs∇ϕy  = zeros(nx, ny-1)           # abs of gradphi on inner (xc, yv)
    N       = zeros(nx, ny)             # eff pressure
    ϕᵐ      = zeros(nx, ny)
    ϕ⁰      = zeros(nx, ny)
    # B       = zeros(nx, ny)             # bed elevation
    # H       = zeros(nx, ny)             # ice thickness
    qx      = zeros(nx+1, ny)           # flux in x direction
    qy      = zeros(nx, ny+1)           # flux in y direction
    upϕ_x   = falses(nx-1, ny)
    upϕ_y   = falses(nx, ny-1)
    hʷ_up_x = zeros(nx-1, ny)
    hʷ_up_y = zeros(nx, ny-1)
    hᵍ_up_x = zeros(nx-1, ny)
    hᵍ_up_y = zeros(nx, ny-1)
    Δh_up_x = zeros(nx-1, ny)
    Δh_up_y = zeros(nx, ny-1)
    hᵉ_up_x = zeros(nx-1, ny)
    hᵉ_up_y = zeros(nx, ny-1)
    h_up_x = zeros(nx-1, ny)
    h_up_y = zeros(nx, ny-1)
    ii_x    = falses(nx-1, ny)
    ii_y    = falses(nx, ny-1)
    pʷ      = zeros(nx, ny)
    dh      = zeros(nx, ny)

    Nᶜx      = zeros(nx+1, ny)          # eff pressure in channels
    Sx       = zeros(nx+1, ny)          # channel cross-sections
    Sʷx      = zeros(nx+1, ny)          # channel cross-section filled with water
    Rx       = zeros(nx+1, ny)          # channel radius
    Rʷx      = zeros(nx+1, ny)          # channel water-filled height (circular sector apothem)
    Qx       = zeros(nx+1, ny)          # flux through channels !(m^3/s)
    Ξx       = zeros(nx+1, ny)          # channel melt from heat dissipation
    Πx       = zeros(nx+1, ny)          # channel melt from pressure
    fᶜx      = zeros(nx+1, ny)          # switch for channel closure
    dpʷdx    = zeros(nx+1, ny)          # pressure gradient for pressure channel melt

    Nᶜy      = zeros(nx, ny+1)          # eff pressure in channels
    Sy       = zeros(nx, ny+1)          # channel cross-sections
    Sʷy      = zeros(nx, ny+1)          # channel cross-section filled with water
    Ry       = zeros(nx, ny+1)          # channel radius
    Rʷy      = zeros(nx, ny+1)          # channel water-filled height (circular sector apothem)
    Qy       = zeros(nx, ny+1)          # flux through channels !(m^3/s)
    Ξy       = zeros(nx, ny+1)          # channel melt from heat dissipation
    Πy       = zeros(nx, ny+1)          # channel melt from pressure
    fᶜy      = zeros(nx, ny+1)          # switch for channel closure
    dpʷdy    = zeros(nx, ny+1)          # pressure gradient for pressure channel melt

    # topo
    topo_url = "https://data.nsidc.earthdatacloud.nasa.gov/nsidc-cumulus-prod-protected/ICEBRIDGE/IDBMG4/6/1993/01/01/BedMachineGreenland-v6.nc"
    topo_local_path = @__DIR__() * "/input/BedMachineGreenland-v6.nc"
    mkpath(dirname(topo_local_path))
    if !isfile(topo_local_path)
        println("Topo file not found: downloading...")
        download(topo_url, topo_local_path)
        println("Topo download complete")
    else
        println("Topo file already exists: skipping download")
    end

    # ds = NCDataset("input/BedMachineGreenland-v6.nc")
    # @show keys(ds)
    bt = Raster(topo_local_path, name="bed", lazy=true)
    bt_window = bt[X(x_start .. x_end), Y(y_start .. y_end)]
    ht = Raster(topo_local_path, name="thickness", checkmem=false)
    ht_window =  ht[X(x_start .. x_end), Y(y_start .. y_end)]

    bt_resampled = resample(bt_window; size=(nx, ny), method="average")
    ht_resampled = resample(ht_window; size=(nx, ny), method="average")

    Bt = fix_GDAL_reversing_dims(bt_resampled)
    Ht = fix_GDAL_reversing_dims(ht_resampled)

    B = coalesce.(Array(Bt), NaN)
    H = coalesce.(Array(Ht), NaN)

    ϕᵐ = ρʷg * B         #--> B = ϕᵐ / ρʷg
    ϕ⁰ = ϕᵐ + ρⁱg * H    #--> H = (ϕ⁰ - ϕᵐ) / ρⁱg

    # # to plot topo
    # GLMakie.activate!()
    # fig = Figure()
    # axs = Axis(fig[1, 1])
    # heatmap!(axs, xc, yc, H)
    # scatter!(axs, -183083, -2323387, color="cyan")
    # display(fig)
    # CairoMakie.activate!()

    # data from topo
    @. Δh = (H+eps()) * eᵥ * ρⁱ/ρʷ
    Hvx = vcat(H[1:1, :].>0, H[1:end-1, :].+H[2:end, :].> 0, H[end:end, :].>0)   # H mask at xv
    Hvy = hcat(H[:, 1:1].>0, H[:, 1:end-1].+H[:, 2:end].> 0, H[:, end:end].>0)   # H mask at yv
    sl_left     = (H[1, :] .== 0) .& (B[1, :] .< 0)                              # sea-level boundaries
    sl_right    = (H[end, :] .== 0) .& (B[end, :] .< 0)
    sl_low      = (H[:, 1] .== 0) .& (B[:, 1] .< 0)
    sl_up       = (H[:, end] .== 0) .& (B[:, end] .< 0)


    # temperature index model
    c1 = 2e-8
    c2 = -0.006
    T⁰ = 11             # avg early summer temperature at Kangerlussuaq
    elev⁰ = 50          # elevation of Kangerlussuaq weather station
    m = zeros(nx, ny)
    Tᵖ = zeros(nx, ny)
    @. Tᵖ = T⁰ + c2 * (B + H - elev⁰)
    @. m = c1 * max(0, Tᵖ) * (H > 0)

    # IC
    t = 0
    @load @__DIR__() * "/output/nolake_realtopo.jld2" ϕ h hᵍ Δh Sx Sʷx Sy Sʷy qx qy Qx Qy pʷ t_end_days

    # plotting
    curve_pts = [(-178e3, yc[end]), (-183e3, -2323e3), (-187e3, -2334e3), (-195e3, -2341e3), (-205e3, -2347e3), (-239e3, -2360e3), (-249e3, -2363.5e3), (xc[1], -2363.5e3)]
    fig, axs, lns, title, c_x, c_y = plot_2d_gslake_along_curve(xc, yc, xv, yv, ϕᵐ, ϕ⁰, ϕ, Sx, Sʷx, Sy, Sʷy, h, hᵍ, Δh, qx, Qx, pʷ, H, ρⁱg, t, curve_pts)
    display(fig)

    plot_times = 3600 .* [0, 2, 10, 40, 90, 300] 
    plot_id    = 1                                      # plotting time index
    plot_output = Vector{NamedTuple}(undef, length(plot_times))

    dt = 1
    while t < t_end
        @. hᵉ = eᵥ * pʷ / ρʷg    
        @. hʷ = h - hᵉ

        @. ϕ₀ = ρʷg * B + pʷ                # advective terms (pw term diffusive in poro-elastic region)
        @. ϕ₁ = ρʷg * hʷ                    # diffusive term
        @. ϕ = ϕ₀ + ϕ₁

        # nonlinear flow
        @. dϕ_dx[2:end-1, :] = (ϕ[2:end, :] - ϕ[1:end-1, :]) / dx
        @. dϕ_dx[1, :] = 0.0                                                        # no flow         
        @. dϕ_dx[end, :] =  0.0                                                     # no flow         

        @. dϕ_dy[:, 2:end-1] = (ϕ[:, 2:end] - ϕ[:, 1:end-1]) / dy
        @. dϕ_dy[:, 1] = 0.0                                                        # no lateral flow
        @. dϕ_dy[:, end] = 0.0                                                      # no lateral flow

        abs∇ϕx .= sqrt.(dϕ_dx[2:end-1, :].^2 .+ av_y(av_x(dϕ_dy)).^2)
        abs∇ϕy .= sqrt.(av_x(av_y(dϕ_dx)).^2 .+ dϕ_dy[:, 2:end-1].^2)
        
        # regularization through minimum significant potential gradient
        @. abs∇ϕx = max(abs∇ϕx, 10)
        @. abs∇ϕy = max(abs∇ϕy, 10)

        # upwind variables
        @. upϕ_x = ϕ[2:end, :] > ϕ[1:end-1, :]
        @. upϕ_y = ϕ[:, 2:end] > ϕ[:, 1:end-1]
        @. hʷ_up_x = ifelse(upϕ_x, hʷ[2:end, :], hʷ[1:end-1, :])
        @. hʷ_up_y = ifelse(upϕ_y, hʷ[:, 2:end], hʷ[:, 1:end-1])
        @. hᵍ_up_x = ifelse(upϕ_x, hᵍ[2:end, :], hᵍ[1:end-1, :])
        @. hᵍ_up_y = ifelse(upϕ_y, hᵍ[:, 2:end], hᵍ[:, 1:end-1])
        @. Δh_up_x = ifelse(upϕ_x, Δh[2:end, :], Δh[1:end-1, :])
        @. Δh_up_y = ifelse(upϕ_y, Δh[:, 2:end], Δh[:, 1:end-1])
        @. hᵉ_up_x = ifelse(upϕ_x, hᵉ[2:end, :], hᵉ[1:end-1, :])
        @. hᵉ_up_y = ifelse(upϕ_y, hᵉ[:, 2:end], hᵉ[:, 1:end-1])
        @. h_up_x = ifelse(upϕ_x, h[2:end, :], h[1:end-1, :])
        @. h_up_y = ifelse(upϕ_y, h[:, 2:end], h[:, 1:end-1])

        # sheet flow
        # x
        @. qx[2:end-1, :] =  -k * (1 + 0*(Hvx[2:end-1, :]==0)) * hʷ_up_x^αflow * dϕ_dx[2:end-1, :] * (abs∇ϕx)^(βflow-2)
        @. qx[1, :] = 0 
        @. qx[end, :] = 0
        # y
        @. qy[:, 2:end-1] =  -k * (1 + 0*(Hvy[:, 2:end-1]==0)) * hʷ_up_y^αflow * dϕ_dy[:, 2:end-1] * (abs∇ϕy)^(βflow-2)
        @. qy[:, 1] = 0
        @. qy[:, end] = 0

        # channel water-filled section
        # x
        @. Rʷx[2:end-1, :] = hᵉ_up_x / eᵥ
        Rʷx[1, :] = Rʷx[2, :]
        Rʷx[end, :] = Rʷx[end-1, :]
        @. Rx = sqrt(2Sx/π)
        @. Rʷx = min(Rʷx, Rx)
        @. Sʷx = max(0, Sx - (Rx^2 * acos(max(0, Rʷx/(Rx+eps()))) - Rʷx * sqrt(max(0, Rx^2 - Rʷx^2))))
        # y
        @. Rʷy[:, 2:end-1] = hᵉ_up_y / eᵥ
        Rʷy[:, 1] = Rʷy[:, 2]
        Rʷy[:, end] = Rʷy[:, end-1]
        @. Ry = sqrt(2Sy/π)
        @. Rʷy = min(Rʷy, Ry)
        @. Sʷy = max(0, Sy - (Ry^2 * acos(max(0, Rʷy/(Ry+eps()))) - Rʷy * sqrt(max(0, Ry^2 - Rʷy^2))))

        # channel flow
        # x
        @. Qx[2:end-1, :] = -kᶜ * Sʷx[2:end-1, :]^αflow * dϕ_dx[2:end-1, :] * (abs∇ϕx)^(βflow-2)
        @. Qx[1, :] = 0
        @. Qx[end, :] = 0 
        # y
        @. Qy[:, 2:end-1] = -kᶜ * Sʷy[:, 2:end-1]^αflow * dϕ_dy[:, 2:end-1] * (abs∇ϕy)^(βflow-2)
        @. Qy[:, 1] = 0
        @. Qy[:, end] = 0

        # effective diffusivities, effective velocities, dt
        @. ii_x = hᵍ_up_x ≤ h_up_x < hᵍ_up_x + Δh_up_x         # normal pressure region
        @. ii_y = hᵍ_up_y ≤ h_up_y < hᵍ_up_y + Δh_up_y

        D_eff_ou = ρʷg * max(maximum((k .* hʷ_up_x.^αflow .+ kᶜ/dy .* Sʷx[2:end-1, :].^αflow) .* (abs∇ϕx).^(βflow-2)),
                            maximum((k .* hʷ_up_y.^αflow .+ kᶜ/dx .* Sʷy[:, 2:end-1].^αflow) .* (abs∇ϕy).^(βflow-2)))
        D_eff_n = ρʷg / eᵥ * max(maximum((k .* hʷ_up_x[ii_x].^αflow .+ kᶜ/dy .* Sʷx[2:end-1, :][ii_x].^αflow) .* (abs∇ϕx[ii_x]).^(βflow-2), init=0),
                                maximum((k .* hʷ_up_y[ii_y].^αflow .+ kᶜ/dx .* Sʷy[:, 2:end-1][ii_y].^αflow) .* (abs∇ϕy[ii_y]).^(βflow-2), init=0))

        V_eff_ou = k * αflow * max(maximum(hʷ_up_x.^(αflow-1) .* (abs∇ϕx).^(βflow-2) .* abs.(dϕ_dx[2:end-1, :]) .+ abs.(Qx[2:end-1, :]) ./ dy ./ hʷ_up_x),
                                maximum(hʷ_up_y.^(αflow-1) .* (abs∇ϕy).^(βflow-2) .* abs.(dϕ_dy[:, 2:end-1]) .+ abs.(Qy[:, 2:end-1]) ./ dx ./ hʷ_up_y))
        V_eff_n = max(maximum(abs.(qx[2:end-1, :][ii_x]) ./ hʷ_up_x[ii_x] .+ kᶜ*αflow/eᵥ/dy .* Rx[2:end-1, :][ii_x] .* Sʷx[2:end-1, :][ii_x].^(αflow-1) .* (abs∇ϕx[ii_x]).^(βflow-2) .* abs.(dϕ_dx[2:end-1, :][ii_x]), init=0),
                    maximum(abs.(qy[:, 2:end-1][ii_y]) ./ hʷ_up_y[ii_y] .+ kᶜ*αflow/eᵥ/dx .* Ry[:, 2:end-1][ii_y] .* Sʷy[:, 2:end-1][ii_y].^(αflow-1) .* (abs∇ϕy[ii_y]).^(βflow-2) .* abs.(dϕ_dy[:, 2:end-1][ii_y]), init=0))

        dt_drain = 1                                          
        dt_diff_ou = min(dx, dy)^2 / 4D_eff_ou
        dt_diff_n = min(dx, dy)^2 / 4D_eff_n
        dt_adv_ou = min(dx, dy) / 2V_eff_ou
        dt_adv_n = min(dx, dy) / 2V_eff_n
        dt = min(dt_diff_ou, dt_diff_n, dt_adv_ou, dt_adv_n) / 1.1
        if t ≤ 1.4*3600 dt = min(dt_drain, dt) end                        # adjusted for lake drainage

        lake_m = lake_drain(t, xc, yc, dx, dy)

        @. h += dt * ( - (qx[2:end, :] - qx[1:end-1, :]) / dx - (qy[:, 2:end] - qy[:, 1:end-1]) / dy + (H>0) * (-(Qx[2:end, :] - Qx[1:end-1, :]) / dx /dy - (Qy[:, 2:end] - Qy[:, 1:end-1]) / dy / dx + (.5 * ((Ξx[1:end-1, :] + Ξx[2:end, :] + Πx[1:end-1, :] + Πx[2:end, :]) / dy + (Ξy[:, 1:end-1] + Ξy[:, 2:end] + Πy[:, 1:end-1] + Πy[:, 2:end])) / dx) / (ρⁱ*L))  + (H>0) * m + lake_m )

        # prescribing sea-level BCs
        h[1, :][sl_left]    .= -B[1, :][sl_left]
        h[end, :][sl_right] .= -B[end, :][sl_right] 
        h[:, 1][sl_low]     .= -B[:, 1][sl_low] 
        h[:, end][sl_up]    .= -B[:, end][sl_up] 

        # safety net to avoid overshooting to < 0 by large dt 
        @. h = max(h, 0)

        @. pʷ = eos_pw(h, H, hᵍ, Δh, ρⁱg)

        @. N = ρⁱg * H - pʷ

        # hᵍ update, semi-implicit
        @. hᵍ = (dt * u_l * hʳ + hᵍ) / (1 + dt * u_l + dt * A * abs(N)^(nᵍ-1) * N)
        @. hᵍ = clamp(hᵍ, 0, hʳ)

        # channel update
        # x
        @. Nᶜx[2:end-1, :] = .5 * (N[1:end-1, :] + N[2:end, :]) - ρʷg * Rx[2:end-1, :]
        Nᶜx[1, :] = Nᶜx[2, :]
        Nᶜx[end, :] = Nᶜx[end-1, :]
        # y
        @. Nᶜy[:, 2:end-1] = .5 * (N[:, 1:end-1] + N[:, 2:end]) - ρʷg * Ry[:, 2:end-1]
        Nᶜy[:, 1] = Nᶜy[:, 2]
        Nᶜy[:, end] = Nᶜy[:, end-1]

        # x
        @. Ξx = (abs(Qx * dϕ_dx) + abs(lᶜ * qx * dϕ_dx)) * Hvx
        # y
        @. Ξy = (abs(Qy * dϕ_dy) + abs(lᶜ * qy * dϕ_dy)) * Hvy

        # x
        @. dpʷdx[2:end-1, :] = (pʷ[2:end, :] - pʷ[1:end-1, :]) / dx
        dpʷdx[1, :] = dpʷdx[2, :]
        dpʷdx[end, :] = dpʷdx[end-1, :]
        @. fᶜx = Sx > 0 || qx * dpʷdx > 0
        @. Πx = -cᵗ*cʷ*ρʷ *  (Qx + fᶜx * lᶜ * qx) * dpʷdx * Hvx
        # y
        @. dpʷdy[:, 2:end-1] = (pʷ[:, 2:end] - pʷ[:, 1:end-1]) / dy
        dpʷdy[:, 1] = dpʷdy[:, 2]
        dpʷdy[:, end] = dpʷdy[:, end-1]
        @. fᶜy = Sy > 0 || qy * dpʷdy > 0
        @. Πy = -cᵗ*cʷ*ρʷ *  (Qy + fᶜy * lᶜ * qy) * dpʷdy * Hvy

        # S update, semi-implicit
        # x
        @. Sx = (Sx + dt * (Ξx + Πx) / (ρⁱ*L)) / (1 + dt * Aᶜ * abs(Nᶜx)^(nᵍ-1) * Nᶜx ) * Hvx
        @. Sx = max(0, Sx)
        # y
        @. Sy = (Sy + dt * (Ξy + Πy) / (ρⁱ*L)) / (1 + dt * Aᶜ * abs(Nᶜy)^(nᵍ-1) * Nᶜy ) * Hvy
        @. Sy = max(0, Sy)

        # capping S 
        @. Sx = min(Sx, 40)
        @. Sy = min(Sy, 40)

        t += dt
        if t > t_vis
            plot_2d_gslake_along_curve!(lns, title, xc, yc, xv, yv, ϕᵐ, ϕ⁰, ϕ, Sx, Sʷx, Sy, Sʷy, h, hᵍ, Δh, qx, Qx, pʷ, H, ρⁱg, t, c_x, c_y)

            display(fig)
            println("t = ", t / 3600 , " hours, ", "dt = ", dt / 3600 , " hours")
            @show dt_diff_ou, dt_diff_n, dt_adv_ou, dt_adv_n
            t_vis += dt_vis
        end
        if plot_id <= length(plot_times) && t > plot_times[plot_id]
            # add data to output array to plot
            plot_output[plot_id] = (
                ϕ = copy(ϕ),
                h = copy(h),
                hᵍ = copy(hᵍ),
                Δh = copy(Δh),
                Sx = copy(Sx),
                Sʷx = copy(Sʷx),
                Sy = copy(Sy),
                Sʷy = copy(Sʷy),
                pʷ = copy(pʷ),
            )
            plot_id += 1
        end

    end

    fig_heatmaps, fig_lines = multiplot_2d_gslake_along_curve_withzoom(xc, yc, xv, yv, ϕᵐ, ϕ⁰, H, ρⁱg, plot_output, plot_times, curve_pts)
    display(fig_heatmaps)
    display(fig_lines)
    return xc, yc, xv, yv, ϕᵐ, ϕ, ϕ⁰, h, hᵍ, Δh, Sx, Sʷx, Sy, Sʷy, pʷ, H, ρⁱg, nx, ny, Int(round(t_end/3600)), fig_heatmaps, fig_lines, plot_output, plot_times, curve_pts
end

xc, yc, xv, yv, ϕᵐ, ϕ, ϕ⁰, h, hᵍ, Δh, Sx, Sʷx, Sy, Sʷy, pʷ, H, ρⁱg, nx, ny, t_end_h, fig_heatmaps, fig_lines, plot_output, plot_times, curve_pts = glads2()


if save_output
    filename_output = @__DIR__() * "/output/gslake_realtopo_multiplot.jld2"
    filename_fig_heatmaps = @__DIR__() * "/output/gslake_realtopo_heatmaps.png"
    filename_fig_lines = @__DIR__() * "/output/gslake_realtopo_lines.png"
    if isfile(filename_output)
        @warn "File $filename_output already exists, output was not saved!"
    else
        jldsave(filename_output; xc, yc, xv, yv, ϕᵐ, ϕ, ϕ⁰, h, hᵍ, Δh, Sx, Sʷx, Sy, Sʷy, pʷ, H, ρⁱg, nx, ny, t_end_h, plot_output, plot_times, curve_pts)
        println("Saved $filename_output")
    end

    if isfile(filename_fig_heatmaps)
        @warn "Figure $filename_heatmaps already exists, figure was not saved!"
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