# Plot the snapshot saved by glads2_blog.jl.
using CairoMakie, JLD2, Printf

out = joinpath(@__DIR__, "output", "blog")
run_data = JLD2.load(out * ".jld2")
mkpath(out)
# Both rows were simulated; plot the first.
row(key) = run_data[key][:,1]
x = run_data["xc"]/1000; xf = run_data["xv"]/1000
B = row("B"); H = row("H"); gap = row("hᵍ")
hw = row("h") - run_data["eᵥ"] * row("pʷ") / run_data["ρʷg"]
base = B + max.(gap,hw); surface = base + H
ice = H .> 0; ocean = (H .== 0) .& (B .< 0)
pressure = row("pʷ") ./ max.(H*run_data["ρⁱg"],eps())
head = row("ϕ") / run_data["ρʷg"]
col=(;rock="#9B8D7D",rockline="#65594E",ice="#CDE8EF",iceline="#4F8598",
       water="#197EB7",head="#C34F35",ink="#253C48",muted="#667780")
set_theme!(Theme(fontsize=17,backgroundcolor=:white,
                 Axis=(;xgridvisible=false,ygridcolor=(:gray,0.12),
                       topspinevisible=false,rightspinevisible=false)))

summit = argmax(B)
# The first bed minimum after the summit is the inland trough.
basin = findnext(>(0), diff(B), summit)
front = xf[findlast(ice)+1]
sill = basin-1 + argmax(B[basin:findlast(ice)])
lake = ice .& (x .< x[sill]) .& (hw .> gap .+ 0.01)
shelf = ice .& (x .> x[sill]) .& (hw .> 1)
# Mark the calving face and the downstream grid edge explicitly.
profile_ticks = [collect(0:10:front-5); front; xf[end]]

# Shared by the plain profile, inset figures and diagnostics.
function cross_section!(slot; height=420, insets=false, scale=1)
    label(s) = insets ? lowercasefirst(s) : s
    ax=Axis(slot;ylabel=label("Elevation (m)"),xlabel=label("Distance along flowline (km)"),
            xticks=profile_ticks,height=height)
    # Extend the bed from the first/last centres to the domain edges.
    xxbed = [xf[1]; x; xf[end]]
    bed = [B[1]-(B[2]-B[1])/2; B; B[end]+(B[end]-B[end-1])/2]
    floor = minimum(B)-65
    band!(ax,xxbed,fill(floor,length(bed)),bed;color=col.rock)
    # A vertical calving face separates ice and air, not two kinds of water.
    # Duplicate its x coordinate so one continuous band fills the cavity and ocean.
    i,j = findfirst(ice),findlast(ice)
    bedhead = (B[i-1]+B[i])/2
    bedfront = (B[j]+B[j+1])/2
    # Meet the bed at the upper margin. Continue the last half-cell's slope
    # to the calving face instead of drawing a short horizontal ledge.
    edge(v) = v[j]+(v[j]-v[j-1])/2
    xi = [xf[i]; x[ice]; front]
    roof = [bedhead; base[ice]; edge(base)]
    top = [bedhead; surface[ice]; edge(surface)]
    xw = [xi; front; x[ocean]; xf[end]]
    bottom = [bedhead; B[ice]; bedfront; bedfront; B[ocean]; bed[end]]
    waterline = [bedhead; B[ice]+hw[ice]; edge(B+hw); 0.0; B[ocean]+hw[ocean]; 0.0]
    band!(ax,xw,bottom,waterline;color=col.water)
    band!(ax,xi,roof,top;color=col.ice)
    lines!(ax,xi,top;color=col.iceline,linewidth=2)
    lines!(ax,xi,roof;color=col.iceline,linewidth=1.5)
    lines!(ax,[front,front],[roof[end],top[end]];color=col.iceline,linewidth=2)
    lines!(ax,xxbed,bed;color=col.rockline,linewidth=2)
    hlines!(ax,[0];color=(col.ink,0.35),linestyle=:dot)
    wet = ice .| ocean
    lines!(ax,x[wet],head[wet];color=col.head,linestyle=:dash,linewidth=2)
    xlims!(ax,extrema(xf)...)
    ylims!(ax,floor,insets ? (scale == 1 ? 1320 : 1260+110scale) : maximum(B)+110)
    labels = [((front+xf[end])/2,165.0,"Ocean")]
    if !insets
        append!(labels,[(x[summit],B[summit]+25,"Summit"), (19.0,410.0,"Grounded glacier"),
                        (x[basin],265,any(lake) ? "Subglacial lake" : "Overdeepening")])
        text!(ax,x[sill],B[sill]-105;text="Sill",color=:white,fontsize=18,align=(:center,:center))
    else
        push!(labels,(20.5,315.0,"Grounded\nglacier"))
    end
    if any(shelf)
        push!(labels,(insets ? 59 : (x[findfirst(shelf)]+front)/2,165,scale > 1 ? "Ice\nshelf" : "Ice shelf"))
    end
    for (xx,zz,name) in labels
        text!(ax,xx,zz;text=label(name),fontsize=19scale,color=col.ink,align=(:center,:bottom))
    end
    ax
end

function profile_legend!(slot; blog=false, inset_scale=nothing)
    grade = blog ? "Hydraulic grade line" : "Hydraulic head (not a physical surface under pressure)"
    names = ["Ice","Water","Bedrock",grade]
    isnothing(inset_scale) || (names = lowercase.(names))
    Legend(slot,[PolyElement(color=col.ice),PolyElement(color=col.water),
                 PolyElement(color=col.rock),LineElement(color=col.head,linestyle=:dash,linewidth=2)],
           names;orientation=:horizontal,framevisible=false,
           labelsize=blog ? 18*something(inset_scale,1) : 16)
end

# Standalone profile, without the run metadata, sample markers or lower panels.
blog=Figure(size=(1280,490),fontsize=18)
cross_section!(blog[1,1];height=Auto())
profile_legend!(blog[2,1];blog=true)
rowgap!(blog.layout,8)
save(joinpath(out,"blog.png"),blog;px_per_unit=2)
save(joinpath(out,"blog.pdf"),blog)
save(joinpath(out,"blog.svg"),blog)

if any(lake) && any(shelf)
    include("inset_plots.jl")
    inset_plots(out)
end

fig=Figure(size=(1600,1180))
Label(fig[0,:],"One glacier, several drainage regimes";fontsize=33,font=:bold,
      color=col.ink,halign=:left)
Label(fig[1,:],@sprintf("GlaDS-2  •  snapshot at day %.0f  •  two-row strip",run_data["t"]/86400);
      fontsize=17,color=col.muted,halign=:left)
ax=cross_section!(fig[2,1:5])
profile_legend!(fig[3,1:5])

Label(fig[4,:],"Basal close-ups: water and gap depths from the model, with a flat bed and schematic ice roof. Note the different vertical scales.";
      fontsize=16,color=col.muted,halign=:left)
# Select the achieved regimes, rather than attaching names to arbitrary points.
requests=[("A","Free-surface",12.5,ice .& (pressure.<1e-6) .& (H.>1)),
          ("B","Pressurized",25.5,ice .& (x.<x[basin]) .& (pressure.>0.05) .& (pressure.<0.95)),
          ("C","Uplifted lake",x[basin],lake),
          ("D","Floating shelf",front-4.5,shelf),
          ("E","Open ocean",(front+xf[end])/2,ocean)]
for (k,(letter,name,target,mask)) in enumerate(requests)
    ids=findall(mask)
    isempty(ids) && begin
        Label(fig[5,k],"$name\nnot achieved"); continue
    end
    j=ids[argmin(abs.(x[ids].-target))]
    # Schematic local section sampled at the selected cell; the plotted vertical
    # water/gap depths are the actual solution, not a schematic regime claim.
    local a=Axis(fig[5,k];title="$letter  $name",height=175,ylabel=k==1 ? "Depth above bed (m)" : "",
           xticksvisible=false,xticklabelsvisible=false,titlesize=17,yticklabelsize=13)
    roof=max(gap[j],hw[j]); ymax=roof*1.4
    band!(a,[-1,1],[0,0],[hw[j],hw[j]];color=col.water)
    if ice[j]
        band!(a,[-1,1],[roof,roof],[ymax,ymax];color=col.ice)
        lines!(a,[-1,1],[roof,roof];color=col.iceline,linewidth=2)
    end
    lines!(a,[-1,1],[0,0];color=col.rockline,linewidth=3)
    ylims!(a,0,max(ymax,0.001)); xlims!(a,-1,1)
    txt=ice[j] ? @sprintf("x = %.1f km  •  p/pᵢ = %.2f\nwater = %.3g m",x[j],pressure[j],hw[j]) :
                 @sprintf("x = %.1f km\nwater = %.1f m",x[j],hw[j])
    Label(fig[6,k],txt;fontsize=14,color=col.muted)
    z = ice[j] ? base[j] : 0.0
    scatter!(ax,[x[j]],[z];color=col.ink,markersize=8)
    # Keep the first two labels clear of the thin ice and the head curve.
    below = k <= 2
    text!(ax,x[j],z;text=letter,color=below ? :white : col.ink,font=:bold,
          offset=(0,below ? -10 : 9),align=(:center,below ? :top : :bottom),fontsize=18)
end

bottom=GridLayout(fig[7,1:5])
ap=Axis(bottom[1,1];xlabel="Distance (km)",ylabel="Water pressure / overburden",
        xticks=profile_ticks,height=195)
lines!(ap,x[ice],pressure[ice];color=col.head,linewidth=2)
hlines!(ap,[1];color=(col.ink,0.4),linestyle=:dot)
xlims!(ap,extrema(xf)...); ylims!(ap,-0.02,1.08)
aq=Axis(bottom[1,2];xlabel="Distance (km)",ylabel="Discharge per width (m²/s)",
        xticks=profile_ticks,height=195)
dy = step(run_data["yv"])
lines!(aq,xf,row("qx");color=col.water,linewidth=2,label="Sheet / open water")
lines!(aq,xf,row("Qx")/dy;color=col.head,linewidth=2,label="Channels / width")
axislegend(aq;position=:lt,labelsize=13,framevisible=false)
xlims!(aq,extrema(xf)...)
Label(fig[8,:],"Illustrative bed and ice thickness; hydrology evolves freely. Sea level = 0 m. Simulation: glads2_blog.jl.";
      fontsize=15,color=col.muted,halign=:left)
rowgap!(fig.layout,12)
for k in 1:5
    colsize!(fig.layout,k,Relative(0.2))
end
colsize!(bottom,1,Relative(0.65))
save(joinpath(out,"showcase.png"),fig;px_per_unit=1.5)
save(joinpath(out,"showcase.pdf"),fig)

# A compact, unambiguous geometry tuning figure.
geom=Figure(size=(1300,650))
a=Axis(geom[1,1];xlabel="Distance (km)",ylabel="Elevation / head (m)",
       title="Geometry controls: bed, resting-ice surface, and flotation head")
lines!(a,x,B;color=col.rockline,linewidth=3,label="Bed")
lines!(a,x[ice],(B+H)[ice];color=col.iceline,linewidth=2,label="Nominal surface (ice resting on bed)")
lines!(a,x[ice],surface[ice];color=col.ink,linewidth=2,label="Computed ice surface")
lines!(a,x,row("ϕ⁰")/run_data["ρʷg"];color=col.head,linewidth=2,label="Flotation head B + ρᵢH/ρw")
hlines!(a,[0];color=:gray,linestyle=:dot)
axislegend(a;position=:rt,labelsize=14)
save(joinpath(out,"geometry.png"),geom;px_per_unit=1.5)
save(joinpath(out,"geometry.pdf"),geom)

println("Wrote plots to ",out)
