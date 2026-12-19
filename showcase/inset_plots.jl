# Schematic shapes, in the same 240-unit coordinates as the original sketches.
# Curves terminate at the circular or rounded-rectangle boundary; each closes
# along that boundary. Draw them as Makie Bézier paths, not raster images.
const inset_shapes = [
    [(:water, "M36.62 37.92 C44.71 43.25 51.85 49.04 59 55 C77 70 77 78 95 87 C122 99 118 119 146 134 C174 149 167 165 190 177 C200.06 182.25 204.76 188.07 210.38 194.3 A117 117 0 1 1 36.62 37.92 Z"),
     (:bed, "M26.56 49.58 C35 55.99 41.8 62.59 50 65 C67 70 65 85 80 93 C93 101 106 99 111 116 C116 133 122 138 137 145 C156 154 154 178 174 183 C187.16 186.29 189.93 198.68 196.56 208.48 A117 117 0 0 1 26.56 49.58 Z")],
    [(:water, "M3.97 105 L142 105 L142 156 L231.32 156 A117 117 0 0 1 3.97 105 Z"),
     (:ice, "M12.66 73.44 C20.1 69.43 27.73 65.95 38 68 C76 75 96 103 142 110 C179.96 115.84 200.87 146.31 232.38 152.54 A117 117 0 0 0 12.66 73.44 Z"),
     (:bed, "M12.66 73.44 C20.1 69.43 27.73 65.95 38 68 C56 72 43 122 79 137 C114 152 122 106 142 110 C163 114 146 168 181 181 C206.73 190.53 214.3 154.66 232.25 152.99 A117 117 0 1 1 12.66 73.44 Z")],
    [(:ice, "M4.82 99.43 C15.07 92.23 24.13 83.31 38 84 C76 85 96 106 142 106 C181 106 202 127 235 128 L236.72 128.11 A117 117 0 0 0 4.82 99.43 Z"),
     (:bed, "M4.82 99.43 C15.07 92.23 24.13 83.31 38 84 C56 85 43 137 79 145 C114 153 122 105 142 106 C163 107 146 163 181 169 C208 174 215 127 235 128 L236.72 128.11 A117 117 0 1 1 4.82 99.43 Z")],
    [(:ice, "M3 91.39 C21.85 91.95 32.12 85.52 52 88 C76 91 83 97 108 95 C133 93 140 87 165 90 C190 93 187 96 208 91 C223.23 87.37 227.94 86.9 237 88.06 V9 A6 6 0 0 0 231 3 H9 A6 6 0 0 0 3 9 Z"),
     (:bed, "M3 105.88 C21.59 105.64 31.32 98.69 52 102 C77 106 83 113 108 109 C133 105 139 101 165 105 C191 109 187 111 208 105 C223.23 100.65 227.94 100.5 237 101.9 V171 A6 6 0 0 1 231 177 H9 A6 6 0 0 1 3 171 Z")],
    [(:ice, "M3 91.39 C21.85 91.95 32.12 85.52 52 88 C76 91 61 90 69 91 C73 91 74 89 75 84 C80 27 156 23 165 85 C165.67 88.33 167.67 90.33 171 91 C186 94 193 95 208 91 C219.21 88.01 225.96 87.25 237 88.32 V9 A6 6 0 0 0 231 3 H9 A6 6 0 0 0 3 9 Z"),
     (:bed, "M3 105.88 C21.59 105.64 31.32 98.69 52 102 C77 106 83 113 108 109 C133 105 139 101 165 105 C191 109 187 111 208 105 C223.23 100.65 227.94 100.5 237 101.9 V171 A6 6 0 0 1 231 177 H9 A6 6 0 0 1 3 171 Z")],
    [(:ice, "M12.88 72.95 C46.96 72.81 82.33 72.36 118.12 71.75 C153.82 71.14 189.92 70.36 225.57 69.56 A117 117 0 0 0 12.88 72.95 Z"),
     (:bed, "M12.18 165.44 C35.79 170.8 51.97 179.56 73 178 C100 176 107 186 129 184 C151 182 157 175 180 179 C196.95 181.95 209.02 172.94 227.4 166.4 A117 117 0 0 1 12.18 165.44 Z")],
    [(:ice, "M16.43 65.58 C18.46 66.05 20.61 66.81 23 68 C39 74 49 89 65 92 C81 95 92 115 111 116 C140.69 116.9 185.76 104.85 233.83 92.95 A117 117 0 0 0 16.43 65.58 Z"),
     (:bed, "M16.43 65.58 C18.46 66.05 20.61 66.81 23 68 C31 71 27 98 42 100 C57 102 54 90 65 92 C77 94 68 125 86 129 C104 133 100 115 111 116 C130 118 124 151 146 163 C168 175 164 184 185 193 C191.91 195.96 196.98 199.57 202.09 203.37 A117 117 0 0 1 16.43 65.58 Z")],
]

# Makie's path parser supports curves, but its arc conversion is unreliable
# for semicircles in this version. Replace the circular arcs by cubic curves.
function inset_path(path)
    tokens = collect(eachmatch(r"([A-Z])([^A-Z]*)", path))
    out = IOBuffer()
    x, y = 0.0, 0.0
    for token in tokens
        cmd, text = token.captures
        v = parse.(Float64, split(strip(text)))
        if cmd == "A"
            radius, large, sweep, xe, ye = v[1], Int(v[4]), Int(v[5]), v[6], v[7]
            dx, dy = (x-xe)/2, (y-ye)/2
            factor = (large == sweep ? -1 : 1) * sqrt(max(0, (radius^2-dx^2-dy^2)/(dx^2+dy^2)))
            cx, cy = (x+xe)/2 + factor*dy, (y+ye)/2 - factor*dx
            start = atan(y-cy,x-cx)
            delta = atan(ye-cy,xe-cx)-start
            sweep == 1 && delta < 0 && (delta += 2pi)
            sweep == 0 && delta > 0 && (delta -= 2pi)
            count = ceil(Int,abs(delta)/(pi/2))
            for i in 1:count
                a, b = start+(i-1)*delta/count, start+i*delta/count
                k = 4/3*tan((b-a)/4)
                print(out, " C ", cx+radius*(cos(a)-k*sin(a)), " ", cy+radius*(sin(a)+k*cos(a)),
                      " ", cx+radius*(cos(b)+k*sin(b)), " ", cy+radius*(sin(b)-k*cos(b)),
                      " ", cx+radius*cos(b), " ", cy+radius*sin(b))
            end
            x,y = xe,ye
        else
            print(out," ",cmd," ",text)
            if cmd == "H"; x = v[end]
            elseif cmd == "V"; y = v[end]
            elseif cmd != "Z"; x,y = v[end-1:end]
            end
        end
    end
    BezierPath(String(take!(out)))
end

function draw_inset!(scene, id, center, width)
    rect = id in (4,5)
    height = rect ? 180 : 240
    scale = width/120
    # Flip the sketch's downward y-axis to Makie's upward pixel coordinates.
    transform(path) = Makie.translate(Makie.scale(path, Vec2d(scale,-scale)),
                                      Vec2d(center[1]-120scale,center[2]+height*scale/2))
    outline = rect ? inset_path("M9 3 H231 A6 6 0 0 1 237 9 V171 A6 6 0 0 1 231 177 H9 A6 6 0 0 1 3 171 V9 A6 6 0 0 1 9 3 Z") :
              inset_path("M3 120 A117 117 0 1 0 237 120 A117 117 0 1 0 3 120 Z")
    colors = (water=(col.water,"#115F8D"), ice=(col.ice,col.iceline), bed=(col.rock,col.rockline))
    bg = poly!(scene, transform(outline); space=:pixel, color=id in (1,2) ? :white : col.water, strokewidth=0)
    translate!(bg,0,0,100)
    for (layer, commands) in inset_shapes[id]
        fill, stroke = getproperty(colors,layer)
        shape = poly!(scene, transform(inset_path(commands)); space=:pixel, color=fill, strokecolor=stroke, strokewidth=2.4scale)
        translate!(shape,0,0,101)
    end
    border = poly!(scene, transform(outline); space=:pixel, color=:transparent, strokecolor=col.ink, strokewidth=3.5scale)
    translate!(border,0,0,102)
end

function inset_plots(out)
    gl = findfirst(shelf)
    for scale in (1,1.5,2), n in (5,7)
        big = scale > 1
        suffix = big ? "-f$(Int(100scale))" : ""
        fs = 18scale
        captions = big ?
            ("subaerial\nstream", "partially filled\ncavities", "pressurized\ncavities",
             "cavities\nonly\n(transverse\nsection)", "cavities and\nr-channel\n(transverse\nsection)",
             "subglacial\nlake", "grounding\nzone") :
            ("subaerial stream", "partially filled cavities", "pressurized cavities",
             "cavities only\n(transverse section)", "cavities and r-channel\n(transverse section)",
             "subglacial lake", "grounding zone")
        badges = Tuple{Point2d,Int}[]
        height = scale == 1 ? 681 : scale == 1.5 ? 795 : 890
        f = Figure(size=(1480,height),fontsize=fs,figure_padding=(16,fs,16,16))
        ax = cross_section!(f[1,1];height=Auto(),insets=true,scale)
        # Leave space under the axis for the two transverse captions, without
        # changing the height of the profile or moving its distance ticks.
        pad = n == 7 ? (big ? 555 : 445) : 0
        ax.xlabelvisible = false
        Label(f[2,1],ax.xlabel[];fontsize=fs,tellwidth=false,padding=(pad,0,0,0))
        key = profile_legend!(f[3,1];blog=true,inset_scale=scale)
        key.margin = (pad,0,0,0)
        if scale == 2
            key.nbanks = 2
        end
        rowgap!(f.layout,1,big ? 24 : 4)
        rowgap!(f.layout,2,scale == 1.5 ? 30 : 8)
        # Use display units for tangent geometry so the profile's vertical
        # exaggeration doesn't distort the circular lenses or their targets.
        Makie.update_state_before_display!(f)
        sx,sy = widths(ax.scene.viewport[]) ./ widths(ax.finallimits[])
        origin = ax.scene.viewport[].origin - ax.finallimits[].origin .* Vec2d(sx,sy)
        function lens(id,km,cx,cy; transverse=false)
            j = searchsortedlast(x,km)
            # Interpolate the bed for channel faces and the grounding zone.
            z = B[j]+(B[j+1]-B[j])*(km-x[j])/(x[j+1]-x[j])
            id == 6 && (z += hw[j]/2)
            target = Point2d(km*sx,z*sy)
            center = Point2d(cx*sx,cy*sy)
            # Extend the lake selection into both bedrock and overlying ice.
            r = id == 6 ? hw[j]*sy/2 + 9 : id == 7 ? 14.0 : transverse ? 8.0 : 10.0
            w = transverse ? min(76.0,5sx-0.6fs-6) : 74.0
            h = transverse ? w*0.75 : w
            data(p) = Point2d(p[1]/sx,p[2]/sy)
            for side in (-1,1)
                # Common outer tangents for circles; connect the rectangular
                # cross sections to the sampling sites via their top corners.
                dest = transverse ? center + Vec2d(side*(w-4),h-3) : center
                d = dest-target
                dist = hypot(d...)
                u = d/dist
                a = (r-(transverse ? 0 : 0.977w))/dist
                normal = a*u + (transverse ? -side : side)*sqrt(1-a^2)*Vec2d(u[2],-u[1])
                stop = transverse ? dest : center + 0.977w*normal
                lines!(ax,[data(target+r*normal),data(stop)];color=(col.ink,0.78),linewidth=1.55)
            end
            lines!(ax,[data(target+r*Vec2d(cos(t),sin(t))) for t in range(0,2pi;length=81)];
                   color=col.ink,linewidth=2)
            # The figure scene is not clipped at the bottom axis spine.
            px,py = origin + center
            draw_inset!(f.scene,id,Point2d(px,py),w)
            offset = transverse && big ? (id == 4 ? -22 : 20) : 0
            # Clear the adjacent 20 and 30 km tick labels at double size.
            gap = scale == 2 ? 20 : 7
            labelpos = Point2d(px+offset,py + (transverse ? -h-gap : h+10))
            text!(f.scene,labelpos;text=captions[id],fontsize=fs,space=:pixel,
                  align=(:center,transverse ? :top : :bottom),color=col.ink)
            badge = center + (transverse ? Vec2d(-w+2,h-2) : Vec2d(-0.74w,0.66h))
            push!(badges,(origin + badge,length(badges)+1))
        end
        round_y, transverse_y = 945, -295
        lens(1,4.5,9.5,round_y)
        lens(2,10.5,20.6,round_y)
        lens(3,22.5,33.8,round_y)
        lens(6,x[basin],45.0,round_y)
        # The plotted ice base peels away from the bed at the last grounded
        # center, half a grid cell upstream of the first floating cell's face.
        lens(7,x[gl-1],56.0,round_y)
        if n == 7
            lens(4,25.5,15,transverse_y;transverse=true)
            lens(5,30,25,transverse_y;transverse=true)
        end
        function save_insets(name)
            save(joinpath(out,name*".png"),f;px_per_unit=2)
            save(joinpath(out,name*".pdf"),f)
            save(joinpath(out,name*".svg"),f)
        end
        save_insets("blog-$n$suffix")
        for (pos,num) in badges
            dot = scatter!(f.scene,[pos];space=:pixel,color=col.ink,markersize=30scale,strokewidth=1.5,strokecolor=:white)
            digit = text!(f.scene,pos;text=string(num),space=:pixel,align=(:center,:center),color=:white,font=:bold,fontsize=fs)
            translate!(dot,0,0,103)
            translate!(digit,0,0,104)
        end
        save_insets("blog-$n-num$suffix")
    end
end
