
save_fig    = true
input_dir   = @__DIR__() * "/output/"
output_dir  = @__DIR__() * "/output/"

file_ev_1e_6 = input_dir * "gslake_synth_blisterseries_1e-6ev.jld2"
file_ev_1e_5 = input_dir * "gslake_synth_blisterseries_1e-5ev.jld2"
file_ev_1e_4 = input_dir * "gslake_synth_blisterseries_1e-4ev.jld2"
file_ev_1e_3 = input_dir * "gslake_synth_blisterseries_1e-3ev.jld2"
file_ev_1e_2 = input_dir * "gslake_synth_blisterseries_1e-2ev.jld2"

plot_times = 3600 .* [2; 10:10:80; 87]

fig = blisterplot_2d_gslake_evs(file_ev_1e_6, file_ev_1e_5, file_ev_1e_4, file_ev_1e_3, file_ev_1e_2, plot_times)
display(fig)

if save_fig
    filename_fig =  output_dir * "blisterfig_evs.png"
    if isfile(filename_fig)
        @warn "Figure $filename_fig already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig))
        save(filename_fig, fig)
        println("Saved $filename_fig")
    end 
end
