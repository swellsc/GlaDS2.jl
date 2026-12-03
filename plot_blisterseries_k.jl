
save_fig    = true
input_dir   = @__DIR__() * "/output/"
output_dir  = @__DIR__() * "/output/"

file_k_5e_3 = input_dir * "gslake_synth_blisterseries_5e-3k.jld2"
file_k_1e_2 = input_dir * "gslake_synth_blisterseries_1e-2k.jld2"
file_k_2e_2 = input_dir * "gslake_synth_blisterseries_2e-2k.jld2"

plot_times = 3600 .* [2; 10:20:170]

fig = blisterplot_2d_gslake_k(file_k_5e_3, file_k_1e_2, file_k_2e_2, plot_times)
display(fig)

if save_fig
    filename_fig = output_dir * "blisterfig_k.png"
    if isfile(filename_fig)
        @warn "Figure $filename_fig already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig))
        save(filename_fig, fig)
        println("Saved $filename_fig")
    end 

end