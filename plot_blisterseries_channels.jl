
save_fig    = true
input_dir   = @__DIR__() * "/output/"
output_dir  = @__DIR__() * "/output/"

file_channelized    = input_dir * "gslake_synth_blisterseries_channelized.jld2"
file_unchannelized  = input_dir * "gslake_synth_blisterseries_unchannelized.jld2"

plot_times = 3600 .* [2; 10:10:80; 87]

fig = blisterplot_2d_gslake_channels(file_channelized, file_unchannelized, plot_times)
display(fig)

if save_fig
    filename_fig =  output_dir * "blisterfig_channels.png"
    if isfile(filename_fig)
        @warn "Figure $filename_fig already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig))
        save(filename_fig, fig)
        println("Saved $filename_fig")
    end 
end