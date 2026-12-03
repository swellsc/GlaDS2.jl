
save_fig = true

output_dir = @__DIR__() * "/output/"
input_dir   = @__DIR__() * "/input/"

file_idi_3_sheetonly    = output_dir * "HSW_fig6_20mmday_sheetonly.jld2"
file_idi_3              = output_dir * "HSW_fig6_20mmday.jld2"
file_idi_2              = output_dir * "HSW_fig6_5mmday.jld2"

ref_idi_3_sheetonly     = input_dir * "HSW_data_fig6_3_sheetonly.csv"
ref_idi_3               = input_dir * "HSW_data_fig6_3.csv"
ref_idi_2               = input_dir * "HSW_data_fig6_2.csv"



fig, axs = plot_all_main_HSW_overlaid(file_idi_3_sheetonly, file_idi_3, file_idi_2, ref_idi_3_sheetonly, ref_idi_3, ref_idi_2)
display(fig)


if save_fig
    filename_fig = @__DIR__() * "/output/HSW_fig6_all_main_overlaid.png"
    if isfile(filename_fig)
        @warn "File $filename_fig already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig))
        save(filename_fig, fig)
        println("Saved $filename_fig")
    end
end



