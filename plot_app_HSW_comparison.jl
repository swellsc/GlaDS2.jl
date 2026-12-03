
save_fig = true

ref_dir     = @__DIR__() * "/input/"
input_dir   = @__DIR__() * "/output/"
output_dir  = @__DIR__() * "/output/"

file_idi_4  = input_dir * "HSW_fig6_40mmday.jld2" #"260702_HSW_fig6_40mmday_100nx_600days_1e-5ev.jld2"
file_idi_1  = input_dir * "HSW_fig6_1mmday.jld2" #"261007_HSW_fig6_1mmday_100nx_1000days_1e-5ev.jld2"

ref_idi_4   = ref_dir * "HSW_data_fig6_4.csv"
ref_idi_1   = ref_dir * "HSW_data_fig6_1.csv"

fig, axs = plot_app_HSW_overlaid(file_idi_4, file_idi_1, ref_idi_4, ref_idi_1)
display(fig)


if save_fig
    date_str = Dates.format(today(), "yymmdd")
    filename_fig = output_dir * "HSW_fig6_app_overlaid.png"
    if isfile(filename_fig)
        @warn "File $filename_fig already exists, figure was not saved!"
    else
        mkpath(dirname(filename_fig))
        save(filename_fig, fig)
        println("Saved $filename_fig")
    end
end
