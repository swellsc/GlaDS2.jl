# Main script to reproduce paper results
#___________________________________________________________________
## Run this section first

using CairoMakie, JLD2, CSV, DataFrames, Interpolations, Rasters, NCDatasets, ArchGDAL, MAT
CairoMakie.activate!()

include("plotting.jl")
include("helpers/rasters_helpers.jl")
mkpath(joinpath(@__DIR__, "output"))

#___________________________________________________________________
## Fig 3:

# settings for the whole figure
t_end_days = 1000

# 20 mm/day, sheet only
idi = 3
sheetonly = true
include("glads2_HSW_comparison.jl" )
# 20 mm/day 
idi = 3
sheetonly = false
include("glads2_HSW_comparison.jl" )
# 5 mm/day
idi = 2
sheetonly = false
include("glads2_HSW_comparison.jl" )

# plot all
include("plot_all_main_HSW_comparison.jl")
#___________________________________________________________________
## Fig 4:

# run to steady state
eᵥ = 1e-4
k = 1e-2
melt_mmday = 1
t_end_days = 200
add_noise = false
file_end_str = "_1e-4ev"
include("glads2_synth_nolake.jl")

# run supraglacial lake drainage
include("glads2_synth_gslake_multiplot.jl")

# if ploting supraglacial lake drainage from output, uncomment the line below
# include("multiplot_synth_gslake.jl")

#___________________________________________________________________
## Fig 5:

# settings for the whole figure
k = 1e-2
melt_mmday = 1
add_noise = false

eᵥ = 1e-6
t_end_days = 100
file_end_str = "_1e-6ev"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_evs.jl")

eᵥ = 1e-5
t_end_days = 200
file_end_str = "_1e-5ev"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_evs.jl")

eᵥ = 1e-4
t_end_days = 200
file_end_str = "_1e-4ev"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_evs.jl")

eᵥ = 1e-3
t_end_days = 600
file_end_str = "_1e-3ev"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_evs.jl")

eᵥ = 1e-2
t_end_days = 4000
file_end_str = "_1e-2ev"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_evs.jl")

# plot all
include("plot_blisterseries_evs.jl")

#___________________________________________________________________
## Fig 6:

# settings for the whole figure
eᵥ = 1e-4
melt_mmday = 1
add_noise = false
t_end_days = 200

k = 5e-3
file_end_str = "_5e-3k"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_evs.jl")

k = 1e-2
file_end_str = "_1e-2k"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_evs.jl")

k = 2e-2
file_end_str = "_2e-2k"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_evs.jl")

# plot all
include("plot_blisterseries_k.jl")


#___________________________________________________________________
## Fig 7:

# settings for the whole figure
eᵥ = 1e-4
k = 1e-2

melt_mmday = 20
add_noise = true # noise is needed for channelization, by breaking symmetry on the domain
t_end_days = 800
file_end_str = "_channelized"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_channels.jl")

melt_mmday = 1
add_noise = false
t_end_days = 200
file_end_str = "_unchannelized"
include("glads2_synth_nolake.jl")
include("glads2_synth_gslake_blisterseries_channels.jl")

# plot all
include("plot_blisterseries_channels.jl")

#___________________________________________________________________
## Fig 8 + 9:

# run to steady state
include("glads2_realtopo_nolake.jl")

# plot steady state h
include("plot_realtopo_h.jl")

# plot steady state channel flow
include("plot_realtopo_channels.jl")

# run North Lake drainage
include("glads2_realtopo_gslake_multiplot.jl")

# if plotting North Lake drainage from output, uncomment the line below
# include("multiplot_realtopo_gslake.jl")

#___________________________________________________________________
## Fig A1:

# settings for the whole figure
sheetonly = false

# 40 mm/day 
idi = 4
t_end_days = 600
include("glads2_HSW_comparison.jl" )
# 1 mm/day
idi = 1
t_end_days = 1000
include("glads2_HSW_comparison.jl" )

# plot all
include("plot_app_HSW_comparison.jl")

#___________________________________________________________________
## Fig B1:

include("plot_glads_comparison.jl")

#___________________________________________________________________
## Fig C1 + C2 + C3:

include("plot_app_C.jl")
