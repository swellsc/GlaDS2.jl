# Summit-to-ocean example

From the repository root, with the Julia project dependencies installed:

```julia
include("showcase/glads2_blog.jl")  # simulation
include("showcase/plot_blog.jl")    # figures; can be rerun independently
```

`glads2_blog.jl` is based on `../glads2_realtopo_nolake.jl`. It runs the 2D
model on a 68 × 2 km strip with uniform 5 mm/day input, free drainage at the
left boundary and a fixed sea-level reservoir at the right. No external
topography data are needed.

Edit `days = 100` and `filled_lake = true` in the simulation script. The
latter initializes only the inland lake at 101 m hydraulic head. The model
then runs forward freely. The result is a snapshot, not a steady-state claim.
Move or delete `output/blog.jld2` before saving a new run.

Figures go to `output/blog/`. The seven schematic insets are drawn with
Makie in `inset_plots.jl`; no additional SVG renderer is needed.
