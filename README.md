# GlaDS2.jl
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24825270.svg)](https://doi.org/10.5281/zenodo.24825270)
[Publication in The Cryosphere](https://doi.org/10.5194/tc-20-7531-2026)

This repo includes the code that produced the simulations in the manuscript "GlaDS-2: modeling subglacial drainage including ice uplift and free-surface flow in two dimensions".

## Showcase

![Showcase of GlaDS2 capabilities](showcase/output/blog/blog-7-f150.png)

Example simulation of a tidewater glacier (details in [`showcase/`](showcase/README.md)), the simulation domain spans the whole x-axis, i.e. also ice free and ocean regions. Insets show the drainage system configuration at that location. This simulation is effectively 1D with only two grid cells in the y-direction but note that GlaDS2 is a fully 2D model.

## Install and run

Install Julia, we recommend via `juliaup`: https://julialang.org/downloads/

In a terminal in the directory where this code is located execute:
```
  julia --project
```

Now at the Julia prompt, install the necessary packages:
```
  using Pkg; Pkg.update()
```

Still at the Julia prompt, run "main.jl" to reproduce all results:
```
  include("main.jl")
```

Health warning: this will take a long time to complete.

The `main.jl` file is documented and runs the full set of simulations. It is also possible to run selected subsets individually by extracting the relevant parts.

## Data from 2012 models and original GlaDS

Note that the directory "input/" contains data from Schoof et al. (2012) and Hewitt et al. (2012), to which we compare some of our model results. 

The scripts used to obtain the GlaDS (Werder et al., 2013) results are included in the directory "original-glads-comparison/". The GlaDS output to which we compare our results can be downloaded from: https://doi.org/10.5281/zenodo.24787018 (note the linked file should then be placed into the sub-directory "original-glads-comparison/output/").

## Bedmachine data

Running the simulation of a rapid supraglacial lake drainage on the real topography requires access to BedMachne v6 (Morlighem and et al, 2025), which is available for free under the NASA National Snow and Ice Data Center (NSIDC) Use and Copyright policy (https://nsidc.org/about/data-use-and-copyright).

The way to make to make the automatic download included in the scripts is to create a `.netrc` file with the NSIDC credentials: https://nsidc.org/data/user-resources/help-center/creating-netrc-file-earthdata-login

Alternatively, download the file by hand and place it into the directory `input/BedMachineGreenland-v6.nc`.
