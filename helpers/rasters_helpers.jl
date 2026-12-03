# Helper functions for working with real topo data using Rasters.jl

function fix_GDAL_reversing_dims(raster; crs=dims(raster)[1].val.crs )
    # if a dim is reversed then re-reverse it
    # https://github.com/rafaqz/Rasters.jl/issues/385
    x,y = dims(raster)
    if y.val.order==DimensionalData.Lookups.ReverseOrdered()
        y = Y(LinRange(y[end],y[1], length(y)))
    else
        y = Y(LinRange(y[1],y[end], length(y)))
    end
    x = X(LinRange(x[1],x[end], length(x)))
    return Raster(reverse(raster.data[:,:],dims=2), (x,y); crs=crs, name=raster.name, refdims=raster.refdims, metadata=Rasters.metadata(raster))
end