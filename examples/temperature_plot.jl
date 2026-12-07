# Draw cell averages on the Cartesian grid and clip them to the exact disk.
# Use SVG so the notebooks need no additional plotting package.
function temperature_plot(grid, temperature; hinge=nothing)
    scale = 480
    margin = 0.03
    extent = 2 * (HD.R + margin)
    x0, y0 = grid.cx - extent/2, grid.cy + extent/2
    sx(x) = scale*(x-x0)/extent
    sy(y) = scale*(y0-y)/extent
    radius = scale*HD.R/extent
    io = IOBuffer()
    print(io, """<svg xmlns="http://www.w3.org/2000/svg" width="400" height="400" viewBox="0 0 480 480">
    <defs><clipPath id="disk"><circle cx="240" cy="240" r="$radius"/></clipPath></defs>
    <g clip-path="url(#disk)">""")
    for (p, T) in zip(grid.cells, temperature)
        i,j = Tuple(p)
        value = clamp((T-HD.TINITIAL)/HD.DELTA, 0, 1)
        color = round.(Int, (1-value).* [41,75,136] .+ value .* [254,208,84])
        x,y = sx((i-1)/grid.n), sy(j/grid.n)
        w = scale/(grid.n*extent)
        print(io,"""<rect x="$x" y="$y" width="$w" height="$w" fill="rgb($(join(color,",")))"/>""")
    end
    print(io,"""</g><circle cx="240" cy="240" r="$radius" fill="none" stroke="#354551"/>""")
    if hinge !== nothing
        x,y = sx(hinge[1]), sy(hinge[2])
        print(io,"""<path d="M $x $y L 240 240" stroke="#354551" fill="none"/>
        <circle cx="$x" cy="$y" r="4" fill="#101820"/>""")
    end
    print(io,"</svg>")
    display(MIME"image/svg+xml"(), String(take!(io)))
    return nothing
end
