using Plots: cgrad, heatmap, plot!, scatter!
using Printf: @sprintf

# Sample each cell average inside the exact circle. Outside the disk stays blank.
function temperature_plot(grid, temperature, t; hinge=nothing)
    x = range(0.16, 0.75; length=240)
    y = range(0.12, 0.71; length=240)
    cells = fill(NaN, grid.n, grid.n)
    cells[grid.cells] = temperature
    values = fill(NaN, length(y), length(x))
    for (ix, px) in enumerate(x), (iy, py) in enumerate(y)
        if hypot(px-grid.cx, py-grid.cy) <= HD.R
            i, j = floor(Int, px*grid.n)+1, floor(Int, py*grid.n)+1
            values[iy,ix] = cells[i,j]
        end
    end

    # Fixed physical axes and temperature limits make all frames comparable.
    p = heatmap(x, y, values; aspect_ratio=:equal, xlims=extrema(x), ylims=extrema(y),
                color=cgrad([:midnightblue, :teal, :gold]), clims=(HD.TINITIAL, HD.TWALL),
                colorbar=true, colorbar_title="T", xlabel="x", ylabel="y", legend=false,
                title=@sprintf("Disk temperature   |   t = %.3f", t), size=(560,440))
    θ = range(0, 2π; length=240)
    plot!(p, grid.cx .+ HD.R*cos.(θ), grid.cy .+ HD.R*sin.(θ); color=:black, lw=1)
    if hinge !== nothing
        plot!(p, [hinge[1],grid.cx], [hinge[2],grid.cy]; color=:black, lw=1)
        scatter!(p, [hinge[1]], [hinge[2]]; color=:black, markersize=3)
    end
    return p
end
