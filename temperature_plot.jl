using Plots: cgrad, heatmap, plot, plot!, scatter!, annotate!, text, mm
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

# Each panel uses one physical time. Its two labels are measured refinement rates.
function convergence_plot(resolutions, times, errors)
    # Use the same axis limits at all three times so slopes can be compared visually.
    guide_ratio = (first(resolutions) / last(resolutions))^4
    lower = min(minimum(errors), minimum(errors[1,:]) * guide_ratio) / 2
    upper = 3 * maximum(errors)
    panels = map(eachindex(times)) do j
        e = errors[:,j]
        rates = log.(e[1:end-1] ./ e[2:end]) ./ log.(resolutions[2:end] ./ resolutions[1:end-1])
        guide = e[1] .* (resolutions[1] ./ resolutions).^4
        p = plot(resolutions, e; xscale=:log10, yscale=:log10, marker=:circle,
                 color=:teal, linewidth=2, label="Measured RMS",
                 title=@sprintf("t = %.2f", times[j]), xlabel="Grid cells per side",
                 ylabel=(j == 1 ? "Area-weighted temperature RMS error" : ""),
                 xticks=(resolutions, string.(resolutions)), xlims=(first(resolutions)/1.2, last(resolutions)*1.2),
                 ylims=(lower, upper),
                 legend=(j == 1 ? :bottomleft : false), legendfontsize=7)
        plot!(p, resolutions, guide; color=:gray, linestyle=:dash, label="Fourth-order guide")
        for i in eachindex(rates)
            x = sqrt(resolutions[i] * resolutions[i+1])
            y = sqrt(e[i] * e[i+1])
            annotate!(p, x, 2*y, text(@sprintf("p = %.2f", rates[i]), 9, :black))
        end
        p
    end
    return plot(panels...; layout=(1,length(panels)), size=(1080,390),
                left_margin=6mm, bottom_margin=6mm, top_margin=3mm, right_margin=2mm)
end
