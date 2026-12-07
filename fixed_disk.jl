# Run with julia hinged_disk/fixed_disk.jl
import Pkg
Pkg.activate(@__DIR__; io=devnull)
include("HingedDisk.jl")
import .HingedDisk as HD
using OrdinaryDiffEqSDIRK: KenCarp4
using SciMLBase: ODEFunction, ODEProblem, solve, successful_retcode
using Printf: @printf

function fixed_disk(; n=48, dt=1/128, correct_wall_jump=true)
    # Assign one unknown to each cell with positive area inside the stationary disk.
    cx, cy = HD.CENTER
    grid = HD.cutcell_geometry(n, cx, cy)
    area, A = HD.heated_operator(grid; correct_wall_jump)
    @assert sum(area) ≈ π * HD.R^2

    # Start at relative temperature -1. The final entry accumulates heat from the wall.
    y0 = vcat(-area, 0.0)
    rhs = ODEFunction(HD.mul_heat!; jac=HD.heat_jacobian!, jac_prototype=copy(A))
    problem = ODEProblem(rhs, y0, (0.0, 1.0), A)
    times = [0.25, 0.5, 1.0]
    sol = solve(problem, KenCarp4(); adaptive=false, dt, tstops=times,
                saveat=times, save_start=false, save_everystep=false)
    successful_retcode(sol) || error("KenCarp4 求解失败：$(sol.retcode)")

    @printf("网格 %d × %d，活跃单元 %d，最小面积占整格 %.3g\n",
            n, n, length(area), minimum(area)*n^2)
    println("  t      盘均温度   解析盘均温度    温度 RMS 误差    热量收支残差/容量")
    for (t, y) in zip(sol.t, sol.u)
        T = HD.TWALL .+ HD.DELTA .* (y[eachindex(area)] ./ area)
        radial = HD.radial_reference(t)
        field(x, z) = HD.TWALL + HD.DELTA * radial(hypot(x, z))
        exact = [HD.disk_cell_mean(field, Tuple(p)..., n, cx, cy) for p in grid.cells]
        mean_T = sum(area .* T) / sum(area)
        exact_mean = HD.TINITIAL + HD.analytic_input(t) / sum(area)
        rms = sqrt(sum(area .* (T .- exact).^2) / sum(area))
        stored = sum(area .* (T .- HD.TINITIAL))
        balance = (stored - y[end]) / HD.CAPACITY
        @printf("%.2f     %.7f      %.7f        %.3e          % .3e\n",
                t, mean_T, exact_mean, rms, balance)
        @assert abs(balance) < 1e-9
    end
    return (; grid, area, sol)
end

if abspath(PROGRAM_FILE) == @__FILE__
    fixed_disk()
end
