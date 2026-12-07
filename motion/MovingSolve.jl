# Land exactly on the quarter, half and final reporting times.
function motion_times(n)
    half = ceil(Int, n*2R*pi*ARC/0.8)
    times = [0.0]
    for (stop, count) in ((0.25, cld(half,2)), (0.5, cld(half,2)), (1.0, half))
        append!(times, range(last(times), stop; length=count+1)[2:end])
    end
    return times
end

# Cell counts change as the disk moves. Keep the last slot for cumulative wall heat.
function padded_operator(grid, capacity)
    A = heated_operator(grid).operator
    cell_count = size(A,1)-1
    @assert cell_count <= capacity
    rows, cols, values = findnz(A)
    replace!(rows, cell_count+1 => capacity+1)
    return sparse(rows, cols, values, capacity+1, capacity+1)
end

function moving_disk(; n=24, on_snapshot=nothing)
    times = motion_times(n)
    geo = geometry(n, 0.0)
    areas = geo.g.area[geo.g.cells]
    capacity = ceil(Int, π*(n*R+sqrt(2))^2)
    state = zeros(capacity+1)
    state[eachindex(areas)] .= -areas
    fresh = 0
    max_balance = 0.0
    reports = NamedTuple[]
    # Record the initial field before the first remap changes the active cells.
    if on_snapshot !== nothing
        on_snapshot(0.0, geo.g, fill(TINITIAL, length(areas)))
    end

    # Rotate first, transfer cell-integrated relative heat, then assemble conduction.
    function prepare!(y, k)
        next = geometry(n, angle(times[k]))
        fresh += count(p -> geo.g.ids[p] == 0, next.g.cells)
        temperature = y[eachindex(areas)] ./ areas
        heat, _ = remap(geo, next, reshape(temperature,:,1); initially_uniform=k==2)
        @assert isapprox(sum(heat), sum(y[eachindex(areas)]); atol=1e-12, rtol=0)
        fill!(view(y,1:capacity), 0.0)
        y[1:length(heat)] .= vec(heat)
        geo = next
        areas = geo.g.area[geo.g.cells]
        return padded_operator(geo.g, capacity)
    end

    operator = Ref(prepare!(state, 2))
    k = Ref(2)
    function finish_step!(integrator)
        t, y = times[k[]], integrator.u
        field = TWALL .+ DELTA .* y[eachindex(areas)] ./ areas
        # The field and geometry here both belong to the completed interval.
        if on_snapshot !== nothing
            on_snapshot(t, geo.g, field)
        end
        stored = dot(areas, field .- TINITIAL)
        balance = (stored-y[end])/CAPACITY
        max_balance = max(max_balance, abs(balance))
        if t in (0.25, 0.5, 1.0)
            reference = radial_reference(t)
            exact(x,y) = TWALL + DELTA*reference(hypot(x,y))
            g = geo.g
            means = [disk_cell_mean(exact, Tuple(p)..., n, g.cx, g.cy) for p in g.cells]
            rms = sqrt(dot(areas, (field .- means).^2)/sum(areas))
            push!(reports, (; t, angle=geo.θ, grid=g, temperature=field, rms, balance, fresh))
        end
        k[] += 1
        if k[] <= length(times)
            operator[] = prepare!(y, k[])
            u_modified!(integrator, true)
        end
    end
    event = DiscreteCallback((u,t,i) -> t == times[min(k[],end)], finish_step!;
                             save_positions=(false,false))
    rate!(dy,y,A,t) = mul!(dy,A[],y)
    jacobian!(J,y,A,t) = copyto!(J,A[])
    rhs = ODEFunction(rate!; jac=jacobian!, jac_prototype=copy(operator[]))
    problem = ODEProblem(rhs,state,(0.0,1.0),operator)
    sol = solve(problem, KenCarp4(); callback=event, tstops=times[2:end],
                dt=2maximum(diff(times)), adaptive=false, save_everystep=false,
                save_start=false, dense=false)
    @assert successful_retcode(sol) && sol.stats.naccept == length(times)-1
    @assert length(reports) == 3 && fresh > 0 && max_balance < 1e-9
    return (; reports, steps=sol.stats.naccept, fresh, max_balance)
end
