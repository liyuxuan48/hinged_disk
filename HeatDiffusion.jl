# Assemble the heat exchange across shared faces. Visit each face once.
function conduction(geo)
    rows, cols, values = Int[], Int[], Float64[]
    for (cell, p) in enumerate(geo.cells)
        i, j = Tuple(p)
        for (di, dj) in ((1, 0), (0, 1))
            neighbor = geo.ids[i+di, j+dj]  # The disk is inside the unit square.
            iszero(neighbor) && continue
            ids, weights = face_stencil(geo, i, j, di, dj)
            for (id, weight) in zip(ids, weights)
                iszero(id) && continue  # Prescribed relative wall data are zero.
                flux = ALPHA * weight
                push!(rows, cell, neighbor)
                push!(cols, id, id)
                push!(values, flux, -flux)
            end
        end
    end
    n_cells = length(geo.cells)
    K = sparse(rows, cols, values, n_cells, n_cells)
    @assert maximum(abs, vec(sum(K, dims=1))) < 1e-11
    return K
end

# Add heat entering through the disk wall, one boundary cell at a time.
function wall_conduction(g; correct_wall_jump=true)
    rows, cols, values = Int[], Int[], Float64[]
    for (cell, p) in enumerate(g.cells)
        iszero(g.angle[p]) && continue
        i, j = Tuple(p)
        # Integrate the fitted normal derivative over the true arc (Eq. 3.5).
        # The basis uses mesh-width coordinates, so use the arc length in mesh widths.
        arc_length = g.n * R * g.angle[p]
        slope = g.wall_gradient[p]
        if correct_wall_jump
            mx, my = g.vol[p][2:3]
            x = (i - 0.5 + mx) / g.n - g.cx
            y = (j - 0.5 + my) / g.n - g.cy
            distance = g.n * (R - hypot(x, y))

            # Add the fitted part of the jump to the slope and the measured
            # cell term to the matrix. The prescribed relative wall value is zero.
            slope = slope .+ (g.vol[p] .- g.wall[p]) ./ distance
            push!(rows, cell)
            push!(cols, cell)
            push!(values, -ALPHA * arc_length / distance)
        end
        target = arc_length .* slope
        ids, weights = wls_stencil(g, i, j, 0, 0, target)
        for (id, weight) in zip(ids, weights)
            iszero(id) && continue
            push!(rows, cell)
            push!(cols, id)
            push!(values, ALPHA * weight)
        end
    end
    n_cells = length(g.cells)
    return sparse(rows, cols, values, n_cells, n_cells)
end

function heated_operator(g; correct_wall_jump=true)
    interior = conduction(g)
    wall = wall_conduction(g; correct_wall_jump)
    area = g.area[g.cells]

    # A cell stores heat = area * relative temperature. Divide by area to
    # apply the flux weights to temperature. The last row tracks wall input.
    cell_rates = interior + wall
    wall_rate = vec(sum(wall, dims=1))
    rates = [cell_rates; sparse(transpose(DELTA .* wall_rate))] * Diagonal(1 ./ area)
    operator = hcat(rates, spzeros(length(area) + 1, 1))
    return (; area, operator)
end

mul_heat!(dy, y, A, t) = mul!(dy, A, y)
heat_jacobian!(J, y, A, t) = copyto!(J, A)
