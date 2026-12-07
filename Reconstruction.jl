# Convert a cubic fit into one flux weight per cell or wall observation.
function wls_stencil(geo, i, j, di, dj, target)
    for radius in 3:5
        rows = Moment[]
        weights = Float64[]
        indices = Int[]

        # Each cell contributes its average. A cut cell also supplies a wall row.
        xs = max(1, i-radius):min(geo.n, i+di+radius)
        ys = max(1, j-radius):min(geo.n, j+dj+radius)
        for y in ys, x in xs
            from_cell = abs(x-i) + abs(y-j)
            from_neighbor = abs(x-i-di) + abs(y-j-dj)
            min(from_cell, from_neighbor) + di + dj > radius && continue
            id = geo.ids[x,y]
            iszero(id) && continue

            dx, dy = x-i-di/2, y-j-dj/2
            weight = max(1.0, hypot(dx, dy))^(-5)
            push!(rows, shift_moments(geo.vol[x,y], dx, dy))
            push!(weights, weight)
            push!(indices, id)
            if geo.angle[x,y] > 0
                push!(rows, shift_moments(geo.wall[x,y], dx, dy))
                push!(weights, weight)
                push!(indices, 0)  # A wall observation has no cell ID.
            end
        end

        # A cubic in 2D needs ten independent columns. Widen the fit if needed.
        length(rows) >= 10 || continue
        A = [weights[k]*rows[k][p] for k in eachindex(rows), p in 1:10]
        F = svd(A)
        last(F.S) < 1e-11*first(F.S) && continue

        # target has one entry per basis function; s has one per observation.
        basis_factors = (F.Vt * collect(target)) ./ F.S
        s = weights .* (F.U * basis_factors)
        defect = maximum(abs, A' * (s ./ weights) .- collect(target))
        defect < 2e-10 || error("Polynomial reproduction defect: $defect")
        return indices, s
    end
    error("No full-rank neighborhood at ($i,$j)")
end

# Build the flux weights on the open part of one shared face.
function face_stencil(geo, i, j, di, dj)
    target = disk_face_target(geo, i, j, di, dj)
    target == ZERO && return Int[],Float64[]
    return wls_stencil(geo,i,j,di,dj,target)
end

# Integrate the normal derivative of each basis function over the open face.
function disk_face_target(geo, i, j, di, dj)
    n = geo.n
    if di == 1  # Vertical face: x is fixed, y varies along the face.
        offset = i/n - geo.cx
        tangent = (j-0.5)/n - geo.cy
    else
        offset = j/n - geo.cy
        tangent = (i-0.5)/n - geo.cx
    end
    abs(offset) < R || return ZERO
    span = sqrt(R^2 - offset^2)
    a = max(-0.5, n*(-span-tangent))
    b = min( 0.5, n*( span-tangent))
    b <= a && return ZERO

    # Two Gauss points integrate the derivative of a cubic exactly.
    target = ZERO
    for z in (-1/sqrt(3),1/sqrt(3))
        v = (a+b+(b-a)*z)/2
        target = target .+ ((b-a)/2) .* normal_basis(dj*v,di*v,di,dj)
    end
    return target
end
