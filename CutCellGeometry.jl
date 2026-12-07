# Integrate over each part of a grid cell inside the disk, including its circular wall.
function disk_rectangle(xlo, xhi, ylo, yhi)
    r = R
    a, b = max(xlo, -r), min(xhi, r)
    (a >= b || ylo >= r || yhi <= -r) && return 0.0
    near_x = clamp(0.0, a, b)
    near_y = clamp(0.0, ylo, yhi)
    near_x^2 + near_y^2 >= r^2 && return 0.0
    if max(a^2,b^2) + max(ylo^2,yhi^2) <= r^2
        return (b-a)*(yhi-ylo)
    end
    breaks = [a, b]
    for edge in (ylo,yhi)
        abs(edge) >= r && continue
        x = sqrt(r^2-edge^2)
        for cross in (-x,x)
            a < cross < b && push!(breaks, cross)
        end
    end
    sort!(breaks)
    arc(x) = sqrt(max(0.0,(r-x)*(r+x)))
    primitive(x) = (x*arc(x) + r^2*asin(clamp(x/r,-1.0,1.0)))/2
    area = 0.0
    for k in 2:length(breaks)
        u, v = breaks[k-1], breaks[k]
        s = arc((u+v)/2)
        min(yhi,s) <= max(ylo,-s) && continue
        top_arc, bottom_arc = yhi > s, ylo < -s
        constant = (top_arc ? 0.0 : yhi) - (bottom_arc ? 0.0 : ylo)
        arcs = Int(top_arc) + Int(bottom_arc)
        area += constant*(v-u) + arcs*(primitive(v)-primitive(u))
    end
    return area
end

function disk_areas(n, cx, cy)
    h = 1/n
    areas = zeros(n,n)
    for j in 1:n, i in 1:n
        areas[i,j] = disk_rectangle((i-1)*h-cx, i*h-cx,
                                    (j-1)*h-cy, j*h-cy)
    end
    return areas
end


# Each row stores the averages of the ten terms in basis(x,y), in the same order.
const Moment = NTuple{10,Float64}
const FULL = (1.,0.,0.,1/12,0.,1/12,0.,0.,0.,0.)
const ZERO = ntuple(_->0.,10)
basis(x,y) = (1.,x,y,x*x,x*y,y*y,x^3,x*x*y,x*y*y,y^3)
normal_basis(x,y,nx,ny) = (0.,nx,ny,2x*nx,y*nx+x*ny,2y*ny,3x*x*nx,
                            2x*y*nx+x*x*ny,y*y*nx+2x*y*ny,3y*y*ny)
# Translate the basis from the cell center to the reconstruction origin.
function shift_moments(m, x, y)
    m0, mx, my, mxx, mxy, myy, mxxx, mxxy, mxyy, myyy = m
    # Each line expands one shifted monomial, in the same order as basis(x,y).
    return (
        m0,
        mx + x*m0,
        my + y*m0,
        mxx + 2x*mx + x*x*m0,
        mxy + x*my + y*mx + x*y*m0,
        myy + 2y*my + y*y*m0,
        mxxx + 3x*mxx + 3x*x*mx + x^3*m0,
        mxxy + y*mxx + 2x*mxy + 2x*y*mx + x*x*my + x*x*y*m0,
        mxyy + x*myy + 2y*mxy + 2x*y*my + y*y*mx + x*y*y*m0,
        myyy + 3y*myy + 3y*y*my + y^3*m0,
    )
end

const G,W = let f = eigen(SymTridiagonal(zeros(8),[j/sqrt(4j^2-1) for j in 1:7]))
    (Tuple(f.values),Tuple(2 .* f.vectors[1,:].^2))
end

# Average the cubic basis over the part of cell (i,j) inside the disk.
function volume_row(i, j, n, cx, cy)
    r = R
    left, right = (i-1)/n, i/n
    x0,y0 = (i-0.5)/n,(j-0.5)/n
    a,b = max(-r,left-cx),min(r,right-cx)
    yl,yh = (j-1)/n-cy,j/n-cy
    cuts = [a,b]
    for y in (yl,yh)
        abs(y) >= r && continue
        v = sqrt(r^2-y^2)
        for x in (-v,v)
            a < x < b && push!(cuts,x)
        end
    end
    sort!(cuts)
    m = ZERO
    for k in 2:length(cuts)
        lo,hi = asin(cuts[k-1]/r),asin(cuts[k]/r)
        for (u,w) in zip(G,W)
            θ = (lo+hi+(hi-lo)*u)/2
            x,s = r*sin(θ),r*cos(θ)
            lower,upper = max(yl,-s),min(yh,s)
            upper <= lower && continue
            # y integral of a cubic is exact with two Gauss points
            for v in (-1/sqrt(3),1/sqrt(3))
                y = (lower+upper+(upper-lower)*v)/2
                weight = w*(hi-lo)*s*(upper-lower)/4
                m = m .+ weight .* basis((cx-x0+x)*n,(cy-y0+y)*n)
            end
        end
    end
    m[1] > 0 || error("Empty quadrature on an active cell")
    return m ./ m[1]
end

# Split the circle at grid crossings. On each arc, average the basis derivatives
# along the outward normal and the basis values for the prescribed wall temperature.
function arc_moments(n, cx, cy)
    r = R
    angles = [0.,2pi]
    for k in 0:n
        x,y = (k/n-cx)/r,(k/n-cy)/r
        if abs(x)<1
            a = acos(x); push!(angles,a,2pi-a)
        end
        if abs(y)<1
            a = asin(y); push!(angles,mod2pi(a),mod2pi(pi-a))
        end
    end
    sort!(angles)
    rows = fill(ZERO,n,n)
    boundary_values = fill(ZERO,n,n)
    lengths = zeros(n,n)
    for k in 2:length(angles)
        a,b = angles[k-1],angles[k]
        b-a < 2e-15 && continue
        mid = (a+b)/2
        i,j = floor(Int,n*(cx+r*cos(mid)))+1,floor(Int,n*(cy+r*sin(mid)))+1
        for (g,w) in zip(G,W)
            θ = mid+(b-a)*g/2
            ny,nx = sincos(θ)
            x,y = n*(cx+r*nx)-(i-0.5),n*(cy+r*ny)-(j-0.5)
            weight = w*(b-a)/2
            rows[i,j] = rows[i,j] .+ weight .* normal_basis(x,y,nx,ny)
            boundary_values[i,j] = boundary_values[i,j] .+ weight .* basis(x,y)
            lengths[i,j] += weight
        end
    end
    for p in findall(>(0),lengths)
        rows[p] = rows[p] ./ lengths[p]
        boundary_values[p] = boundary_values[p] ./ lengths[p]
    end
    return (;gradients=rows,angles=lengths,values=boundary_values)
end


function cutcell_geometry(n, cx, cy)
    area = disk_areas(n, cx, cy)
    cells = findall(>(0),area)
    ids = zeros(Int,n,n)
    ids[cells] = eachindex(cells)  # Zero marks a cell outside the disk.
    arcs = arc_moments(n, cx, cy)
    angle = arcs.angles
    vol = fill(ZERO,n,n)
    for p in cells
        i,j = Tuple(p)
        full_cell = iszero(angle[p]) && area[p]*n^2 > 0.999999999
        vol[p] = full_cell ? FULL : volume_row(i, j, n, cx, cy)
    end
    return (; n, cx, cy, area, cells, ids, vol, angle,
             wall=arcs.values, wall_gradient=arcs.gradients)
end
