# Reference temperatures for a disk with a constant wall temperature.
# Average the radial Bessel-series solution over each cell for comparison.
const GAUSS_X = (-0.8611363115940526,-0.3399810435848563,0.3399810435848563,0.8611363115940526)
const GAUSS_W = (0.3478548451374539,0.6521451548625461,0.6521451548625461,0.3478548451374539)

function disk_cell_mean(field,i,j,n,cx,cy)
    r = R
    left, right = max(-r,(i-1)/n-cx), min(r,i/n-cx)
    bottom, top = (j-1)/n-cy, j/n-cy
    cuts = [left,right]
    for y in (bottom,top)
        abs(y) >= r && continue
        root = sqrt(r^2-y^2)
        for x in (-root,root)
            left < x < right && push!(cuts,x)
        end
    end
    sort!(cuts)
    integral = area = 0.0
    for k in 2:length(cuts)
        a,b = asin(cuts[k-1]/r), asin(cuts[k]/r)
        for (g,w) in zip(GAUSS_X,GAUSS_W)
            theta = (a+b + (b-a)*g)/2
            x,s = r*sin(theta),r*cos(theta)
            lo,hi = max(bottom,-s),min(top,s)
            hi <= lo && continue
            weight = w*(b-a)/2*s*(hi-lo)/2
            for (v,z) in zip(GAUSS_X,GAUSS_W)
                y = (lo+hi + (hi-lo)*v)/2
                area += weight*z
                integral += weight*z*field(x,y)
            end
        end
    end
    @assert area > 0
    return integral/area
end

j0(x)=ccall((:j0,Base.Math.libm),Float64,(Float64,),x)
j1(x)=ccall((:j1,Base.Math.libm),Float64,(Float64,),x)
const ROOTS=map(1:180) do m
    z=(m-0.25)*pi
    for _ in 1:5
        z+=j0(z)/j1(z)
    end
    z
end
function radial_reference(t; diffusivity=ALPHA)
    # At the earliest output time the last omitted exponential is negligible.
    decay=exp.(-ROOTS.^2 .* (diffusivity*t/R^2))
    @assert last(decay)<1e-15
    modes=findall(x->x>0 && x>=1e-17*first(decay),decay)
    roots=ROOTS[modes]
    coef=2 .* decay[modes] ./ (roots .* j1.(roots))
    return r->-sum(coef[k]*j0(roots[k]*r/R) for k in eachindex(roots))
end
function analytic_input(t; diffusivity=ALPHA)
    t==0 && return 0.
    Fo=diffusivity*t/R^2
    @assert exp(-last(ROOTS)^2*Fo)<1e-15
    return CAPACITY*(1-sum(4exp(-z*z*Fo)/(z*z) for z in ROOTS))
end
