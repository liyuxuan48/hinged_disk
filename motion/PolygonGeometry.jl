# Clip a rotated cell against a grid cell and integrate a cubic over their overlap.
const Point = NTuple{2,Float64}
cross2(a,b) = a[1]*b[2]-a[2]*b[1]
function clip(poly,axis,edge,sign)
    isempty(poly) && return poly
    result = Point[]
    a=last(poly); da=sign*(a[axis]-edge)
    for b in poly
        db=sign*(b[axis]-edge)
        if (da>0 && db<0) || (da<0 && db>0)
            p=a .+ (da/(da-db)).*(b.-a)
            push!(result,axis==1 ? (edge,p[2]) : (p[1],edge))
        end
        db>=0 && push!(result,b)
        a,da=b,db
    end
    return result
end
function incell(poly,i,j,n)
    for (d,x,s) in ((1,(i-1)/n,1),(1,i/n,-1),(2,(j-1)/n,1),(2,j/n,-1))
        poly=clip(poly,d,x,s)
        length(poly)<3 && return Point[]
    end
    return poly
end
function bounds(poly,n,d)
    a,b=extrema(p->p[d],poly)
    return max(1,floor(Int,a*n)+1):min(n,ceil(Int,b*n))
end

# Exact cubic polygon moments, by triangulation in scaled cell coordinates.
function polygon_moments(poly,i,j,n)
    length(poly)<3 && return 0.,ZERO
    localxy(p)=(n*p[1]-(i-0.5),n*p[2]-(j-0.5))
    a=localxy(poly[1]); m=ZERO; total=0.
    for k in 2:length(poly)-1
        b,c=localxy(poly[k]),localxy(poly[k+1])
        area=cross2(b.-a,c.-a)/2
        area<=0 && continue
        center=(a.+b.+c)./3
        avg=(-27/48).*basis(center...)
        for p in (a,b,c)
            x=(0.6 .* center) .+ (0.4 .* p)
            avg=avg .+ (25/48).*basis(x...)
        end
        m=m .+ area.*avg
        total+=area
    end
    return total>0 ? (total/n^2,m./total) : (0.,ZERO)
end
