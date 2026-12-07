# Map the donor neighborhood to cubic coefficients, including homogeneous wall data.
function donor_fit(g,i,j,di,dj)
    for radius in 3:6
        rows=Moment[]; w=Float64[]; ids=Int[]
        for y in max(1,j-radius):min(g.n,j+dj+radius), x in max(1,i-radius):min(g.n,i+di+radius)
            min(abs(x-i)+abs(y-j),abs(x-i-di)+abs(y-j-dj))+di+dj>radius && continue
            id=g.ids[x,y]; iszero(id) && continue
            dx,dy=x-i-di/2,y-j-dj/2
            weight=max(1.,hypot(dx,dy))^(-5)
            push!(rows,shift_moments(g.vol[id],dx,dy)); push!(ids,id); push!(w,weight)
            for bc in g.wall[id]
                push!(rows,shift_moments(bc,dx,dy)); push!(ids,0); push!(w,weight)
            end
        end
        length(rows)<10 && continue
        A=[w[k]*rows[k][l] for k in eachindex(w), l in 1:10]
        F=svd(A)
        F.S[end]<1e-11*F.S[1] && continue
        invmap=(F.V*Diagonal(1 ./ F.S)*F.U').*w'
        # Homogeneous wall data enter the fit but contribute no RHS.
        valid=findall(>(0),ids)
        return ids[valid],invmap[:,valid]
    end
    error("Rank deficient neighborhood at ($i,$j)")
end
