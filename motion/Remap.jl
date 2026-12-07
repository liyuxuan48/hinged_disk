# Distribute the heat of each old cell among the new cells it overlaps.
const gauss2=((-1/sqrt(3),1.),(1/sqrt(3),1.))
function curved_moments(poly,i,j,n,C)
    length(poly)<3 && return (0.,ZERO)
    pts=[p.-C for p in poly]
    a,b=extrema(first,pts)
    a,b=max(a,-R),min(b,R)
    a>=b && return (0.,ZERO)
    cuts=[a,b]
    edges=Tuple{Point,Point}[]
    for k in eachindex(pts)
        p,q=pts[k],pts[mod1(k+1,length(pts))]
        v=q.-p
        vv=sum(abs2,v)
        vv==0 && continue
        push!(edges,(p,v))
        a<p[1]<b && push!(cuts,p[1])
        mid=-sum(p.*v)/vv
        closest=p.+mid.*v
        disc=R^2-sum(abs2,closest)
        disc<=0 && continue
        for t in (mid-sqrt(disc/vv),mid+sqrt(disc/vv))
            x=p[1]+t*v[1]
            0<t<1 && a<x<b && push!(cuts,x)
        end
    end
    sort!(cuts)
    total=ZERO
    for k in 2:length(cuts)
        lo,hi=asin(clamp(cuts[k-1]/R,-1,1)),asin(clamp(cuts[k]/R,-1,1))
        hi<=lo && continue
        for (z,w) in zip(G,W)
            θ=(hi+lo+(hi-lo)*z)/2
            x,cap=R*sin(θ),R*cos(θ)
            bot,top=Inf,-Inf
            for (p,v) in edges
                iszero(v[1]) && continue
                u=(x-p[1])/v[1]
                if 0<=u<=1
                    y=p[2]+u*v[2]
                    bot,top=min(bot,y),max(top,y)
                end
            end
            bot,top=max(bot,-cap),min(top,cap)
            top<=bot && continue
            weight=w*(hi-lo)/2*cap*(top-bot)/2
            ξ=n*(x+C[1])-(i-.5)
            for (v,wv) in gauss2
                y=(top+bot+(top-bot)*v)/2
                total=total .+ (weight*wv).*basis(ξ,n*(C[2]+y)-(j-.5))
            end
        end
    end
    return total[1]>0 ? (total[1],total./total[1]) : (0.,ZERO)
end

function geometry(n,θ)
    g=cutcell_geometry(n,center(θ)...)
    ids=g.cells
    donor = (; n, ids=g.ids, vol=g.vol[ids],
               wall=[g.angle[p]>0 ? [g.wall[p]] : Moment[] for p in ids])
    @assert abs(sum(g.area)-pi*R^2)<1e-12
    return (;g,donor,θ)
end

function remap(old,new,T; initially_uniform=false)
    g=old.g; n=g.n
    c,s=cos(new.θ-old.θ),sin(new.θ-old.θ)
    C=center(old.θ)
    heat=zeros(length(new.g.cells),size(T,2))
    assigned=zeros(length(new.g.cells))
    for (id,p) in enumerate(g.cells)
        i,j=Tuple(p)
        x,y=(i-1)/n,(j-1)/n; h=1/n
        quad=[move(q,c,s) for q in ((x,y),(x+h,y),(x+h,y+h),(x,y+h))]
        receivers=Int[]; areas=Float64[]; moments=eltype(old.donor.vol)[]
        for jj in bounds(quad,n,2), ii in bounds(quad,n,1)
            rid=new.g.ids[ii,jj]; rid==0 && continue
            piece=incell(quad,ii,jj,n)
            length(piece)<3 && continue
            back=[move(v,c,-s) for v in piece]
            a,m = if g.vol[p] == FULL
                polygon_moments(back,i,j,n)
            else
                curved_moments(back,i,j,n,C)
            end
            a<=0 && continue
            push!(receivers,rid); push!(areas,a); push!(moments,m)
        end
        @assert !isempty(areas) && abs(sum(areas)-g.area[p])*n^2<1e-8
        # Give the largest overlap the remaining heat so the donor total is conserved.
        main=argmax(areas)
        remaining=g.area[p].*T[id,:]
        if length(areas)>1
            coeff=if !initially_uniform
                donors,B=donor_fit(old.donor,i,j,0,0)
                B*T[donors,:]
            end
            for k in eachindex(areas)
                k==main && continue
                average=initially_uniform ? T[id,:] : T[id,:]+coeff'*collect(moments[k].-old.donor.vol[id])
                content=areas[k].*average
                heat[receivers[k],:].+=content
                remaining.-=content
            end
        end
        heat[receivers[main],:].+=remaining
        for (rid,a) in zip(receivers,areas)
            assigned[rid]+=a
        end
    end
    defect=maximum(abs,assigned.-new.g.area[new.g.cells])*n^2
    @assert defect<1e-8
    return heat,defect
end
