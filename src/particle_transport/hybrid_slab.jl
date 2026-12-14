# Experimental one-group Cartesian slab, opt-in. No changes to existing SN paths.
# Spatial basis b=(1,sqrt(3)*xi), normalized by cell width.
# Angular convention psi is azimuth-integrated, phi=int psi, J=int mu*psi.
# Copyright follows repository license.
struct HybridSlab
    x::Vector{Float64}
    t::Vector{Float64}
    a::Vector{Float64}
    q::Matrix{Float64}  # 2 x n normalized spatial DG moments of physical isotropic source
    g::Matrix{Float64}  # 2 x 2: incoming angular density g0+g1*mu at left/right
    function HybridSlab(x,t,a,q,g=zeros(2,2))
        x,t,a=Float64.(x),Float64.(t),Float64.(a)
        q,g=Matrix{Float64}(q),Matrix{Float64}(g)
        n=length(t)
        n>0 && length(x)==n+1 && length(a)==n && size(q)==(2,n) && size(g)==(2,2) || throw(ArgumentError("incompatible slab arrays"))
        all(isfinite,vcat(x,t,a,vec(q),vec(g))) && all(diff(x).>0) && all(t.>0) && all(0 .<= a) && all(a.<=t) || throw(ArgumentError("invalid slab data"))
        new(x,t,a,q,g)
    end
end

hybrid_nodes(b) = vcat(reshape((b[1:end-1]+b[2:end])/2,1,:),reshape(diff(b)/(2sqrt(3)),1,:))
function hybrid_reference(s::HybridSlab,phi)
    n=length(s.t); h=diff(s.x); b=zeros(n+1)
    b[1]=phi[1,1]/(1+0.75*s.t[1]*h[1])
    b[end]=phi[1,end]/(1+0.75*s.t[end]*h[end])
    for i in 2:n
        b[i]=(h[i]*phi[1,i-1]+h[i-1]*phi[1,i])/(h[i]+h[i-1])
    end
    # Continuous, non-oracle reference; no clipping, no interface jump.
    return b
end

function hybrid_source(s::HybridSlab,phi,bar)
    size(phi)==size(s.q) || throw(ArgumentError("phi shape"))
    length(bar)==length(s.x) && all(isfinite,bar) || throw(ArgumentError("reference shape"))
    b=hybrid_nodes(bar)
    A=(s.q+reshape(s.t-s.a,1,:).*phi-reshape(s.t,1,:).*b)/2
    B=-diff(bar)./(2diff(s.x))
    g=copy(s.g); g[1,1]-=bar[1]/2; g[1,2]-=bar[end]/2
    return A,B,g
end

function hybrid_reconstruct(s,bar,P,J,K,F,H)
    b=hybrid_nodes(bar)
    return (phi=P+b,J=J,K=K+b/3,jface=F,kface=H+bar/3)
end

# Half-range Gaussian quadrature, exact for all P1 half-space moments.
function hybrid_quadrature(order::Int)
    order>=4 && iseven(order) || throw(ArgumentError("even order >= 4 required"))
    m=order÷2
    E=eigen(SymTridiagonal(zeros(m),[i/sqrt(4i^2-1) for i in 1:m-1]))
    u=(E.values.+1)/2; w=E.vectors[1,:].^2
    return vcat(-u,u),vcat(w,w)
end

# Native Radiant DG2 streaming/removal cell kernel, including every interior face.
function hybrid_sn_sweep(s::HybridSlab,phi;bar=zeros(length(s.x)),order=64)
    A,B,g=hybrid_source(s,phi,bar)
    n=length(s.t); h=diff(s.x); P=zeros(2,n); J=copy(P); K=copy(P)
    F=zeros(n+1); H=copy(F); mu,w=hybrid_quadrature(order)
    for k in eachindex(mu)
        u=mu[k]; d=w[k]; right=u>0; edge=right ? 1 : n+1
        side=right ? 1 : 2
        incoming=g[1,side]+u*g[2,side]
        F[edge]+=d*u*incoming; H[edge]+=d*u^2*incoming
        for i in (right ? (1:n) : (n:-1:1))
            Q=copy(A[:,i]); Q[1]+=B[i]*u
            cell,out=flux_1D_BTE(u,s.t[i],h[i],Q,incoming,2,[1.0,sqrt(3.0)],[0.0,1.0,1.0],false)
            P[:,i].+=d.*cell; J[:,i].+=d*u.*cell; K[:,i] .+= (d*u^2) .* cell
            edge=right ? i+1 : i
            F[edge]+=d*u*out; H[edge]+=d*u^2*out
            incoming=out
        end
    end
    return hybrid_reconstruct(s,bar,P,J,K,F,H)
end

# Signed continuous-angle, single-removal Monte Carlo. Independent mixture
# components avoid needing rejection sampling or a negative native source API.
# RNG explicitly supplied by caller; no global stochastic state.
function hybrid_mc_sweep(s::HybridSlab,phi,rng;bar=zeros(length(s.x)),histories=50000)
    histories>0 || throw(ArgumentError("positive histories required"))
    A,B,g=hybrid_source(s,phi,bar); n=length(s.t); h=diff(s.x)
    coef=zeros(3n+4); mass=copy(coef)
    for i in 1:n
        k=3i-2
        coef[k]=A[1,i]-sqrt(3)*A[2,i]
        coef[k+1]=A[1,i]+sqrt(3)*A[2,i]
        coef[k+2]=B[i]
        mass[k:k+2].=h[i].*abs.(coef[k:k+2])
    end
    for side in 1:2
        k=3n+2side-1
        coef[k]=g[1,side]; coef[k+1]=g[2,side]
        mass[k]=abs(coef[k])/2; mass[k+1]=abs(coef[k+1])/3
    end
    P=zeros(2,n); J=copy(P); K=copy(P); F=zeros(n+1); H=copy(F)
    cum=cumsum(mass); total=cum[end]; births=0.0; removals=0.0
    total==0 && return merge(hybrid_reconstruct(s,bar,P,J,K,F,H),(signed_balance=0.0,source_mass=0.0))
    for _ in 1:histories
        k=min(searchsortedlast(cum,rand(rng)*total)+1,length(cum))
        wt=copysign(total/histories,coef[k])
        if k<=3n
            i=(k-1)÷3+1; kind=(k-1)%3+1
            u=2rand(rng)-1
            if kind==1
                pos=s.x[i]+h[i]*(1-sqrt(rand(rng)))
            elseif kind==2
                pos=s.x[i]+h[i]*sqrt(rand(rng))
            else
                pos=s.x[i]+h[i]*rand(rng)
                u=copysign(sqrt(max(rand(rng),eps(Float64))),u); wt*=sign(u)
            end
            births+=wt
        else
            side=(k-3n-1)÷2+1; kind=(k-3n-1)%2+1
            i=side==1 ? 1 : n; edge=side==1 ? 1 : n+1
            pos=s.x[edge]; sg=side==1 ? 1.0 : -1.0
            u=sg*max(rand(rng),eps(Float64))^(1/(kind+1))
            kind==2 && (wt*=sg)
            F[edge]+=sg*wt; H[edge]+=abs(u)*wt
        end
        # Zero has probability zero in the mathematical distribution, but not RNG.
        u==0 && (u=copysign(eps(Float64),u))
        tau=-log1p(-rand(rng))
        while 1<=i<=n
            edge=u>0 ? i+1 : i
            d=abs(s.x[edge]-pos)/abs(u); optical=s.t[i]*d
            l=min(d,tau/s.t[i]); score=wt*l/h[i]
            xi=2*(pos+u*l/2-s.x[i])/h[i]-1
            for m in 1:2
                v=m==1 ? score : score*sqrt(3)*xi
                P[m,i]+=v; J[m,i]+=u*v; K[m,i]+=u^2*v
            end
            if tau<=optical
                removals+=wt
                break
            end
            tau-=optical; pos=s.x[edge]
            F[edge]+=sign(u)*wt; H[edge]+=abs(u)*wt
            i+=u>0 ? 1 : -1
        end
    end
    ledger=F[end]-F[1]+removals-births
    return merge(hybrid_reconstruct(s,bar,P,J,K,F,H),(signed_balance=ledger,source_mass=total))
end

# P1 upwind face moments, homogeneous incoming data. Physical inflow is
# included in the high-order face correction, not imposed a second time.
function hybrid_p1_faces(P,J)
    n=size(P,2); F=zeros(n+1); H=copy(F)
    for i in 1:n
        p=P[1,i]+sqrt(3)*P[2,i]; j=J[1,i]+sqrt(3)*J[2,i]
        F[i+1]+=p/4+j/2; H[i+1]+=p/6+3j/8
        p=P[1,i]-sqrt(3)*P[2,i]; j=J[1,i]-sqrt(3)*J[2,i]
        F[i]+=-p/4+j/2; H[i]+=p/6-3j/8
    end
    return F,H
end

# Width-normalized DG weak derivative for b0,b1. Adjacent cells share a
# single numerical face moment, so material and global balance telescope.
function hybrid_weak(s,cellmean,faces)
    h=diff(s.x); l=faces[1:end-1]; r=faces[2:end]
    return vcat(reshape((r-l)./h,1,:),reshape(sqrt(3).*(r+l-2cellmean)./h,1,:))
end

function hybrid_unpack(s,z)
    n=length(s.t)
    return reshape(z[1:2n],2,n),reshape(z[2n+1:4n],2,n)
end
function hybrid_low_action(s,z)
    P,J=hybrid_unpack(s,z); F,H=hybrid_p1_faces(P,J)
    return vcat(vec(reshape(s.a,1,:).*P+hybrid_weak(s,J[1,:],F)),
                vec(reshape(s.t,1,:).*J+hybrid_weak(s,P[1,:]/3,H)))
end
function hybrid_low_matrix(s)
    # Dense reference assembly: deliberately restricted to small B5 slabs.
    n=4length(s.t); M=zeros(n,n); e=zeros(n)
    for j in 1:n
        e[j]=1; M[:,j]=hybrid_low_action(s,e); e[j]=0
    end
    return lu(M)
end
function hybrid_low_update(s,fac,ho)
    F,H=hybrid_p1_faces(ho.phi,ho.J)
    dF=ho.jface-F; dH=ho.kface-H; T0=ho.K[1,:]-ho.phi[1,:]/3
    rhs=vcat(vec(s.q-hybrid_weak(s,zeros(length(s.t)),dF)),
             -vec(hybrid_weak(s,T0,dH)))
    P,J=hybrid_unpack(s,fac\rhs); F,H=hybrid_p1_faces(P,J)
    return (phi=P,J=J,jface=F+dF,kface=H+dH)
end
function hybrid_balance(s,lo)
    return diff(lo.jface)+diff(s.x).*(s.a.*lo.phi[1,:]-s.q[1,:])
end

# Deterministic baseline: solve the native DG discrete fixed point by iteration.
function hybrid_sn_solve(s;order=64,tol=1e-10,maxit=10000)
    P=zeros(size(s.q))
    for k in 1:maxit
        ho=hybrid_sn_sweep(s,P;order=order)
        norm(ho.phi-P)<=tol*max(norm(ho.phi),1.0) && return merge(ho,(iterations=k,))
        P=ho.phi
    end
    error("native slab source iteration did not converge")
end

# Opt-in moment feedback. Stochastic iteration count fixed in advance;
# no stochastic residual is used as a deterministic convergence certificate.
function hybrid_smm_solve(s;order=64,mode=:sn,rng=nothing,histories=50000,iterations=50,relax=0.5,reference=hybrid_reference)
    mode in (:sn,:raw_mc,:residual_mc) || throw(ArgumentError("unknown mode"))
    0<relax<=1 && iterations>0 || throw(ArgumentError("invalid iteration controls"))
    mode!=:sn && rng===nothing && throw(ArgumentError("explicit RNG required"))
    fac=hybrid_low_matrix(s); P=zeros(size(s.q)); trace=Float64[]
    local lo,ho
    for _ in 1:iterations
        b=mode==:raw_mc ? zeros(length(s.x)) : reference(s,P)
        ho=mode==:sn ? hybrid_sn_sweep(s,P;bar=b,order=order) : hybrid_mc_sweep(s,P,rng;bar=b,histories=histories)
        lo=hybrid_low_update(s,fac,ho)
        push!(trace,norm(lo.phi-P)/max(norm(lo.phi),eps(Float64)))
        P=(1-relax).*P+relax.*lo.phi
    end
    return merge(lo,(trace=trace,high_order=ho,iterations=iterations))
end
