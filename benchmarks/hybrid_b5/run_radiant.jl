# Run from repository root with Julia --project=.
using Radiant, Random, DelimitedFiles, LinearAlgebra, Statistics
const R=Radiant
n=length(ARGS)>0 ? parse(Int,ARGS[1]) : 40
order=length(ARGS)>1 ? parse(Int,ARGS[2]) : 64
replicas=length(ARGS)>2 ? parse(Int,ARGS[3]) : 12
histories=length(ARGS)>3 ? parse(Int,ARGS[4]) : 50000
iterations=length(ARGS)>4 ? parse(Int,ARGS[5]) : 24
out=length(ARGS)>5 ? ARGS[6] : "b5_results"
@assert n>=2 && iseven(n) && replicas>=2
mkpath(out); x=collect(range(0.,1.,length=n+1)); thick=x[1:end-1].<.5
t=ifelse.(thick,20.,1.); a=ifelse.(thick,.05,.2); q=ifelse.(thick,.05,1.)
s=R.HybridSlab(x,t,a,vcat(reshape(q,1,:),zeros(1,n)))
sn=R.hybrid_sn_solve(s;order=order,tol=1e-12)
sm=R.hybrid_smm_solve(s;order=order,iterations=60)
@assert maximum(abs.(sm.phi-sn.phi))<2e-8
function csv(path,header,data)
    open(path,"w") do io
        println(io,header); writedlm(io,data,',')
    end
end
csv(joinpath(out,"radiant_profiles.csv"),"x0,x1,phi_sn,phi_smm",hcat(x[1:end-1],x[2:end],sn.phi[1,:],sm.phi[1,:]))
csv(joinpath(out,"radiant_currents.csv"),"x,J_sn,J_smm",hcat(x,sn.jface,sm.jface))
# Warmup excluded from timings, with independent warmup seeds.
for mode in (:raw_mc,:residual_mc)
    R.hybrid_smm_solve(s;mode=mode,rng=MersenneTwister(9),histories=1000,iterations=1)
end
summary=Matrix{Float64}(undef,2,5)
for (im,mode) in enumerate((:raw_mc,:residual_mc))
    P=zeros(n,replicas); J=zeros(n+1,replicas)
    elapsed=@elapsed for r in 1:replicas
        z=R.hybrid_smm_solve(s;mode=mode,rng=MersenneTwister(20261214+100000*im+r),histories=histories,iterations=iterations)
        @assert maximum(abs.(R.hybrid_balance(s,z)))<1e-10
        @assert abs(z.high_order.signed_balance)<1e-8
        P[:,r]=z.phi[1,:]; J[:,r]=z.jface
    end
    csv(joinpath(out,"$(mode)_phi.csv"),join(["replica_$i" for i in 1:replicas],","),P)
    csv(joinpath(out,"$(mode)_J.csv"),join(["replica_$i" for i in 1:replicas],","),J)
    summary[im,:]=[im,mean(var(P,dims=2)),var(J[n÷2+1,:]),elapsed,sqrt(mean((vec(mean(P,dims=2))-sn.phi[1,:]).^2))]
end
csv(joinpath(out,"variance.csv"),"mode_id,mean_phi_variance,interface_current_variance,seconds,phi_rmse_vs_native_sn",summary)
println("Native SN iterations: ",sn.iterations,"; raw/residual flux variance ratio: ",summary[1,2]/summary[2,2])
