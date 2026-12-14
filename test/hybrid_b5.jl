using Radiant, Test, Random, LinearAlgebra
const R=Radiant

function vacuum_slab(n)
    x=collect(range(0.,1.,length=n+1)); thick=x[1:end-1].<.5
    t=ifelse.(thick,20.,1.); a=ifelse.(thick,.05,.2)
    q=vcat(reshape(ifelse.(thick,.05,1.),1,:),zeros(1,n))
    R.HybridSlab(x,t,a,q)
end

@testset "B5 native DG2 signed-source and moment correction" begin
    for eps in (1.,.2,.05,.01)
        n=8; x=collect(range(0.,1.,length=n+1))
        b=1 .+ x/2; P=R.hybrid_nodes(b)
        s=R.HybridSlab(x,fill(1/eps,n),fill(eps,n),eps*P,[.5 .75; -eps/4 -eps/4])
        raw=R.hybrid_sn_sweep(s,P;order=32)
        res=R.hybrid_sn_sweep(s,P;bar=b,order=32)
        @test raw.phi ≈ P atol=1e-11
        @test maximum(abs.(raw.jface .+ eps/6))<1e-11
        @test maximum(abs.(res.K-res.phi/3))<1e-11
        for name in (:phi,:J,:K,:jface,:kface)
            @test getproperty(raw,name) ≈ getproperty(res,name) atol=1e-11
        end
        mc=R.hybrid_mc_sweep(s,P,MersenneTwister(11);bar=b,histories=20000)
        @test abs(mc.signed_balance)<1e-10
        @test all(isfinite,mc.phi)
    end
    # Exactly isotropic zero-source limiting case (all values binary exact).
    b=ones(9); P=R.hybrid_nodes(b)
    s0=R.HybridSlab(collect(range(0.,1.,length=9)),fill(2.,8),fill(.5,8),.5*P,[.5 .5;0. 0.])
    z=R.hybrid_mc_sweep(s0,P,MersenneTwister(12);bar=b,histories=100)
    @test z.source_mass==0 && z.phi==P && all(iszero,z.J)
    s=vacuum_slab(20)
    exact=R.hybrid_sn_solve(s;order=32,tol=1e-12)
    b=collect(range(.2,.6,length=21))
    raw=R.hybrid_sn_sweep(s,exact.phi;order=32)
    res=R.hybrid_sn_sweep(s,exact.phi;bar=b,order=32)
    for name in (:phi,:J,:K,:jface,:kface)
        @test getproperty(raw,name) ≈ getproperty(res,name) atol=2e-11
    end
    lo=R.hybrid_low_update(s,R.hybrid_low_matrix(s),raw)
    @test lo.phi ≈ exact.phi atol=2e-10
    @test lo.jface ≈ exact.jface atol=2e-10
    @test maximum(abs.(R.hybrid_balance(s,lo)))<1e-11
    @test abs(exact.jface[11]+.025453551329887074)<2e-9
    smm=R.hybrid_smm_solve(s;order=32,iterations=60)
    @test smm.phi ≈ exact.phi atol=2e-9
    for mode in (:raw_mc,:residual_mc)
        z=R.hybrid_smm_solve(s;mode=mode,rng=MersenneTwister(17),histories=20000,iterations=12)
        @test all(isfinite,z.phi)
        @test maximum(abs.(R.hybrid_balance(s,z)))<1e-10
        @test abs(z.high_order.signed_balance)<1e-9
    end
end
