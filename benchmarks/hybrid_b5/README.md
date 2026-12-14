# B5 — opt-in hybrid slab transport, 2026-12-14

Status: experimental implementation; Julia and OpenMC were not available in the authoring sandbox. Native qualification is required before merging. The last recorded private acceleration ref JS/cpu-phase-reuse-20260930 / 2ac0b59c0204136409fe973de66fd6d5879ec12d was inaccessible via GitHub (404). This draft is based on the accessible fork main e95eab60716a1a4b010b3c8669705809dc9065cb; do not imply that IDR(2), BiCGSTAB(2), TFQMR, polynomial or Sylvester feedback were integrated. Production SN/GN/BFP paths are unchanged.

## Model

1 cm slab; interface x=.5 cm; unit transverse area; vacuum at both x faces. Thick region total/absorption/scatter = 20/.05/19.95 cm^-1, isotropic external source .05; thin region = 1/.2/.8, isotropic source 1. Total physical source rate .525. OpenMC uses reflecting transverse boundaries, synthetic one-group macroscopic XS, no evaluated library.

The angular density is integrated over azimuth. The residual source is (q+(t-a)*phi-t*bar-mu*bar')/2 with matching inflow g-bar/2. Continuous nodal reference, exact normalization in DG2 spatial basis (1,sqrt(3)*xi). Native deterministic sweeps call Radiant.flux_1D_BTE, and a half-range Gaussian rule integrates the angular moments. Signed MC samples separate endpoint-hat and angular-linear source components plus incoming boundary flux. It scores the spatial moments of phi, J and K=int mu^2 psi and common numerical face J,K; every sampled trajectory ends at removal or escape. The signed collision/birth/escape ledger is exact up to rounding. Tracklength absorption has statistical noise.

The low-order equations are width-normalized DG weak balances: a*phi + d_h J = q and t*J + d_h K = 0. The P1 face operator is upwind; its J and K face moments are corrected by high-order minus P1 face moments; the volume correction is T=K-phi/3. At the deterministic high-order discrete fixed point this correction exactly recovers the native DG solution, rather than creating the prior FV discretization mismatch. In continuous-angle MC mode, native DG and continuous characteristic spatial errors can differ; mesh refinement remains required. The low-order solver currently uses dense LU for small slabs, not the user's private coarse solver. Reference interpolation is continuous but is not the paper's FE pseudo-time smoother.

## Reproduce

    julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
    julia --project=. benchmarks/hybrid_b5/run_radiant.jl 40 64 12 50000 24 b5_results
    # separate environment, for example conda-forge openmc=0.16.0 + numpy
    python benchmarks/hybrid_b5/run_openmc.py --results b5_results --replicas 12 --particles 50000 --batches 24

Repeat at 80 and 160 cells and increased angular order; use separately named results dirs. For stronger native analog precision increase replica histories. The OpenMC surface current must use +x orientation, including negative left vacuum leakage. All normalized fluxes use the .525 physical source rate, unit area and actual cell volumes. Output records per-replica flux/current and covariance-aware material balance residuals and SEs. Compare independent hybrid and analog replicas using combined SE and separately quantified deterministic and iterative bias. Report raw/residual variance-runtime FoM only after actual native execution. The native OpenMC comparator is analog physical transport, not a native signed HSM sweep.

## Independent local checks (NumPy, not native Julia)

At 32 half-range-distributed ordinates, the independently ported native DG2 cell equations and DG P1 moment closure give the following:

| Cells | Raw/reconstructed max | Fixed-point closure max | Cell balance max | Interface current |
|---:|---:|---:|---:|---:|
|8|4.44e-16|4.66e-15|1.67e-16|-0.0254965419928249|
|20|3.33e-16|2.44e-15|3.61e-16|-0.0254535513298871|
|40|6.66e-16|3.77e-15|2.32e-16|-0.0254429016528728|

Earlier independent Python analog reference: J(interface)=-0.02547125 +/- 0.00014297 SE, J(0)=-0.03684352 +/- .00013036, J(1)=.36383539 +/- .00022056. These are not native OpenMC results. See Pozulp et al., JCP 565 (2026) 115121, DOI 10.1016/j.jcp.2026.115121. This is an independent DG-consistent method inspired by that work, not an exact FE implementation.

## Merge gate

Native tests passing; native OpenMC synthetic XS and sign normalization validated; replicated uncertainty, convergence and timing reported; private development ref available and actual P0/P1 solver adapter integrated with deterministic operator, frozen stochastic corrections outside Krylov matvec; no clipping of signed weights. Scope is neutral 1D one-group only. No claims for multigroup/BFP yet.
