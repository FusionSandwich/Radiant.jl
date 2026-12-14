#!/usr/bin/env python3
"""B5 physical analog OpenMC comparison. Synthetic one-group XS, no nuclear library.
Run after run_radiant.jl. Each replica is an independent native OpenMC run.
"""
import argparse, json, os, time
from pathlib import Path
import numpy as np
def native(out,n,particles,batches,seed):
    import openmc
    out.mkdir(parents=True,exist_ok=True)
    eg=openmc.mgxs.EnergyGroups([0.,2e6]); lib=openmc.MGXSLibrary(eg); mats=[]
    for name,t,a in [('thick',20.,.05),('thin',1.,.2)]:
        xs=openmc.XSdata(name,eg); xs.order=0
        xs.set_total(np.array([t])); xs.set_absorption(np.array([a]))
        xs.set_scatter_matrix(np.array([[[t-a]]]))
        lib.add_xsdata(xs); m=openmc.Material(name=name); m.set_density('macro',1.); m.add_macroscopic(name); mats.append(m)
    lib.export_to_hdf5(out/'mgxs.h5'); materials=openmc.Materials(mats); materials.cross_sections=str((out/'mgxs.h5').resolve())
    yl=openmc.YPlane(y0=-.5,boundary_type='reflective'); yr=openmc.YPlane(y0=.5,boundary_type='reflective')
    zl=openmc.ZPlane(z0=-.5,boundary_type='reflective'); zr=openmc.ZPlane(z0=.5,boundary_type='reflective'); side=+yl & -yr & +zl & -zr
    edges=np.linspace(0,1,n+1)
    planes=[openmc.XPlane(x0=float(v),boundary_type='vacuum' if i in (0,n) else 'transmission') for i,v in enumerate(edges)]
    cells=[openmc.Cell(fill=mats[0 if i<n//2 else 1],region=+planes[i] & -planes[i+1] & side) for i in range(n)]
    settings=openmc.Settings(); settings.run_mode='fixed source'; settings.energy_mode='multi-group'; settings.particles=particles; settings.batches=batches; settings.seed=seed
    settings.source=[openmc.IndependentSource(space=openmc.stats.Box((l,-.5,-.5),(r,.5,.5)),angle=openmc.stats.Isotropic(),energy=openmc.stats.Discrete([1e6],[1.]),strength=q*(r-l),particle='neutron') for l,r,q in [(0.,.5,.05),(.5,1.,1.)]]
    mesh=openmc.RegularMesh(); mesh.dimension=(n,1,1); mesh.lower_left=(0.,-.5,-.5); mesh.upper_right=(1.,.5,.5)
    v=openmc.Tally(name='volume'); v.filters=[openmc.MeshFilter(mesh)]; v.scores=['flux','absorption']; v.estimator='tracklength'
    j=openmc.Tally(name='face_current'); j.filters=[openmc.SurfaceFilter(planes)]; j.scores=['current']
    model=openmc.Model(geometry=openmc.Geometry(cells),materials=materials,settings=settings,tallies=openmc.Tallies([v,j]))
    start=time.perf_counter(); sp_path=model.run(cwd=out,threads=1); elapsed=time.perf_counter()-start
    Q=.525
    with openmc.StatePoint(sp_path) as sp:
        tv=sp.get_tally(name='volume'); tj=sp.get_tally(name='face_current')
        phi=tv.get_values(scores=['flux']).ravel()*Q*n
        absorption=tv.get_values(scores=['absorption']).ravel()*Q
        ids=np.asarray(tj.find_filter(openmc.SurfaceFilter).bins).ravel()
        idx=[list(ids).index(s.id) for s in planes]
        J=tj.get_values(scores=['current']).ravel()[idx]*Q
    # Current must be in the +x orientation at every XPlane; do not silently flip.
    q=np.where(edges[:-1]<.5,.05,1.)/n; balance=np.diff(J)+absorption-q
    return phi,J,absorption,np.array([balance[:n//2].sum(),balance[n//2:].sum(),balance.sum()]),elapsed

def main():
    p=argparse.ArgumentParser(); p.add_argument('--results',type=Path,default=Path('b5_results'))
    p.add_argument('--replicas',type=int,default=12); p.add_argument('--particles',type=int,default=50000); p.add_argument('--batches',type=int,default=24); args=p.parse_args()
    import openmc
    root=args.results.resolve(); r=np.genfromtxt(root/'radiant_profiles.csv',delimiter=',',names=True)
    j=np.genfromtxt(root/'radiant_currents.csv',delimiter=',',names=True); n=len(r)
    assert args.replicas>=2 and n%2==0
    assert np.allclose(r['x0'],np.arange(n)/n) and np.allclose(r['x1'],np.arange(1,n+1)/n)
    allruns=[native(root/'openmc'/f'replica_{i:02}',n,args.particles,args.batches,20269001+i) for i in range(args.replicas)]
    P,J,A,B,W=map(np.asarray,zip(*allruns)); mean=P.mean(0); cur=J.mean(0)
    se=P.std(0,ddof=1)/np.sqrt(args.replicas); jse=J.std(0,ddof=1)/np.sqrt(args.replicas)
    bse=B.std(0,ddof=1)/np.sqrt(args.replicas)
    np.savez_compressed(root/'openmc_replicas.npz',phi=P,J=J,absorption=A,balance=B,seconds=W)
    np.savetxt(root/'comparison_profiles.csv',np.column_stack((r['x0'],r['x1'],r['phi_sn'],r['phi_smm'],mean,se)),delimiter=',',header='x0,x1,radiant_sn,radiant_smm,openmc,openmc_se',comments='')
    np.savetxt(root/'comparison_currents.csv',np.column_stack((j['x'],j['J_sn'],j['J_smm'],cur,jse)),delimiter=',',header='x,J_sn,J_smm,J_openmc,J_openmc_se',comments='')
    summary={'openmc_version':openmc.__version__,'replicas':args.replicas,'particles_per_batch':args.particles,'batches':args.batches,'seconds':float(W.sum()),'source_rate':.525,'phi_rmse_sn':float(np.sqrt(np.mean((mean-r['phi_sn'])**2))),'interface_current_openmc':float(cur[n//2]),'interface_current_se':float(jse[n//2]),'interface_current_sn':float(j['J_sn'][n//2]),'material_balance_mean':B.mean(0).tolist(),'material_balance_se':bse.tolist()}
    if jse[n//2]>0: summary['interface_z_vs_sn']=float((cur[n//2]-j['J_sn'][n//2])/jse[n//2])
    summary['current_sign_ok']=bool(cur[0]<0 and cur[-1]>0)
    for mode in ('raw_mc','residual_mc'):
        p_rep=np.loadtxt(root/f'{mode}_phi.csv',delimiter=',',skiprows=1)
        j_rep=np.loadtxt(root/f'{mode}_J.csv',delimiter=',',skiprows=1)
        pm=p_rep.mean(1); jm=j_rep.mean(1); pse=p_rep.std(1,ddof=1)/np.sqrt(p_rep.shape[1]); jms=j_rep.std(1,ddof=1)/np.sqrt(j_rep.shape[1])
        summary[mode]={'phi_rmse_vs_openmc':float(np.sqrt(np.mean((pm-mean)**2))),'interface_mean':float(jm[n//2]),'interface_se':float(jms[n//2]),'interface_combined_se':float(np.hypot(jms[n//2],jse[n//2]))}
        ss=summary[mode]['interface_combined_se']
        if ss>0: summary[mode]['interface_z_vs_openmc']=float((jm[n//2]-cur[n//2])/ss)
    (root/'comparison.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2))
    if not summary['current_sign_ok']: raise RuntimeError('Unexpected native OpenMC current orientation')
if __name__=='__main__': main()
