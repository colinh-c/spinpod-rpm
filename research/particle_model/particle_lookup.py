"""Auditable passive-sphere local shear lookup and ideal-carrier transport screen.

No Fluent solution is created or modified. SI internally; suffixes state exported units.
Run with scientific Python: python particle_lookup.py [--skip-trajectories].
"""
from __future__ import annotations
import argparse, csv, hashlib, json, math, time
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent
RHO, MU, TEMP, G, KB = 998.2, .001, 293.15, 9.81, 1.380649e-23
DURATION, RF = 300., .8
SIZES = [2, 5, 10, 20, 50, 100, 200, 500, 1000]
RATIOS = [.92, .98, 1., 1.02, 1.08, 1.2]
RPMS = list(range(1, 21)) + [30, 50, 100, 200, 500, 1000]
GEOMS = {"disk": {"radius_m": .01, "depth_m": .01},
         "tube": {"radius_m": .015, "depth_m": .1}}
SOURCES = [
    {"title": "Mortensen: Creeping flow past a sphere", "url": "https://mikaem.github.io/MEK4300/content/chapter3/stokes.html#creeping-flow-past-a-sphere", "use": "Local Stokes velocity field and tangential traction; sphere-area integration is derived here."},
    {"title": "IUPAC: Stokes-Einstein equation", "url": "https://goldbook.iupac.org/terms/view/12260", "use": "Free-space translational thermal diffusivity."},
    {"title": "Maxey and Riley (1983), equation of motion for a small rigid sphere", "url": "https://doi.org/10.1063/1.864230", "use": "Force-balance context; terminal-slip model neglects history and higher-order inertia."},
    {"title": "Feng and Michaelides (2023): Governing equations for an isolated spherical particle", "url": "https://www.cambridge.org/core/books/abs/fluid-dynamics-of-particles-drops-and-bubbles/governing-equations-for-an-isolated-spherical-particle/F022B298596945EE9B9386BF4CAAD037", "use": "Added-mass, fluid-stress and history forces are distinct and not all retained in the terminal approximation."},
]

def dump(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, allow_nan=False), encoding="utf-8")

def csvwrite(name, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)

def parameters(d_um, ratio):
    d = d_um * 1e-6
    delta = (ratio - 1) * RHO
    B = delta * d*d / (18*MU)
    K = math.sqrt(6) * abs(delta) * d / 18
    D = KB*TEMP/(3*math.pi*MU*d)
    tau = (ratio + .5)*RHO*d*d/(18*MU)
    return d, delta, B, K, D, tau

def local(geometry, d_um, ratio, rpm, duration=DURATION):
    R, L = GEOMS[geometry]["radius_m"], GEOMS[geometry]["depth_m"]
    r = RF*R; d, delta, B, K, D, tau = parameters(d_um, ratio)
    omega = rpm*2*math.pi/60
    ac = omega**2*r; lam = B*omega**2
    stress = K*math.hypot(G, ac)
    slip_peak = abs(B)*(G+ac)
    re = RHO*slip_peak*d/MU
    st = tau*omega
    re_rotation_particle = RHO*omega*d*d/MU
    dr = r*math.expm1(max(-700., min(700., lam*duration)))
    maxr = R-d/2
    t_wall = math.log(maxr/r)/lam if lam > 0 and maxr > r else None
    t_half = math.log(.5)/lam if lam < 0 else None
    t_10 = math.log(1.1)/lam if lam>0 else math.log(.9)/lam if lam<0 else None
    grav_exc = 2*abs(B)*G/omega if omega else None
    gap = R-r-d/2
    flags=[]
    if re>.1: flags.append("Re_slip>0.1")
    if st>.01: flags.append("Omega*tau_eff>0.01")
    if re_rotation_particle>.1: flags.append("particle_rotation_Re>0.1")
    if d/R>.01: flags.append("d/R>0.01")
    if d/L>.01: flags.append("d/depth>0.01")
    if gap<=0 or (d/2)/gap>.1: flags.append("radius/gap>0.1")
    if t_10 is not None and t_10<duration: flags.append("r_changes_10pct_before_300s")
    if grav_exc is not None and grav_exc>.1*R: flags.append("gravity_excursion>0.1R")
    if rpm>20: flags.append("outside_initial_1_to_20_RPM_screen")
    if rpm>1000: flags.append("outside_saved_high_RPM_screen")
    # This is a specified screening policy, not a published error bound.
    local_valid = re<=.1 and st<=.01 and re_rotation_particle<=.1 and d/R<=.01 and d/L<=.01 and gap>0 and (d/2)/gap<=.1
    duration_valid = local_valid and (t_10 is None or t_10>=duration) and (grav_exc is None or grav_exc<=.1*R)
    return {"geometry":geometry,"diameter_um":d_um,"density_ratio":ratio,"density_kg_m3":ratio*RHO,
        "rpm":rpm,"r0_mm":r*1000,"depth_mm":L*1000,"radius_mm":R*1000,
        "surface_area_cycle_rms_mPa":stress*1000,"gravity_floor_mPa":K*G*1000,
        "cycle_increase_above_gravity_pct":100*(math.hypot(G,ac)/G-1) if K else 0,
        "instant_area_rms_min_mPa":K*abs(G-ac)*1000,"instant_area_rms_max_mPa":K*(G+ac)*1000,
        "centrifugal_slip_um_s":B*ac*1e6,"gravity_slip_um_s":B*G*1e6,
        "brownian_D_um2_s":D*1e12,"brownian_3d_rms_300s_um":math.sqrt(6*D*duration)*1e6,
        "centrifugal_log_radius_change_300s":lam*duration,
        "centrifugal_radial_change_300s_um":dr*1e6 if abs(lam*duration)<50 else "outside_unbounded_range",
        "centrifugal_to_wall_s":t_wall if t_wall is not None else "",
        "centrifugal_to_half_radius_s":t_half if t_half is not None else "",
        "centrifugal_radius_10pct_change_s":t_10 if t_10 is not None else "",
        "gravity_periodic_excursion_bound_um":grav_exc*1e6 if grav_exc is not None else "",
        "peak_slip_Re":re,"effective_relaxation_s":tau,"rotation_St_eff":st,
        "particle_rotation_Re":re_rotation_particle,
        "diameter_over_radius":d/R,"diameter_over_depth":d/L,
        "particle_radius_over_initial_wall_gap":(d/2)/gap if gap>0 else 1e99,
        "fluid_rotation_Re":RHO*omega*R*R/MU,
        "local_screen_criteria_pass":local_valid,"fixed_radius_300s_screen_pass":duration_valid,
        "migration_direction":"outward" if B>0 else "inward" if B<0 else "no_density_drift",
        "flags":"; ".join(flags) if flags else "within_declared_screen_criteria",
        "evidence_class":"analytical_ideal_rigid_carrier_not_CFD"}

def inverse(geometry, d_um, ratio, target_mPa):
    if d_um<=0 or ratio<=0 or target_mPa<0: return {"status":"invalid_input","rpm":None}
    _,_,_,K,_,_=parameters(d_um,ratio)
    target=target_mPa*.001
    if K==0:
        return {"status":"zero_target_nonunique" if target==0 else "unreachable_density_matched_sphere", "rpm":None}
    floor=K*G
    if target<floor*(1-1e-12): return {"status":"below_gravity_floor", "rpm":None}
    if abs(target-floor)<=floor*1e-12: return {"status":"floor_only_zero_RPM_limit","rpm":0.}
    # Factored difference avoids avoidable cancellation at near-floor targets.
    a_c = math.sqrt((target/floor-1)*(target/floor+1))*G
    omega = math.sqrt(a_c/(RF*GEOMS[geometry]["radius_m"]))
    rpm=omega*60/(2*math.pi)
    status="candidate_within_1_to_20_RPM" if 1<=rpm<=20 else "candidate_outside_1_to_20_RPM"
    result=local(geometry,d_um,ratio,rpm)
    result.update(status=status, rpm=rpm, target_mPa=target_mPa)
    return result

def exact_step(z, axial, t, h, omega, B, D, rng=None):
    """Exact unconstrained rotating-frame transition; monitoring walls is discrete."""
    lam=B*omega*omega
    expa=np.exp(lam*h)
    c=lam+1j*omega
    q=np.where(np.abs(c)>1e-30, -np.expm1(-c*h)/np.where(np.abs(c)>1e-30,c,1), h)
    znew=expa*z+B*(-1j*G)*np.exp(-1j*omega*t)*expa*q
    if rng is not None:
        var=np.where(np.abs(lam)>1e-30, D*np.expm1(2*lam*h)/np.where(np.abs(lam)>1e-30,lam,1),2*D*h)
        znew=znew+np.sqrt(var)*(rng.standard_normal(z.shape)+1j*rng.standard_normal(z.shape))
        axial=axial+np.sqrt(2*D*h)*rng.standard_normal(axial.shape)
    return znew,axial

def verify():
    checks={}
    # Independent phase and sphere-area quadrature of full tangential vector.
    theta,wt=np.polynomial.legendre.leggauss(48)
    phase=np.arange(2048)*2*np.pi/2048
    errs=[]
    for geom in GEOMS:
        for d in (2,50,1000):
            for ratio in (.92,1.,1.2):
                for rpm in (1,20,500,1000):
                    dv,delta,B,K,D,tr=parameters(d,ratio)
                    ac=(rpm*2*np.pi/60)**2*RF*GEOMS[geom]["radius_m"]
                    # Slip axis changes with phase; area factor is integrated separately.
                    w2=B*B*((ac*np.cos(phase))**2+(ac*np.sin(phase)-G)**2)
                    area_mean=(3*MU/dv)**2*np.sum(wt*(1-theta**2))/2
                    val=np.sqrt(area_mean*np.mean(w2))
                    analytic=local(geom,d,ratio,rpm)["surface_area_cycle_rms_mPa"]*.001
                    errs.append(abs(val-analytic))
    checks["phase_and_surface_quadrature_max_abs_error_Pa"]=max(errs)
    inv_err=[]; monotonic=True
    for geom in GEOMS:
        for d in SIZES:
            for ratio in RATIOS:
                vals=[]
                for rpm in RPMS:
                    value=local(geom,d,ratio,rpm)["surface_area_cycle_rms_mPa"]
                    vals.append(value)
                    if ratio!=1:
                        inv_err.append(abs(inverse(geom,d,ratio,value)["rpm"]-rpm))
                monotonic &= all(a<=b for a,b in zip(vals,vals[1:]))
    checks["inverse_roundtrip_max_RPM_error"]=max(inv_err)
    checks["all_forward_sequences_nondecreasing"]=monotonic
    checks["neutral_nonzero_target_rejected"]=inverse("disk",2,1,.1)["status"]=="unreachable_density_matched_sphere"
    checks["neutral_zero_target_nonunique"]=inverse("disk",2,1,0)["status"]=="zero_target_nonunique"
    checks["below_gravity_floor_rejected"]=inverse("disk",2,1.08,.1)["status"]=="below_gravity_floor"
    # Independent explicit RK4 in lab coordinates vs exact rotating-frame solution.
    d,_,B,_,D,_=parameters(20,1.08); om=100*2*np.pi/60; dt=.001; T=2.
    zl=.008+.0j
    f=lambda zz:1j*om*zz+B*(om*om*zz-1j*G)
    for _ in range(round(T/dt)):
        k1=f(zl);k2=f(zl+dt*k1/2);k3=f(zl+dt*k2/2);k4=f(zl+dt*k3)
        zl+=dt*(k1+2*k2+2*k3+k4)/6
    zr,_=exact_step(np.array([.008+0j]),np.zeros(1),0,T,om,B,D)
    checks["lab_RK4_vs_exact_rotating_frame_error_um"]=float(abs(zr[0]-zl*np.exp(-1j*om*T))*1e6)
    # Semigroup comparison isolates deterministic transition implementation.
    z1,_=exact_step(np.array([.008+.001j]),np.zeros(1),0,3.7,om,B,D)
    za,_=exact_step(np.array([.008+.001j]),np.zeros(1),0,1.2,om,B,D)
    z2,_=exact_step(za,np.zeros(1),1.2,2.5,om,B,D)
    checks["deterministic_transition_semigroup_error_m"]=float(abs(z1[0]-z2[0]))
    rng=np.random.default_rng(2026112201);N=100000
    _,_,B,_,D,_=parameters(2,1.)
    zz,ax=exact_step(np.zeros(N,dtype=complex),np.zeros(N),0,300,20*2*np.pi/60,B,D,rng)
    squares=np.abs(zz)**2+ax*ax
    observed=float(squares.mean());expect=6*D*300;sem=float(squares.std(ddof=1)/np.sqrt(N))
    checks["Brownian_MSD_3d_test"]={"N":N,"seed":2026112201,"observed_um2":observed*1e12,"expected_um2":expect*1e12,"standard_error_um2":sem*1e12,"z_score":(observed-expect)/sem}
    checks["pass"]=(max(errs)<1e-12 and max(inv_err)<1e-4 and monotonic and abs((observed-expect)/sem)<4 and checks["lab_RK4_vs_exact_rotating_frame_error_um"]<.001)
    checks["scope"]="Algebra, quadrature, inverse and ideal-carrier propagator implementation; no experimental/native CFD validation. Wall first-hit has finite temporal monitoring."
    dump("verification.json",checks)
    assert checks["pass"],checks

def trajectory_batch(cases, rpm, dt, count=128, seed=20261122, record=False):
    """Parallel independent Brownian histories; stop at first sampled wall contact.

    Start on r=0.8R at midplane with the same equally spaced phases in each case.
    Absorbing stop is a first-contact diagnostic, not a physical sticking law.
    """
    n=len(cases); rng=np.random.default_rng(seed)
    om=rpm*2*np.pi/60
    R=np.array([GEOMS[c[0]]["radius_m"] for c in cases])[:,None]
    L=np.array([GEOMS[c[0]]["depth_m"] for c in cases])[:,None]
    pars=np.array([parameters(c[1],c[2]) for c in cases]);d=pars[:,0,None];B=pars[:,2,None];D=pars[:,4,None]
    z=RF*R*np.exp(1j*2*np.pi*(np.arange(count)+.5)[None,:]/count)
    z=np.broadcast_to(z,(n,count)).copy();a=np.zeros((n,count))
    active=np.ones((n,count),bool); first=np.full((n,count),np.nan)
    maxr=R-d/2; maxa=L/2-d/2
    initial=z.copy(); initial_a=a.copy(); exposure=np.zeros_like(a); saved=[]
    st=np.zeros((n,count)); maxRe=np.zeros((n,count))
    t=0.;steps=0;nextsave=0.
    while t<DURATION-1e-10 and np.any(active):
        h=min(dt,DURATION-t)
        if record and t>=nextsave-1e-10:
            saved.append((float(t),z[:,:8].copy(),a[:,:8].copy(),active[:,:8].copy()));nextsave+=1
        # Save snapshots at exact integer seconds as well as respecting max dt.
        if record and t<nextsave<t+h: h=nextsave-t
        zn,an=exact_step(z,a,t,h,om,B,D,rng)
        slip=B*(om*om*z-1j*G*np.exp(-1j*om*t))
        stress=np.sqrt(6)*MU*np.abs(slip)/d
        exposure+=np.where(active,stress*h,0)
        re=RHO*np.abs(slip)*d/MU;maxRe=np.maximum(maxRe,np.where(active,re,0))
        hit=active & ((np.abs(zn)>=maxr)|(np.abs(an)>=maxa))
        first[hit]=t+h
        # Keep last within-domain sample; no invented post-collision mechanics.
        keep=active&~hit;z=np.where(keep,zn,z);a=np.where(keep,an,a)
        active[hit]=False;t+=h;steps+=1
    rows=[]
    for j,c in enumerate(cases):
        base=local(*c,rpm)
        hits=~active[j];sur=active[j];live_r=np.abs(z[j,sur]); nr=int(sur.sum())
        row={"geometry":c[0],"diameter_um":c[1],"density_ratio":c[2],"rpm":rpm,"particles":count,
             "duration_s":DURATION,"max_monitor_step_s":dt,"steps_evaluated":steps,"seed":seed,
             "wall_contact_fraction":float(hits.mean()),"wall_contact_count":int(hits.sum()),
             "first_contact_min_s":float(np.nanmin(first[j])) if hits.any() else "",
             "first_contact_median_s_among_contacts":float(np.nanmedian(first[j])) if hits.any() else "",
             "survivors":nr,"survivor_mean_radius_mm":float(live_r.mean()*1000) if nr else "",
             "survivor_radius_std_mm":float(live_r.std()*1000) if nr else "",
             "survivor_mean_radial_change_um":float((live_r-RF*R[j,0]).mean()*1e6) if nr else "",
             "stopped_or_final_displacement_rms_um":float(np.sqrt(np.mean(np.abs(z[j]-initial[j])**2+(a[j]-initial_a[j])**2))*1e6),
             "mean_surface_stress_exposure_until_contact_or_300s_mPa_s":float(exposure[j].mean()*1000),
             "largest_sampled_slip_Re":float(maxRe[j].max()),"local_screen_criteria_pass":base["local_screen_criteria_pass"],
             "fixed_radius_300s_screen_pass":base["fixed_radius_300s_screen_pass"],"flags":base["flags"],
             "evidence_class":"ideal_rigid_carrier_Brownian_terminal_slip_simulation_not_native_CFD"}
        rows.append(row)
    if record:
        saved.append((float(t),z[:,:8].copy(),a[:,:8].copy(),active[:,:8].copy()))
        fname=f"trajectories_{rpm:g}rpm.npz"
        np.savez_compressed(OUT/fname,times=np.array([q[0] for q in saved]),pod_xy=np.array([q[1] for q in saved]),pod_z=np.array([q[2] for q in saved]),active=np.array([q[3] for q in saved]),cases=np.array(cases,dtype=str),first_hit=first,initial_xy=initial)
    return rows

def trajectories():
    rows=[]; start=time.time()
    for rpm in [1,10,20]:
        cases=[(g,d,r) for g in GEOMS for d in SIZES for r in [.92,1.,1.08]]
        rows+=trajectory_batch(cases,rpm,.1,record=True,seed=2026112200+rpm)
    # High-RPM model extrapolations for size sensitivity; invalid rows stay flagged.
    for rpm in [100,300,500,1000]:
        cases=[(g,d,r) for g in GEOMS for d in [2,20,100,200,500,1000] for r in [.92,1.08]]
        rows+=trajectory_batch(cases,rpm,min(.05,60/rpm/48),record=True,seed=2026112200+rpm)
    csvwrite("trajectory_summary.csv",rows)
    # Deterministic wall-monitor refinement separately from statistical noise.
    # For zero Brownian use a tiny-noise diameter? Instead an exact phase-sampled deterministic path below.
    screen=[]
    for geom,dum,ratio,rpm in [("disk",100,1.08,20),("tube",200,1.08,100),("disk",1000,.92,1)]:
        d,delta,B,K,D,tau=parameters(dum,ratio);om=rpm*2*np.pi/60;R=GEOMS[geom]["radius_m"]
        vals=[]
        for h in [.02,.01,.005]:
            tt=np.arange(0,DURATION+h/2,h);z=np.zeros(tt.shape,dtype=complex)
            cc=B*om*om+1j*om; lam=B*om*om
            # Stop analytical evaluation after conservative growth to avoid overflow.
            safe=np.minimum(tt,30/max(abs(lam),1e-30))
            z=np.exp(lam*safe)*(.8*R+B*(-1j*G)*(-np.expm1(-cc*safe))/cc)
            indices=np.flatnonzero(np.abs(z)>=R-d/2)
            vals.append(float(tt[indices[0]]) if len(indices) else None)
        screen.append({"geometry":geom,"diameter_um":dum,"density_ratio":ratio,"rpm":rpm,"monitor_steps_s":[.02,.01,.005],"deterministic_first_contact_s":vals})
    dump("trajectory_verification.json",{"cases":len(rows),"particles_per_case":128,"physical_loading_unchanged":True,"max_duration_s":300,"runtime_s":time.time()-start,"first_hit_monitor_refinement":screen,"notes":["Transitions are exact for the unbounded terminal-slip linear SDE, not for actual apparatus flow.","First contact is checked at discrete times; between-sample contacts can be missed. Contact sensitivity is only demonstrated for the listed deterministic cases.","Stops at contact are diagnostics, not adhesion, rebound or lubrication physics.","At r0=0.8R, equally spaced phases provide spatial phase sampling; Brownian paths are independent within each case.","Invalid Re, size and inertia rows are explicit model extrapolations, not validated large-particle predictions.","Two depths alone do not isolate thickness, because the two native geometries also have different radii; separate matched-radius fluid work is required."]})

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--skip-trajectories",action="store_true");args=ap.parse_args()
    verify()
    rows=[local(g,d,r,rpm) for g in GEOMS for d in SIZES for r in RATIOS for rpm in RPMS]
    csvwrite("particle_lookup_sweep.csv",rows)
    target_rows=[]
    for g in GEOMS:
        for d in SIZES:
            for r in RATIOS:
                for target in [0,.01,.05,.1,.2,.25,.5,1,2,5,10,20,50,100]:
                    inv=inverse(g,d,r,target)
                    target_rows.append({"geometry":g,"diameter_um":d,"density_ratio":r,"target_surface_area_cycle_rms_mPa":target,"candidate_rpm":inv["rpm"] if inv["rpm"] is not None else "","status":inv["status"],"local_screen_criteria_pass":inv.get("local_screen_criteria_pass",False),"fixed_radius_300s_screen_pass":inv.get("fixed_radius_300s_screen_pass",False),"peak_slip_Re":inv.get("peak_slip_Re",""),"rotation_St_eff":inv.get("rotation_St_eff",""),"flags":inv.get("flags",inv["status"])})
    csvwrite("inverse_grid.csv",target_rows)
    dump("model_manifest.json",{"prepared_date":"2026-11-22","model":"Isolated passive sphere in ideal already-spun-up rigid carrier; terminal deterministic slip and free-space Brownian diffusion","metric":"Tangential traction RMS over sphere area and uniform rotation phase at fixed r0=0.8R","not_metric":"Not ambient strain, wall shear, max stress, swimmer traction, or sustained trajectory-averaged actual CFD stress","fluid":{"density_kg_m3":RHO,"viscosity_Pa_s":MU,"temperature_K":TEMP,"gravity_m_s2":G},"geometry":GEOMS,"horizontal_axis":"z; lab gravity -y","particle_diameters_um":SIZES,"density_ratios":RATIOS,"rpms":RPMS,"lookup_rows":len(rows),"inverse_rows":len(target_rows),"baseline_native_reference":"dual-geometry-300s-20261118; only 10 RPM native anchors, no new CFD solves here","sources":SOURCES,"validity_policy":{"slip_Re_max":.1,"Omega_tau_eff_max":.01,"particle_rotation_Re_max":.1,"d_over_R_max":.01,"d_over_depth_max":.01,"radius_over_gap_max":.1,"fixed_radius_relative_change_limit":.1,"note":"Conservative user-facing screen policy, not certified error bounds. Passing does not establish physical validation."},"native_CFD_or_experimental_validation":False})
    if not args.skip_trajectories: trajectories()
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.glob("*") if p.is_file() and p.name!="hashes.json"}
    dump("hashes.json",hashes)
    print(json.dumps({"lookup_rows":len(rows),"inverse_rows":len(target_rows),"output":str(OUT)}))

if __name__=="__main__":main()
