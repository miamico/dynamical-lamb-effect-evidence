"""Refit Lu et al. Fig. 4(a). No access to the paper or network is needed to run."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from threadpoolctl import threadpool_limits

from physics import BlueResponse, FiniteProbe, dce_response, dce_occupancy, exact_figure5, mixed_pair_element, lowering, commutator, dissipator
from geometry import geometry

ROOT = Path(__file__).resolve().parent
HOLDS = [(4790.05,4790.90), (4791.60,4792.10)]  # marked regions C and D in Fig. 4(a)
REF = 4790.0


def get_data():
    raw = np.genfromtxt(ROOT/'figure4a.csv', delimiter=',',names=True)
    x,y = np.unique(raw['flux_MHz']),np.unique(raw['probe_MHz'])
    data=raw['normalized_transmission'].reshape((len(x),len(y)))
    return x,y,data


def split(x):
    held = np.zeros(len(x),bool)
    excluded = held.copy()
    for lo,hi in HOLDS:
        held |= (x>=lo)&(x<=hi)
        # Remove adjacent raster bins from training as a guard against image interpolation.
        excluded |= (x>=lo-.15)&(x<=hi+.15)
    return ~excluded,held


BLUE_NAMES = ['flux_center_MHz','cavity_g_MHz','pull_MHz','G_MHz','kappa_MHz','gamma1_MHz','gamma_phi_MHz']
SPECS = {
    'blue':(BLUE_NAMES,
        [4790.46,5348.5,2.35,.37,1.5,.017,.015],
        [4788.5,5347.3,1.,.015,.35,.001,0.],
        [4792.2,5349.8,3.8,2.,4.0,.25,.6]),
    'blue_fixed_rates':(BLUE_NAMES[:4],
        [4790.46,5348.5,2.35,.37],[4788.5,5347.3,1.,.015],[4792.2,5349.8,3.8,2.]),
    'incoherent':(['pump_center_MHz','cavity_g_MHz','pull_MHz','kappa_g_MHz','kappa_e_MHz','width_MHz','peak_population','floor_population'],
        [4790.2,5348.5,2.35,1.6,1.6,2.0,.96,.02],
        [4786,5347.,.5,.35,.35,.12,.02,0],
        [4793,5350.,4.6,5,5,14.,1,.45]),
    'dce':(['cavity_signal_at_ref_MHz','kappa_MHz','lambda_MHz'],
        [5348.,1.8,10.],[5344.,.3,0],[5351.,8.,200.]),
    'passive':(['cavity_MHz','kappa_MHz'],[5348.0,2.],[5344.,.3],[5351.,8.])
}


# Smooth variation of delivered pump amplitude is reported in the supplement.
# The exp slope is an empirical transfer curve across this narrow scan.
SPECS['finite_blue'] = (
    BLUE_NAMES+['readout_matrix_element_MHz','pump_log_slope_per_5MHz'],
    [4790.27,5348.44,2.26,.345,.705,.0125,.70,.345,-.172],
    [4788.5,5347.3,1,.02,.4,.001,0.,.008,-1.5],
    [4792.,5349.8,3.8,2.,4.,.3,3.,1.,1.5])
SPECS['finite_low_dephasing'] = (SPECS['finite_blue'][0],SPECS['finite_blue'][1],SPECS['finite_blue'][2],
                                [4792.,5349.8,3.8,2.,4.,.3,.03,1.,1.5])
SPECS['finite_constant'] = ([v for v in SPECS['finite_blue'][0][:-1]],SPECS['finite_blue'][1][:-1],
                            SPECS['finite_blue'][2][:-1],[4792.,5349.8,3.8,2.,4.,.3,.7,1.])
names, initial, lower, upper = SPECS['incoherent']
SPECS['incoherent_skew'] = (names+['right_width_MHz'],initial+[2.5],lower+[.12],upper+[14.])

def response(model,p,x,y,blue):
    if model.startswith('finite'):
        return abs(blue.amplitude(x,y,*p))
    if model.startswith('blue'):
        if model=='blue_fixed_rates':
            p = [*p,1.6,.0076,.003]
        return abs(blue.susceptibility(x,y,*p))
    if model.startswith('incoherent'):
        center,fg,pull,kg,ke,width,peak,floor=p[:8]
        if model=='incoherent_skew':
            width=np.where(x<center,width,p[8])
        pe = (floor+(peak-floor)/(1+((x-center)/width)**2))[:,None]
        return abs((1-pe)/(kg/2-1j*(y-fg))+pe/(ke/2-1j*(y-fg+pull)))
    if model=='dce':
        return abs(dce_response(x,y,*p))
    if model=='passive':
        return abs(dce_response(x,y,*p,0))
    raise ValueError(model)


def background(x,y):
    xx,yy = np.meshgrid((x-REF)/5, (y-5347.)/5,indexing='ij')
    return np.stack([xx*0+1,xx,yy], axis=-1).reshape(-1,3)


def fit_model(model,x,y,data,train,held,blue,start=None,power=1):
    names,p0,lo,hi=SPECS[model]
    if start is not None:
        p0=start
    p0=np.clip(p0,np.asarray(lo)+1e-8,np.asarray(hi)-1e-8)
    xt,dt=x[train],data[train]
    bg=background(xt,y)
    def evaluate(p, full=False):
        sig=response(model,p,xt,y,blue)**power
        design=np.column_stack([sig.ravel(),bg])
        lin=np.linalg.lstsq(design,dt.ravel(),rcond=None)[0]
        if not full:
            return design@lin-dt.ravel()
        allsig = response(model,p,x,y,blue)**power
        allpred=(allsig.ravel()*lin[0]+background(x,y)@lin[1:]).reshape(data.shape)
        return lin,allpred
    opt=least_squares(evaluate,p0,bounds=(lo,hi),x_scale='jac',ftol=3e-8,xtol=3e-10,gtol=5e-8,max_nfev=150)
    lin,pred=evaluate(opt.x,True)
    def rmse(mask):
        return float(np.sqrt(np.mean((pred[mask]-data[mask])**2)))
    stats={'parameters':dict(zip(names,opt.x)),'linear_gain_background_x_y':lin.tolist(),
           'train_rmse':rmse(train),'holdout_rmse':rmse(held),
           'holdout_by_region':[rmse((x>=l)&(x<=h)) for l,h in HOLDS],
           'all_rmse':rmse(np.ones(len(x),bool)),'function_evaluations':int(opt.nfev),
           'optimizer_message':opt.message,'active_bounds':opt.active_mask.tolist()}
    return stats,pred


def dce_diagnostics(x,y,data,train,held,detuning,kappa):
    # Independent zero-temperature check of the analytic single-mode DCE formula.
    a=lowering(7)
    n=a.T@a
    H=(detuning/2)*n+(a.T@a.T+a@a)/2  # illustrative λ = 1 MHz
    L=commutator(H)+kappa*dissipator(a)
    L[0]=np.eye(len(a)).ravel(order='F')
    rhs=np.zeros(len(L)); rhs[0]=1
    rho=np.linalg.solve(L,rhs).reshape(a.shape,order='F')
    population=float(np.trace(n@rho).real)
    profile={}
    for lam in (0.,25.,100.,200.):
        def fit_at(p,whole=False):
            selected=x[train]
            basis=np.column_stack([np.abs(dce_response(selected,y,*p,lam)).ravel(),background(selected,y)])
            lin=np.linalg.lstsq(basis,data[train].ravel(),rcond=None)[0]
            if not whole:
                return basis@lin-data[train].ravel()
            return (np.abs(dce_response(x,y,*p,lam)).ravel()*lin[0]+background(x,y)@lin[1:]).reshape(data.shape)
        result=least_squares(fit_at,[5348.,1.5],bounds=([5344.,.3],[5351.,8.]))
        predicted=fit_at(result.x,True)
        profile[str(lam)]=float(np.sqrt(np.mean((predicted[held]-data[held])**2)))
    return {'single_mode_numeric_n_if_lambda_1MHz':population,
            'single_mode_analytic_n_if_lambda_1MHz':float(dce_occupancy(detuning,kappa,1.)),
            'fixed_lambda_MHz_holdout_profile':profile}


def run(output, sensitivity=True):
    import scipy
    import sys

    output.mkdir(parents=True,exist_ok=True)
    x,y,data=get_data()
    train,held=split(x)
    weak=BlueResponse(4)
    nonlinear=FiniteProbe(6)
    fits={}; maps={}
    for name in ('finite_blue','incoherent_skew','dce','passive','blue','blue_fixed_rates'):
        simulator=nonlinear if name.startswith('finite') else weak
        fits[name],maps[name]=fit_model(name,x,y,data,train,held,simulator)
        print(name,'holdout RMSE',round(fits[name]['holdout_rmse'],6),flush=True)

    p=list(fits['finite_blue']['parameters'].values())
    gain,*bg=fits['finite_blue']['linear_gain_background_x_y']
    check_x,check_y=x[::4],y[::3]
    a6=nonlinear.amplitude(check_x,check_y,*p)
    a8=FiniteProbe(8).amplitude(check_x,check_y,*p)
    direct=nonlinear.amplitude(check_x[::5],check_y[::4],*p,direct=True)
    weak_limit_args=[*p[:7],1e-5,0.]
    a_small=FiniteProbe(4).amplitude(check_x,check_y,*weak_limit_args)
    a_linear=weak.susceptibility(check_x,check_y,*p[:7])
    passive_exact=-1j/(p[4]/2-1j*(y[None,:]-p[1]))
    removed=np.abs(passive_exact)*gain+(background(x,y)@np.asarray(bg)).reshape(data.shape)
    checks={'test_bins':int(held.sum()*len(y)),'flux_bin_MHz':float(np.mean(np.diff(x))),
            'probe_bin_MHz':float(np.mean(np.diff(y))),
            'figure4_G_off_same_nuisance_holdout_rmse':float(np.sqrt(np.mean((removed[held]-data[held])**2))),
            'levels6_vs8_rms_in_transmission':float(np.sqrt(np.mean((np.abs(a8)-np.abs(a6))**2))*gain),
            'levels6_vs8_max_in_transmission':float(np.max(np.abs(np.abs(a8)-np.abs(a6)))*gain),
            'direct_vs_resolvent_mag_max':float(np.max(abs(direct-a6[::5,::4]))),
            'low_probe_vs_linear_susceptibility_max':float(np.max(abs(a_small-a_linear)))}
    if sensitivity:
        details={}
        for tag,model,power,model_obj,start in (
                ('blue_constant_pump','finite_constant',1,FiniteProbe(5),p[:-1]),
                ('blue_small_dephasing','finite_low_dephasing',1,FiniteProbe(5),p),
                ('blue_power_readout','finite_blue',2,FiniteProbe(5),p),
                ('incoherent_power_readout','incoherent_skew',2,weak,None),
                ('dce_power_readout','dce',2,weak,None)):
            details[tag],extra_map=fit_model(model,x,y,data,train,held,model_obj,start,power=power)
            if tag=='blue_small_dephasing':
                maps['blue_small_dephasing']=extra_map
                pp=list(details[tag]['parameters'].values())
                gg=details[tag]['linear_gain_background_x_y'][0]
                small5=model_obj.amplitude(check_x,check_y,*pp)
                small7=FiniteProbe(7).amplitude(check_x,check_y,*pp)
                checks['low_dephasing_levels5_vs7_rms_in_transmission']=float(gg*np.sqrt(np.mean((abs(small5)-abs(small7))**2)))
            print(tag,'holdout RMSE',round(details[tag]['holdout_rmse'],6),flush=True)
        checks['sensitivity_fits']=details

    geo=geometry(x,y,data)
    geometry_sensitivity={str(w):{k:v for k,v in geometry(x,y,data,w).items() if not isinstance(v,list)}
                          for w in (.40,.50,.65,.80)}
    fg=p[1]; fe=fg-p[2]; pump=2*p[0]; fq=pump-fe; det=2*fg-pump
    g=p[3]
    checks['dce_diagnostics']=dce_diagnostics(x,y,data,train,held,det,p[4])
    # Counterexample in the bare basis. Diagonalize a different microscopic pump
    # for each case and compare the two dressed resonances, not just their amplitudes.
    exchange=100.
    _,low=mixed_pair_element(det,exchange,0.,0.)
    g_bare=g/low[0]
    lam_alt=np.sqrt(2)*g/low[1]
    cases={}
    for name,bb,lam in (('direct',g_bare,0.),('cavity_mediated',0.,lam_alt)):
        hop=np.sqrt(2)*exchange
        H=np.array([[0.,bb,lam/np.sqrt(2)],[bb,hop**2/det,hop],[lam/np.sqrt(2),hop,det]])
        levels=np.linalg.eigvalsh(H)
        cases[name]={'bare_blue_MHz':float(bb),'cavity_pair_lambda_MHz':float(lam),
                     'projected_G_MHz':float(mixed_pair_element(det,exchange,bb,lam)[0]),
                     'resonant_eigenvalues_MHz':levels.tolist(),'low_gap_MHz':float(levels[1]-levels[0])}
    pe,nphot=exact_figure5()
    fig5={'inputs_MHz':{'G':.5,'kappa':1.6,'gamma1':.0076,'gamma_phi':.003},'Pe':float(pe),
          'mean_photons':float(nphot),'Bloch_length':float(abs(2*pe-1)),'reported_Bloch_length':.93,
          'inferred_Pe_if_diagonal':.965}
    summary={'environment':{'python':sys.version.split()[0],'numpy':np.__version__,'scipy':scipy.__version__},
        'data_shape':list(data.shape),'training_flux_columns':int(train.sum()),'held_flux_columns':int(held.sum()),
        'buffer_flux_columns':int((~(train|held)).sum()),'held_intervals_MHz':HOLDS,'fits':fits,'checks':checks,
        'geometry':geo,'geometry_background_width_sensitivity':geometry_sensitivity,
        'fig4':{'f_pair_MHz':pump,'f_r_g_MHz':fg,'f_r_e_MHz':fe,'f_q_effective_MHz':fq,
                'degenerate_DCE_frequency_MHz':2*fg,'dce_detuning_MHz':det,
                'dce_cold_occupancy_if_lambda_1MHz':float(dce_occupancy(det,p[4],1.))},
        'path_degeneracy_example':{'assumed_static_exchange_MHz':exchange,'cases':cases},'fig5':fig5}
    (output/'results.json').write_text(json.dumps(summary,indent=2)+'\n')
    np.savez_compressed(output/'maps.npz',x=x,y=y,data=data,train=train,held=held,**maps)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'results')
    parser.add_argument('--skip-sensitivity',action='store_true',help='Run the primary comparison and cutoff checks only')
    args=parser.parse_args()
    with threadpool_limits(limits=1):
        run(args.output,sensitivity=not args.skip_sensitivity)
