"""Exact propagation in number-difference density blocks, independent of ion_forward.py."""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eig, solve
from scipy.optimize import least_squares, brentq, minimize_scalar
from scipy.special import roots_hermitenorm, j1
from scipy.stats import f
root=Path(__file__).resolve().parent
N=8
osc=np.diag(np.sqrt(np.arange(1,N)),1)
z=np.kron(np.diag([-1.,1.]), np.eye(N))
a=np.kron(np.eye(2),osc)
u=np.kron(np.array([[0.,0.],[1.,0.]]),osc.T)
I=np.eye(2*N)

def comm(A):
    return -1j*(np.kron(I,A)-np.kron(A.T,I))

def diss(L):
    M=L.conj().T@L
    return np.kron(L.conj(),L)-.5*np.kron(I,M)-.5*np.kron(M.T,I)

diff=np.tile(np.arange(N),2)-np.repeat([0,1],N)
mask=(diff[None,:]==diff[:,None]).ravel(order='F'); ix=np.ix_(mask,mask)
ratepart=comm(2*np.pi*(u+u.T))[ix]
detpart=comm(np.pi*z)[ix]
heating=.020*(diss(a)+diss(a.T))[ix]
whiteop=.5*diss(z)[ix]
thermal=(.05/1.05)**np.arange(N); thermal/=sum(thermal)
initial=np.diag(np.r_[thermal,0*thermal]).ravel(order='F')[mask]
obs=np.array([np.diag(np.repeat([0,1],N)).ravel(order='F')[mask],np.diag(np.tile(np.arange(N),2)).ravel(order='F')[mask]])

def predict(t,rate,model):
    if model.startswith('slow'):
        angular_sigma=np.sqrt(2) if model=='slow' else 0
        nodes,weights=roots_hermitenorm(21); delta=nodes*angular_sigma/(2*np.pi); weights=weights/sum(weights)
        L0=rate*ratepart+heating
    else:
        delta,weights=[0],[1]; L0=rate*ratepart+heating+whiteop
    out=np.zeros((2,len(t)))
    for d,w in zip(delta,weights):
        val,U=eig(L0+d*detpart,check_finite=False)
        coef=(obs@U)*solve(U,initial,check_finite=False)[None,:]
        out+=w*(coef@np.exp(val[:,None]*t[None,:])).real
    return out

dat=np.genfromtxt(root/'inputs/fig2_all_phonons.csv',delimiter=',',names=True); t,y,width=(dat[x] for x in ('t_ms','value','halfbar'))
sd=np.genfromtxt(root/'inputs/fig2_pair_check.csv',delimiter=',',names=True); ts=sd['t_ms']; ys=.5*(sd['Pe_min_from_raster']+sd['Pe_max_from_raster'])
result={}; h0=1.92*j1(1.5)
for model in ('white','slow','slow-zero'):
    res=lambda r: predict(t,float(np.atleast_1d(r)[0]),model)[1]-y
    g=least_squares(res,[1.08],bounds=([.9],[1.15]),xtol=1e-12,ftol=1e-12,gtol=1e-12).x[0]
    v=res(g); sse=v@v; thresh=sse*(1+f.ppf(.95,1,29)/29.)
    prof=lambda r: np.sum(res(r)**2)-thresh
    ci=[brentq(prof,g-.08,g), brentq(prof,g,g+.08)]
    p=predict(ts,g,model)[0]; a=t<1
    e=least_squares(lambda r:res(r)[a],[1.0]).x[0]
    gw=least_squares(lambda r:res(r)/width,[1.04]).x[0]
    result[model]=dict(G_kHz=g, conditional_95_kHz=ci, offset_pct=100*(g/h0-1),spin_RMS=float(np.sqrt(np.mean((p-ys)**2))), motion_RMS=float(np.sqrt(np.mean(v**2))), chi2_at_unweighted=np.sum((v/width)**2),weighted_G_and_min_chi2=[gw,np.sum((res(gw)/width)**2)],late_RMS=np.sqrt(np.mean(res(e)[~a]**2)))
print(json.dumps(result,indent=2)); (root/'independent_regression.json').write_text(json.dumps(result,indent=2)+'\n')
