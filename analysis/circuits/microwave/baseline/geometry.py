"""A local, frequency-only test independent of the full intensity fit."""
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d


def locate(x,row,window,maximum):
    candidates=np.flatnonzero((x>=window[0])&(x<=window[1]))
    score=row if maximum else -row
    k=candidates[score[candidates].argmax()]
    if k==candidates[0] or k==candidates[-1]:
        raise ValueError('Ridge extremum at window edge')
    y0,y1,y2=score[k-1:k+2]
    offset=0.5*(y0-y2)/(y0-2*y1+y2)
    return x[k]+offset*(x[k+1]-x[k])


def geometry(x,y,data,width=.57):
    dx=np.mean(np.diff(x))
    smooth=gaussian_filter(data,(.65,.55))
    contrast=smooth-gaussian_filter1d(smooth,width/dx,axis=0)
    bands=[(5345.50,5346.77,4789.65,4791.40,False),(5347.95,5348.94,4791.05,4792.68,True)]
    coords=[]
    for ylo,yhi,xlo,xhi,maximum in bands:
        rows=np.flatnonzero((y>=ylo)&(y<=yhi))
        pos=[locate(x,contrast[:,j],(xlo,xhi),maximum) for j in rows]
        coords.append(np.column_stack([pos,y[rows]]))
    low,high=coords
    # Predict the upper feature using its observed probe frequencies, the lower
    # feature's intercept and the harmonic index two, without an upper-band fit.
    fq=float(np.mean(2*low[:,0]-low[:,1]))
    residual=high[:,0]-(high[:,1]+fq)/2
    both=np.vstack(coords)
    def slope(arr):
        return float(1/np.polyfit(arr[:,1]-5346.,arr[:,0]-4790.,1)[0])
    return {'slope_free_low':slope(low),'slope_free_high':slope(high),'slope_free_both':slope(both),
            'qubit_intercept_from_C_MHz':fq,'upper_pump_prediction_rmse_MHz':float(np.sqrt(np.mean(residual**2))),
            'upper_pump_prediction_bias_MHz':float(np.mean(residual)),
            'C_points_flux_probe_MHz':low.tolist(),'D_points_flux_probe_MHz':high.tolist()}
