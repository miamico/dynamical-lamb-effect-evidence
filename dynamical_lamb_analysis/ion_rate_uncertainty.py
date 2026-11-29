"""Refit Cheng Fig. 2 and quantify the conditional precision of the effective pair rate.

Time is in ms and cyclic frequencies are in kHz. The SciPy and NLopt checks use
different algorithms and parameterizations of the same mean-occupation model.
Run from the source archive's root. See the README for the interpretation of
the plotted half-widths, the fixed-design bootstrap and missing calibrations.
"""
import argparse
import csv
import json
from pathlib import Path

import nlopt
import numpy as np
import scipy
from scipy.optimize import brentq, least_squares, minimize_scalar
from scipy.special import j1, jvp
from scipy.stats import f as fisher_f

ROOT = Path(__file__).resolve().parent
FMIN, FMAX = 1.0, 3.0  # The time trace resolves about four cycles in two ms.
MAX_DECAY = 4.0       # inverse ms; the optima are near zero
TWOPI = 2.0 * np.pi


def load_points(path, series=None):
    with Path(path).open() as handle:
        rows = list(csv.DictReader(handle))
    if series is not None:
        rows = [r for r in rows if r["series"] == series]
    points = sorted((float(r["t_ms"]), float(r["value"]), float(r["halfbar"]))
                    for r in rows)
    return np.asarray(points).T


def mean_trace(t, p):
    offset, amplitude, decay, frequency = p[:4]
    phase = p[4] if len(p) == 5 else 0.0
    return offset - amplitude * np.exp(-decay*t) * np.cos(TWOPI*frequency*t + phase)


def jacobian(t, p):
    _, amplitude, decay, frequency = p[:4]
    phase = p[4] if len(p) == 5 else 0.0
    envelope = np.exp(-decay*t)
    angle = TWOPI*frequency*t + phase
    cosine = envelope*np.cos(angle)
    sine = amplitude*envelope*np.sin(angle)
    columns = [np.ones_like(t), -cosine, amplitude*t*cosine, TWOPI*t*sine]
    if len(p) == 5:
        columns.append(sine)
    return np.column_stack(columns)


def scipy_fit(t, y, scales, start):
    """Bounded trust-region reflective fit to all parameters, with analytic Jacobian."""
    lo = [0, 0, 0, FMIN]
    hi = [2, 2, MAX_DECAY, FMAX]
    if len(start) == 5:
        lo.append(-np.pi)
        hi.append(np.pi)
    fit = least_squares(lambda p: (mean_trace(t,p)-y)/scales, start,
                        jac=lambda p: jacobian(t,p)/scales[:,None], bounds=(lo,hi),
                        method="trf", ftol=1e-11, xtol=1e-11, gtol=1e-11,
                        max_nfev=1500)
    if not fit.success:
        raise RuntimeError(fit.message)
    return fit.x, float(fit.fun @ fit.fun)


def multistart(t, y, scales, free_phase):
    fits = []
    for fseed in np.linspace(1.05, 2.95, 9):
        for decay in (0.05, 1.6):
            phases = (-0.6,0.6) if free_phase else (None,)
            for phase in phases:
                start = [0.55,0.45,decay,fseed]
                if phase is not None:
                    start.append(phase)
                fits.append(scipy_fit(t,y,scales,start))
    p, q = min(fits, key=lambda result: result[1])
    compatible = sum(abs(result[1]-q) < 1e-8*max(1,q) for result in fits)
    return p, q, {"starts":len(fits), "attaining_minimum":compatible}


def projected_loss(t, y, scales, decay, frequency, free_phase=True):
    """Profile out offset, cosine and (if free) sine coefficients by linear least squares."""
    envelope = np.exp(-decay*t)
    angle = TWOPI*frequency*t
    columns = [np.ones_like(t), envelope*np.cos(angle)]
    if free_phase:
        columns.append(envelope*np.sin(angle))
    design = np.column_stack(columns)/scales[:,None]
    values = y/scales
    coefficients = np.linalg.lstsq(design, values, rcond=None)[0]
    residual = design @ coefficients - values
    return float(residual @ residual)


def nlopt_check(t, y, scales, free_phase):
    """NLopt's derivative-free BOBYQA for only the nonlinear variables."""
    def objective(x, grad):
        return projected_loss(t,y,scales,x[0],x[1],free_phase)

    optimizer = nlopt.opt(nlopt.LN_BOBYQA, 2)
    optimizer.set_lower_bounds([0,FMIN])
    optimizer.set_upper_bounds([MAX_DECAY,FMAX])
    optimizer.set_min_objective(objective)
    optimizer.set_initial_step([0.08,0.03])
    optimizer.set_xtol_abs([1e-9,1e-10])
    optimizer.set_maxeval(600)
    results = []
    for fseed in np.linspace(1.08, 2.92, 9):
        for decay in (0.13,1.25):
            try:
                solution = optimizer.optimize([decay,fseed])
            except nlopt.RoundoffLimited:
                continue
            results.append((optimizer.last_optimum_value(),solution[1]))
    q, frequency = min(results)
    return float(frequency), float(q)


def conditional_profile(t, y, s, p, minimum):
    """Approximate F-profile, with independent Gaussian noise and unknown common scale."""
    n, k = len(t), len(p)
    threshold = minimum * (1 + fisher_f.ppf(.95,1,n-k)/(n-k))
    def diff(frequency):
        def loss(decay):
            return projected_loss(t,y,s,decay,frequency,len(p)==5)
        interior = minimize_scalar(loss,bounds=(0,MAX_DECAY),method="bounded",
                                   options={"xatol":1e-9})
        return min(loss(0),interior.fun,loss(MAX_DECAY))-threshold
    def crossing(direction):
        f0 = p[3]
        for step in np.arange(.002,.65,.002):
            f1 = f0 + direction*step
            if diff(f1)>0:
                return float(brentq(diff, *sorted((f0,f1))))
        raise ValueError("Could not bracket the profile crossing in the selected frequency mode.")
    return [crossing(-1),crossing(1)]


def bootstrap_ci(t, y, p, nrep, seed):
    """Fixed-design wild bootstrap using HC2 scores and Rademacher signs.

    The primary fit uses equal weights. Bootstrap draws keep the time grid and
    nominal timescale fixed; they refit every nuisance parameter including
    nonnegative decay. The frequency interval is the percentile interval over
    successful draws, conditional on the sampled trace and independent errors.
    """
    rng = np.random.default_rng(seed)
    scales = np.ones_like(t)
    J = jacobian(t,p)
    # Use the local tangent in the mean function for leverage when a coefficient
    # is on its bound. Re-estimation in every simulated data set permits positive decay.
    if p[2] < 1e-7:
        J = np.delete(J,2,axis=1)
    basis, _ = np.linalg.qr(J,mode="reduced")
    leverage = np.sum(basis*basis,axis=1)
    means = mean_trace(t,p)
    residual = (y-means)/np.sqrt(1-leverage)
    frequencies = np.empty(nrep)
    for rep in range(nrep):
        draw = means + rng.choice((-1.,1.),len(t))*residual
        params, q = scipy_fit(t,draw,scales,p)
        # For a deterministic subset, check local initialization at two other frequencies.
        if rep < 40:
            for df in (-.12,.12):
                start = p.copy()
                start[3] += df
                candidate, objective = scipy_fit(t,draw,scales,start)
                if objective < q:
                    params, q = candidate, objective
        frequencies[rep] = params[3]
    return {"draws":nrep, "seed":seed, "sd_kHz":float(np.std(frequencies,ddof=1)),
            "percentiles_2p5_50_97p5_kHz":np.quantile(frequencies,[.025,.5,.975]).tolist()}


def variants(t, y, bars):
    result = {}
    for name, s, use_phase in [
        ("equal_free_phase",np.ones_like(t),True),
        ("equal_zero_phase",np.ones_like(t),False),
        ("halfwidth_free_phase",bars,True),
        ("halfwidth_zero_phase",bars,False),
    ]:
        p, q, starts = multistart(t,y,s,use_phase)
        f2,q2 = nlopt_check(t,y,s,use_phase)
        if abs(p[3]-f2)>1e-5 or abs(q-q2)>1e-6*max(q,1):
            raise RuntimeError(f"Optimizer disagreement for {name}: {(p[3],q)} vs {(f2,q2)}")
        row = {"parameters":p.tolist(),"f_kHz":float(p[3]),"C_kHz":float(p[3]/2),
               "NLopt_f_kHz":f2,"sum_squared_residuals":q,
               "nominal_residual_df":int(len(y)-len(p)),"scipy_multistart":starts}
        if use_phase:
            J = jacobian(t,p)/s[:,None]
            cov = np.linalg.inv(J.T @ J)
            row["local_corr_f_phase"] = float(cov[3,4]/np.sqrt(cov[3,3]*cov[4,4]))
            row["residual_scale_F_profile_95_kHz"] = conditional_profile(t,y,s,p,q)
        result[name]=row
    return result


def summarize(t, y, bars, reps, seed):
    fits = variants(t,y,bars)
    p = np.array(fits["equal_free_phase"]["parameters"])
    bootstrap = bootstrap_ci(t,y,p,reps,seed)
    loo = []
    for omitted in range(len(t)):
        keep = np.arange(len(t)) != omitted
        params, _ = scipy_fit(t[keep],y[keep],np.ones(sum(keep)),p)
        loo.append(params[3])
    residual = y-mean_trace(t,p)
    return {"marker_count":len(t),"fits":fits,"equal_free_phase_wild_bootstrap":bootstrap,
            "leave_one_point_out_frequency_range_kHz":[float(min(loo)),float(max(loo))],
            "rms_phonons":float(np.sqrt(np.mean(residual**2))),
            "lag1_residual_correlation_descriptive":float(np.corrcoef(residual[:-1],residual[1:])[0,1])}


def prediction(frequency, drive_std=None, correlation=None):
    x, u = 1.92, 1.5  # x=g0/(2*pi), in kHz
    C = x*j1(u)
    result = {"x_kHz":x,"u":u,"nominal_C_kHz":C,"nominal_f_kHz":2*C,
            "C_gradient_wrt_x_and_u":[j1(u),x*jvp(1,u)],
            "fractional_C_change_per_fractional_u_change":u*jvp(1,u)/j1(u),
            "x_kHz_if_entire_central_difference_were_in_x":frequency/(2*j1(u)),
            "u_if_entire_central_difference_were_in_u_lower_Bessel_branch":
              brentq(lambda new_u:2*x*j1(new_u)-frequency,1.0,u)}
    if drive_std is not None:
        sx, su = drive_std
        covariance = np.array([[sx*sx,correlation*sx*su],
                               [correlation*sx*su,su*su]])
        gradient = np.asarray(result["C_gradient_wrt_x_and_u"])
        sd = float(np.sqrt(max(0.0,gradient @ covariance @ gradient)))
        result["external_calibration_propagation"] = {
            "std_x_kHz":sx,"std_u":su,"correlation":correlation,
            "delta_method_C_std_kHz":sd,"delta_method_f_std_kHz":2*sd}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all",type=Path,default=ROOT/"inputs/fig2_all_phonons.csv")
    parser.add_argument("--subset",type=Path,default=ROOT/"inputs/cheng_figure2.csv")
    parser.add_argument("--out",type=Path,default=ROOT/"inputs/ion_rate_uncertainty.json")
    parser.add_argument("--bootstrap",type=int,default=4999)
    parser.add_argument("--drive-std",type=float,nargs=2,metavar=("SD_X_KHZ","SD_U"),
                        help="Supply external calibration standard uncertainties; also set --drive-correlation.")
    parser.add_argument("--drive-correlation",type=float,
                        help="Correlation of x and u; enter 0 only if independence is justified.")
    args = parser.parse_args()
    if args.bootstrap < 100:
        parser.error("Use at least 100 bootstrap replicates.")
    if (args.drive_std is None) != (args.drive_correlation is None):
        parser.error("Supply both calibration uncertainties and their correlation together.")
    if args.drive_std is not None:
        if not all(np.isfinite(args.drive_std)) or min(args.drive_std) < 0:
            parser.error("Calibration standard uncertainties must be finite and nonnegative.")
        if not -1 <= args.drive_correlation <= 1:
            parser.error("Calibration correlation must be between -1 and 1.")
    complete = summarize(*load_points(args.all),args.bootstrap,20261128)
    subset = variants(*load_points(args.subset,"n_on"))
    result = {"scipy_version":scipy.__version__,"nlopt_version":nlopt.__version__,
              "parameter_order":["offset","amplitude","decay_per_ms","frequency_kHz","phase_rad_if_free"],
              "complete_figure":complete,"both_cap_subset_fits":subset,
              "prediction_sensitivity":prediction(complete["fits"]["equal_free_phase"]["f_kHz"],
                                                  args.drive_std,args.drive_correlation)}
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"complete_fit":complete["fits"]["equal_free_phase"],
                      "complete_bootstrap":complete["equal_free_phase_wild_bootstrap"],
                      "prediction_sensitivity":result["prediction_sensitivity"]},indent=2))
