"""Closed-form outer bounds in the caller's fixed whitened coordinates (Foundation §9–10)."""
import numpy as np
from scipy.stats import chi2


def _finite(value, ndim):
    array=np.asarray(value,dtype=float)
    if array.ndim!=ndim or not np.isfinite(array).all():
        raise ValueError('Expected finite array of the specified dimension')
    return array


def design_error_bound(qhat,hhat,a,b,whitener):
    """hhat and b refer to residual-space columns; L is fixed on vec(h q^T)."""
    q,h=_finite(qhat,2),_finite(hhat,2)
    a,b=_finite(a,1),_finite(b,1)
    L=_finite(whitener,2)
    if h.shape[1]!=q.shape[1] or a.shape!=b.shape or a.size!=q.shape[1] or np.any(a<0) or np.any(b<0):
        raise ValueError('Incompatible error budgets')
    if L.shape!=(q.shape[0]*h.shape[0],)*2 or not L.size:
        raise ValueError('Whitening map has incompatible or empty residual space')
    per_edge=a*np.linalg.norm(h,axis=0)+b*np.linalg.norm(q,axis=0)+a*b
    return per_edge,float(np.linalg.norm(L,2)*np.linalg.norm(per_edge))


def gaussian_radius(m,rank,alpha,*,mode,correct_gaussian_whitening,independent_design):
    if not (0<alpha<1 and 0<rank<=m) or not correct_gaussian_whitening:
        raise ValueError('Requires justified Gaussian whitening and positive dimension')
    if mode=='projected' and not independent_design:
        raise ValueError('Projected noise calibration requires independence/valid conditional whitening')
    if mode not in ('full','projected'):
        raise ValueError('Specify full or projected noise')
    return float(np.sqrt(chi2.ppf(1-alpha,m if mode=='full' else rank)))


def stable_intervals(y, design, contrasts, *,delta,r,eta,calibration_source,
                     calibration_scope,mode,valid_whitening,independent_design=False):
    """Sensitivity or conditional simultaneous outer bounds, never optimized endpoints.

    valid_whitening certifies coordinates for calibrated inference. For a sensitivity
    exercise the caller may instead state a working whitening and assumed radii.
    """
    y,D,A=_finite(y,1),_finite(design,2),_finite(contrasts,2)
    if D.shape!=(len(y),A.shape[1]) or not D.shape[1]:
        raise ValueError('Dimensions differ')
    if mode not in ('full','projected') or calibration_scope not in ('SENSITIVITY_ONLY','EXACT_REFERENCE','APPROXIMATE','EMPIRICALLY_EVALUATED'):
        raise ValueError('Unrecognized mode or calibration scope')
    if not isinstance(calibration_source,dict) or not all(isinstance(calibration_source.get(k),str) and calibration_source[k].strip() for k in ('delta','r','eta')):
        raise ValueError('Every radius requires its own calibration source or sensitivity assumption')
    if not np.isfinite([delta,r,eta]).all() or min(delta,r,eta)<0:
        raise ValueError('Invalid error radius')
    if calibration_scope=='EXACT_REFERENCE' and not valid_whitening:
        raise ValueError('Working whitening cannot establish exact calibration')
    if mode=='projected' and not (valid_whitening and independent_design):
        raise ValueError('Projected mode requires justified design independence and conditional whitening')
    report=dict(mode=mode,construction='direct_parameter_bound',calibration_source=calibration_source,
                calibration_scope=calibration_scope,delta=delta,r=r,eta=eta,
                intervals=None,R=None,s=None,representative=None)
    if not len(y):
        return dict(report,status='NO_RESIDUAL_INFORMATION',rank=0)
    u,sv,vh=np.linalg.svd(D,full_matrices=False)
    tol=max(D.shape)*np.finfo(float).eps*sv[0]
    rank=int((sv>tol).sum())
    inverse=(vh[:rank].T/sv[:rank])@u[:,:rank].T
    theta=inverse@y
    report.update(rank=rank,rank_tolerance=tol,representative=theta)
    if rank<D.shape[1]:
        return dict(report,status='FULL_COLUMN_RANK_CERTIFICATE_UNAVAILABLE',s=0.)
    s=float(sv[-1]);report['s']=s
    if s<=delta:
        return dict(report,status='STABILITY_CERTIFICATE_UNAVAILABLE')
    R=(r+eta+delta*np.linalg.norm(theta))/(s-delta)
    center=A@theta
    width=np.linalg.norm(A@inverse,axis=1)*(r+eta+delta*(np.linalg.norm(theta)+R))
    return dict(report,status='BOUND_AVAILABLE',R=R,intervals=np.column_stack([center-width,center+width]))
