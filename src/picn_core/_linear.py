"""Transparent fixed-matrix calculations for small synthetic designs only."""
import numpy as np
from scipy.linalg import solve_triangular


def spaces(matrix, relative_tol=None):
    """Full orthonormal coefficient row/null bases, including wide designs."""
    matrix = np.asarray(matrix, dtype=float)
    left, singular, right_t = np.linalg.svd(matrix, full_matrices=True)
    relative_tol = (max(matrix.shape, default=1) * np.finfo(float).eps
                    if relative_tol is None else relative_tol)
    threshold = relative_tol * (singular[0] if singular.size else 0)
    rank = int(np.sum(singular > threshold))
    return dict(rank=rank, singular=singular, threshold=threshold,
                row=right_t[:rank].T, null=right_t[rank:].T,
                range=left[:, :rank], complement=left[:, rank:])


def contrast_report(design, contrast):
    s = spaces(design)
    c = np.asarray(contrast, dtype=float)
    residual = np.linalg.norm(c @ s['null'])
    return dict(rank=s['rank'], null_residual=float(residual),
                estimable=bool(residual <= 1e-10 * np.linalg.norm(c)))


def dictionary(q, h):
    """One column per mechanism, column-major vec(h_k q_k^T)."""
    q, h = map(np.asarray, (q, h))
    if q.ndim != 2 or h.ndim != 2 or q.shape[1] != h.shape[1]:
        raise ValueError('Q,H must have the same number of mechanism columns')
    return np.stack([np.kron(q[:, k], h[:, k]) for k in range(q.shape[1])], axis=1)


def joint_reference(y, h, q, b, covariance=None, mode='unknown'):
    """Project in sample space before whitening the stacked residuals."""
    y, h, q, b = map(lambda a: np.asarray(a, dtype=float), (y, h, q, b))
    if not all(np.isfinite(a).all() for a in (y,h,q,b)):
        raise ValueError('mask missing genes explicitly before constructing design')
    if y.shape != (h.shape[0], q.shape[0]) or b.shape[0] != len(y):
        raise ValueError('sample/gene axes do not match')
    if h.shape[1] != q.shape[1]:
        raise ValueError('edge axis mismatch')
    if (covariance is None) != (mode == 'unknown') or mode not in ('known','working','unknown'):
        raise ValueError('unknown covariance cannot be registered as known or working')
    u = spaces(b)['complement']
    transform = np.kron(np.eye(q.shape[0]),u.T)
    yr, hr = u.T @ y, u.T @ h
    d = dictionary(q, hr)
    result = dict(u=u, transform=transform, yr=yr, hr=hr, d0=d,
                  covariance_mode=mode, calibration_scope={'known':'known_covariance_only',
                  'working':'working_metric_only','unknown':'unweighted_geometry_only'}[mode])
    if u.shape[1] == 0:
        return dict(result,status='NO_RESIDUAL_INFORMATION',rank=0,
                    row=np.zeros((q.shape[1],0)), null=np.eye(q.shape[1]))
    v = yr.ravel(order='F')
    if covariance is None:
        effective, response = d, v
        cov = None
    else:
        covariance = np.asarray(covariance, dtype=float)
        if covariance.shape != (y.size,y.size) or not np.isfinite(covariance).all() or not np.allclose(covariance,covariance.T):
            raise ValueError('invalid covariance')
        cov = transform @ covariance @ transform.T
        chol = np.linalg.cholesky(cov)
        effective = solve_triangular(chol,d,lower=True)
        response = solve_triangular(chol,v,lower=True)
    # Compare residual columns against the original dictionary scale when the
    # entire signal could be annihilated up to floating-point projection error.
    raw_scale = np.linalg.norm(dictionary(q,h),ord=2)
    propagation = np.linalg.norm(solve_triangular(chol,np.eye(len(v)),lower=True),ord=2) if cov is not None else 1.
    tol = max(effective.shape)*np.finfo(float).eps*raw_scale*propagation
    effective_scale = np.linalg.norm(effective,ord=2)
    svd = spaces(effective, tol/effective_scale if effective_scale else 0.)
    rank = svd['rank']
    theta = (svd['row'] @ ((svd['range'].T @ response)/svd['singular'][:rank])
             if rank else np.zeros(d.shape[1]))
    return dict(result,effective=effective,response=response,projected_covariance=cov,
                beta=theta,status='ESTIMABLE' if rank==d.shape[1] else 'PARTIAL_OR_NULL',**svd)

def contrast_estimate(fit, contrast):
    """One labelled-as-conditional contrast of a fixed-design reference solution."""
    a = np.asarray(contrast, dtype=float)
    if a.shape != (fit['null'].shape[0],) or not np.isfinite(a).all():
        raise ValueError('Invalid contrast on coefficient axis')
    estimable = np.linalg.norm(a @ fit['null']) <= 1e-10*np.linalg.norm(a)
    if not estimable or 'beta' not in fit:
        return dict(estimable=estimable, estimate=None, variance=None)
    coordinate = a @ fit['row']
    variance = None
    if fit['covariance_mode'] == 'known':
        variance = float(np.sum((coordinate / fit['singular'][:fit['rank']])**2))
    return dict(estimable=True,estimate=float(a @ fit['beta']),variance=variance,
                covariance_mode=fit['covariance_mode'])


def interaction_information(nuisance, z, mu, phi):
    """NB expected information with known offset and dispersion, on ln scale."""
    n,z,mu = map(lambda v:np.asarray(v,dtype=float),(nuisance,z,mu))
    if n.ndim!=2 or z.shape!=(len(n),) or mu.shape!=z.shape:
        raise ValueError('N,z,mu must have the same observation axis')
    if not np.isfinite(phi) or phi<0 or not np.isfinite(n).all() or not np.isfinite(z).all() or not np.isfinite(mu).all() or np.any(mu<=0):
        raise ValueError('Expected finite interior means and nonnegative dispersion')
    weights = np.sqrt(mu/(1+phi*mu))
    zstar = weights*z
    complement = spaces(weights[:,None]*n)['complement']
    residual = complement.T@zstar
    c = np.r_[np.zeros(n.shape[1]),1.]
    estimable = contrast_report(np.column_stack([n,z]),c)['estimable']
    info = float(residual@residual) if estimable else 0.
    return dict(estimable=estimable, effective_information=info,
                variance_log2=1/(np.log(2)**2*info) if info>0 else None)
