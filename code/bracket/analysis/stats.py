"""stats.py - error metrics, B_eff estimation, two-level bootstrap, Holm (frozen for design v2.1, section 7)."""
import numpy as np
from models import GP


def rms(z):
    """RMS of log errors, x100 (~ % relative error)."""
    return 100.0 * float(np.sqrt(np.mean(np.square(z))))


def fit_noise_gp(X, z, seed=0, restarts=4):
    """GP with noise term and wide bounds (as the 11-20 B_eff analysis). Returns fitted sklearn GPR."""
    from sklearn.gaussian_process import GaussianProcessRegressor as GPR
    from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C, WhiteKernel as Wk
    k = C(1.0, (1e-3, 1e3)) * Matern(np.ones(X.shape[1]), (1e-3, 1e3), nu=2.5) + Wk(1e-3, (1e-10, 1.0))
    return GPR(k, normalize_y=True, n_restarts_optimizer=restarts, random_state=seed).fit(X, z)


def noise_sd(g):
    return float(np.sqrt(g.kernel_.k2.noise_level) * g._y_train_std)


def beff(Xpool, zO, zR, Xeval, seed=0):
    """Design v2.1, 7.1: B_eff^2 = B_s^2 + sigma_R^2 - sigma_O^2, all fitted on the candidate pool.
    B_s = RMS at the evaluation points of the smooth part of a noise-term GP fitted to d = zO - zR (pool).
    sigma_O, sigma_R = noise terms of GPs fitted to zO and zR separately (effective noise). Units: log x100."""
    gd = fit_noise_gp(Xpool, zO - zR, seed)
    gO = fit_noise_gp(Xpool, zO, seed); gR = fit_noise_gp(Xpool, zR, seed)
    Bs = rms(gd.predict(Xeval)); sO = 100 * noise_sd(gO); sR = 100 * noise_sd(gR); sd = 100 * noise_sd(gd)
    b2 = Bs ** 2 + sR ** 2 - sO ** 2
    return dict(B_s=Bs, sigma_O=sO, sigma_R=sR, sigma_diff=sd, B_eff=float(np.sqrt(max(b2, 0.0))), B_eff2=b2)


def beff_alt(dpool, sigma_O, c=0.0):
    """Comparison estimate: mean(d^2) - 2 sigma_O^2 + 2c  (d in log x100 units)."""
    b2 = float(np.mean(np.square(dpool))) - 2 * sigma_O ** 2 + 2 * c
    return float(np.sqrt(max(b2, 0.0)))


def two_level_bootstrap(E_s, E_r, B=10000, seed=0):
    """Paired log-ratio statistic for strategy s vs random r.
    E_s, E_r: arrays (reps, test points) of squared log errors. Statistic = mean over reps of
    log( rms_s(rep) / rms_r(rep) ). Resamples reps and test points (same indices for both strategies).
    Returns (stat, lo95, hi95, lo90, hi90, p_two_sided)."""
    rng = np.random.default_rng(seed)
    R, N = E_s.shape

    def stat(ri, ti):
        a = np.sqrt(E_s[np.ix_(ri, ti)].mean(1)); b = np.sqrt(E_r[np.ix_(ri, ti)].mean(1))
        return float(np.mean(np.log(a / b)))
    s0 = stat(np.arange(R), np.arange(N))
    bs = np.empty(B)
    for i in range(B):
        bs[i] = stat(rng.integers(0, R, R), rng.integers(0, N, N))
    lo95, hi95 = np.percentile(bs, [2.5, 97.5]); lo90, hi90 = np.percentile(bs, [5, 95])
    p = 2 * min(np.mean(bs <= 0), np.mean(bs >= 0)); p = max(min(p, 1.0), 1.0 / B)
    return s0, lo95, hi95, lo90, hi90, p


def holm(pvals):
    p = np.asarray(pvals, float); m = len(p); order = np.argsort(p); adj = np.empty(m); run = 0.0
    for k, i in enumerate(order):
        run = max(run, (m - k) * p[i]); adj[i] = min(run, 1.0)
    return adj
