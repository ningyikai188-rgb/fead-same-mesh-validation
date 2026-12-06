"""models.py - surrogates and pool-based active learning (frozen for design v2.1).

GP: scikit-learn GPR on log(y), ARD Matern-5/2, normalize_y, 2 optimizer restarts (same as the 11-15 study, al_core.py).
    'GPint' = interpolating (jitter 1e-8); 'GPnug' = with a WhiteKernel noise term.
MLP / RF: as experiment B (b_models.py): MLP 2x32 tanh, L-BFGS, alpha by 5-fold CV, ensemble of 5; RF 500 trees,
    max_features by 5-fold CV.
Active learning: random, MIPT (Crombecq et al. 2011, threshold 0.5/n on the unit cube), EIGF, MEPE; n0 = 40, one point
    at a time, hyperparameters re-optimised every 5 steps (as in the 11-15 study). Test-set predictions are stored at
    the checkpoints so that errors can be bootstrapped over test points.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, warnings
from scipy.linalg import solve_triangular
from scipy.spatial.distance import cdist
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel, WhiteKernel
from sklearn.neural_network import MLPRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold
from sklearn.exceptions import ConvergenceWarning
warnings.filterwarnings("ignore", category=ConvergenceWarning)
warnings.filterwarnings("ignore", message=".*close to the specified")


class GP:
    def __init__(self, dim, noise=False, jitter=1e-8):
        self.dim, self.noise, self.jitter, self.kernel_ = dim, noise, jitter, None

    def fit(self, X, z, optimize=True, seed=0):
        if optimize or self.kernel_ is None:
            k = ConstantKernel(1.0, (1e-2, 1e3)) * Matern(np.ones(self.dim), (5e-2, 5e1), nu=2.5)
            if self.noise:
                k = k + WhiteKernel(1e-4, (1e-8, 1e-1))
            g = GaussianProcessRegressor(k, alpha=self.jitter, normalize_y=True, n_restarts_optimizer=2, random_state=seed)
        else:
            g = GaussianProcessRegressor(self.kernel_, alpha=self.jitter, normalize_y=True, optimizer=None)
        g.fit(X, z)
        self.g, self.kernel_, self.X, self.z = g, g.kernel_, X, z
        return self

    def predict(self, X, return_std=False):
        return self.g.predict(X, return_std=return_std)

    def noise_sd(self):
        """Effective noise standard deviation in the units of z (log)."""
        if not self.noise:
            return 0.0
        return float(np.sqrt(self.g.kernel_.k2.noise_level) * self.g._y_train_std)

    def loo(self):
        Li = solve_triangular(self.g.L_, np.eye(len(self.X)), lower=True)
        return self.g.alpha_.ravel() / (Li ** 2).sum(0) * self.g._y_train_std


class Std:
    def fit(self, a):
        self.m, self.s = a.mean(0), a.std(0) + 1e-12; return self
    def f(self, a): return (a - self.m) / self.s
    def b(self, a): return a * self.s + self.m


def _cv_pick(make, params, X, z, seed):
    kf = KFold(5, shuffle=True, random_state=seed); best, bs = None, np.inf
    for p in params:
        e = sum(np.sum((make(p, seed).fit(X[tr], z[tr]).predict(X[va]) - z[va]) ** 2) for tr, va in kf.split(X))
        if e < bs:
            best, bs = p, e
    return best


class Ens:
    """kind 'MLP' or 'RF' on z = log(y)."""
    def __init__(self, kind, seed=0):
        self.kind, self.seed = kind, seed

    def fit(self, X, z):
        self.sx, self.sz = Std().fit(X), Std().fit(z)
        Xs, zs = self.sx.f(X), self.sz.f(z)
        if self.kind == "MLP":
            mk = lambda a, s: MLPRegressor(hidden_layer_sizes=(32, 32), activation="tanh", solver="lbfgs", alpha=a, max_iter=3000,
                                           tol=1e-7, random_state=s)
            p = _cv_pick(mk, [1e-4, 1e-3, 1e-2, 1e-1], Xs, zs, self.seed)
            self.models = [mk(p, 1000 * self.seed + k).fit(Xs, zs) for k in range(5)]
        else:
            mk = lambda mf, s: RandomForestRegressor(n_estimators=200, max_features=mf, random_state=s, n_jobs=1)
            p = _cv_pick(mk, [2, 4], Xs, zs, self.seed)
            self.models = [RandomForestRegressor(n_estimators=500, max_features=p, random_state=self.seed, n_jobs=1).fit(Xs, zs)]
        return self

    def predict(self, X):
        Xs = self.sx.f(X)
        if self.kind == "MLP":
            P = np.array([m.predict(Xs) for m in self.models])
        else:
            P = np.array([t.predict(Xs) for t in self.models[0].estimators_])
        return self.sz.b(P).mean(0)


def fit_predict(kind, X, z, Xt, seed):
    """Return log-predictions at Xt."""
    if kind in ("GPint", "GPnug"):
        return GP(X.shape[1], noise=(kind == "GPnug")).fit(X, z, seed=seed).predict(Xt)
    return Ens(kind, seed).fit(X, z).predict(Xt)


def acq_mipt(Xtr, Xc, frac=0.5):
    n = len(Xtr); d = cdist(Xc, Xtr); inter = d.min(1)
    proj = np.abs(Xc[:, None, :] - Xtr[None, :, :]).min(2).min(1)
    score = np.where(proj >= frac / n, inter, 0.0)
    if score.max() <= 0:
        score = inter
    return int(np.argmax(score))


def al_run(method, Xp, zp, Xt, seed, n0=40, n_max=200, checkpoints=(100, 200), noise=False, reopt=5):
    """Pool-based AL on log outputs. Returns dict n -> log-predictions at Xt, and the selected indices."""
    rng = np.random.default_rng(seed)
    idx = list(rng.choice(len(Xp), n0, replace=False))
    gp = GP(Xp.shape[1], noise=noise); bal, pend = 0.5, None; preds = {}
    for step in range(n_max - n0 + 1):
        n = len(idx)
        gp.fit(Xp[idx], zp[idx], optimize=(step % reopt == 0), seed=seed)
        if n in checkpoints:
            preds[n] = gp.predict(Xt)
        if n == n_max:
            break
        cand = np.setdiff1d(np.arange(len(Xp)), idx); Xc = Xp[cand]
        if method == "random":
            j = int(rng.integers(len(cand)))
        elif method == "mipt":
            j = acq_mipt(Xp[idx], Xc)
        else:
            m, s = gp.predict(Xc, return_std=True)
            near = cdist(Xc, Xp[idx]).argmin(1)
            if method == "eigf":
                j = int(np.argmax((m - gp.z[near]) ** 2 + s ** 2))
            elif method == "mepe":
                if pend is not None:
                    e2cv, zhat = pend
                    bal = 0.99 * min(0.5 * (gp.z[-1] - zhat) ** 2 / max(e2cv, 1e-300), 1.0)
                e2 = gp.loo()[near] ** 2
                j = int(np.argmax(bal * e2 + (1 - bal) * s ** 2)); pend = (e2[j], m[j])
            else:
                raise ValueError(method)
        idx.append(int(cand[j]))
    return preds, np.array(idx)
