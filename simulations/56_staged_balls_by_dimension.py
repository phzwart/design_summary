"""Saving of a staged search on nested balls in two to six dimensions, at the same volumes in every dimension.

Balls S_1, S_2, S_3 in the periodic unit cube with volumes that fall by 8, each at a uniform position inside the ball
before it. The design is a scrambled Sobol sequence, levels of 2^7, 2^10 and 2^13 sites, so that each level puts 3 sites
on average in the ball it has to find (a hit rate near 0.95) and 24 in the ball it refines. All of D_0 is measured; at
level l the sites within c s_l of a hit in S_l are measured, repeated until no new hit appears, s_l = N_l^(-1/d).

By volume alone the staged search costs 128 + 24 + 24 = 176 sites in any dimension (the sites of a level inside its ball).
The rim adds the sites within reach of the hits. A site at x is measured if a hit lies within c s_l, and the mean number
of such hits is the site density times the volume of the overlap of two balls, B(x, c s_l) and S_l. With independent
sites a stage then costs
    (7/8) N_l int [1 - exp(-N_l |B(x, c s_l) n S_l|)] dx ,
7/8 being the share of the level not measured before. As an upper bound, hits that fill the ball give the volume of the
dilated ball, m [1 + c (v_d / m)^(1/d)]^d sites with m = 24 inside and v_d the volume of the unit ball.

The single design that finds S_3 equally often is read from the same sequences: the share of scans in which one of the
first n points lies in S_3. The saving is that number over the sites of the staged search, with a 95 % interval from
1000 bootstrap samples of the scans; saving_by_volume_alone divides the same number by 176.

Writes staged_balls_by_dimension.csv in the current directory.
"""
import sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.special import gamma, betainc
from scipy.stats import qmc

SEED = 20261224
SCANS, M, RADII = 2000, (7, 10, 13), (0.75, 1.0, 1.25, 1.5, 2.0)
N = [2**m for m in M]; VOL = [3/128, 3/1024, 3/8192]
vd = lambda d: np.pi**(d/2)/gamma(d/2 + 1)


def cap(d, r, h):
    """Volume of the part of a ball of radius r beyond a plane at signed distance h from its centre."""
    h = np.clip(h/r, -1, 1); v = 0.5*betainc((d + 1)/2, 0.5, 1 - h*h); return vd(d)*r**d*np.where(h >= 0, v, 1 - v)


def stage_sites(d, c, l):
    s = N[l]**(-1/d); r, R = c*s, (VOL[l-1]/vd(d))**(1/d); x = np.linspace(0, R + r, 4001)[1:]
    a = (x*x + R*R - r*r)/(2*x); o = np.where(x <= abs(R - r), vd(d)*min(r, R)**d, cap(d, R, a) + cap(d, r, x - a))
    return 7/8*N[l]*np.trapezoid((1 - np.exp(-N[l]*o))*d*vd(d)*x**(d - 1), x)


def block(a):
    d, seed = a; rng = np.random.default_rng([SEED, d, seed]); out = []; R = [(v/vd(d))**(1/d) for v in VOL]
    wrap = lambda u: u - np.round(u)
    for _ in range(SCANS//20):
        x = qmc.Sobol(d, scramble=True, seed=rng).random_base2(M[-1]); c = rng.random(d); depth = np.zeros(len(x), int)
        for k in range(3):
            if k: u = rng.normal(size=d); c = c + (R[k-1] - R[k])*rng.random()**(1/d)*u/np.linalg.norm(u)
            depth[(wrap(x - c)**2).sum(1) <= R[k]**2] = k + 1
        E = []
        for l in (1, 2):
            h = np.flatnonzero(depth[:N[l]] >= l); s = N[l]**(-1/d)
            e = cKDTree(x[h], boxsize=1.0).sparse_distance_matrix(cKDTree(x[:N[l]], boxsize=1.0), min(max(RADII)*s, 0.499), output_type='ndarray') if len(h) else None
            E.append((h[e['i']], e['j'], e['v']/s) if len(h) else (np.zeros(0, int), np.zeros(0, int), np.zeros(0)))
        first = np.argmax(depth == 3) + 1 if (depth == 3).any() else np.inf
        for c_ in RADII:
            meas = np.zeros(len(x), bool); meas[:N[0]] = True; cost = []
            for l in (1, 2):
                I, J, v = E[l-1]; w = v <= c_; I, J = I[w], J[w]; hit = depth[:N[l]] >= l; seed_ = np.flatnonzero(meas[:N[l]] & hit); b = meas.sum()
                if len(seed_):
                    k = hit[J]; lab = connected_components(coo_matrix((np.ones(k.sum(), bool), (I[k], J[k])), shape=(N[l], N[l])), directed=False)[1]
                    on = np.zeros(N[l], bool); on[lab[seed_]] = True; meas[J[on[lab[I]]]] = True
                cost.append(meas.sum() - b)
            out.append((d, c_, meas.sum(), cost[0], cost[1], (depth[meas] == 3).any(), first))
    return out


if __name__ == '__main__':
    t0 = time.time()
    with Pool(2) as pool: r = pool.map(block, [(d, s) for d in range(2, 7) for s in range(20)], 1)
    D = pd.DataFrame([a for b in r for a in b], columns=['d', 'c', 'sites', 'stage_1', 'stage_2', 'found', 'first'])
    D['full_design_finds'] = np.isfinite(D['first']); T = D.drop(columns='first').groupby(['d', 'c']).mean().reset_index(); m = 24
    T['predicted_sites'] = [128 + stage_sites(int(d), c, 1) + stage_sites(int(d), c, 2) for d, c in zip(T.d, T.c)]
    T['dilated_ball_bound'] = 128 + 2*m*(1 + T.c*(vd(T.d)/m)**(1/T.d))**T.d
    T['single_same_rate'] = [np.quantile(D['first'][(D.d == d) & (D.c == c)], f, method='inverted_cdf') for d, c, f in zip(T.d, T.c, T.found)]
    T['saving'] = T.single_same_rate/T.sites; T['saving_by_volume_alone'] = T.single_same_rate/176
    rng = np.random.default_rng(SEED); lo, hi = [], []; T['sites_se'] = D.groupby(['d', 'c']).sites.sem().values
    for d, c in zip(T.d, T.c):
        g = D[(D.d == d) & (D.c == c)]; a, b, w = g.sites.values.astype(float), g.found.values, g['first'].values; r = []
        for _ in range(1000):
            k = rng.integers(len(a), size=len(a)); r.append(np.sort(w[k])[max(int(np.ceil(b[k].mean()*len(a) - 1e-9)) - 1, 0)]/a[k].mean())
        q = np.quantile(r, (.025, .975)); lo.append(q[0]); hi.append(q[1])
    T['saving_low'], T['saving_high'] = lo, hi
    T.to_csv('staged_balls_by_dimension.csv', index=False, float_format='%.5g')
    pd.set_option('display.width', 220); print(f'{SCANS} scans per dimension'); print(T.round(3).to_string(index=False)); print(round(time.time() - t0), 's')
