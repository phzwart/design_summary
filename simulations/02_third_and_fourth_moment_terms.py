"""Third- and fourth-moment corrections between 0.577 r_P and r_P. Reads .cache/hardcore_out.pkl written by script 01.

Run from the folder that should receive the output tables.
"""
import numpy as np, pandas as pd, pickle, os
out = pickle.load(open(os.environ.get('CS_WORKDIR', '.') + '/.cache/hardcore_out.pkl', 'rb'))
RAD = np.round(np.concatenate([np.arange(0.10, 1.1001, 0.05), [0.525, 0.575]]), 3); RAD.sort()
FS = [0.04, 0.1, 0.2, 0.5, 1.0]; rows = []
for d in (1, 2, 3):
    o = out[d]; ks = np.arange(o['hist'].shape[1])
    for i, r in enumerate(RAD):
        if not (0.577 < r <= 1.0): continue
        h = o['hist'][i]; mu, b2 = o['mu'][i], o['b2'][i]
        b3 = (h*ks*(ks-1)*(ks-2)/6).sum(); b4 = (h*ks*(ks-1)*(ks-2)*(ks-3)/24).sum()   # from simulated K
        m2, m3 = 2*b2, 6*b3; c2 = m2 - mu**2; c3 = m3 - 3*m2*mu + 2*mu**3
        p = -c2/mu; n = mu/p
        for q in FS:
            t = 1 - (h*(1-q)**ks).sum()
            rows.append(dict(d=d, r=r, q=q, truth=t, b3=b3,
                binom=1-(1-q*p)**n, series3=q*mu-q*q*b2+q**3*b3, series4=q*mu-q*q*b2+q**3*b3-q**4*b4,
                cum3=1-np.exp(-q*mu+q*q*c2/2-q**3*c3/6),
                binom3=1-(1-q*p)**n*np.exp(-q**3*(c3-2*n*p**3)/6)))
R = pd.DataFrame(rows); cols = ['binom', 'cum3', 'binom3', 'series3', 'series4']
E = R.assign(**{c: (R[c]-R.truth).abs() for c in cols})
print("max abs error, 0.6 <= r/D <= 1.0, all q"); print(E.groupby('d')[cols].max().round(4).to_string())
print("q = 1 only, by radius (d=2)"); print(E[(E.d==2)&(E.q==1)][['r','truth']+cols].round(4).to_string(index=False))
print("q = 1 only, by radius (d=3)"); print(E[(E.d==3)&(E.q==1)][['r','truth']+cols].round(4).to_string(index=False))
print("q <= 0.5"); print(E[E.q<=0.5].groupby('d')[cols].max().round(5).to_string())
print("miss probability 1-P_find at q=1, relative error of binom vs binom3 (d=2):")
s = R[(R.d==2)&(R.q==1)]; print(pd.DataFrame(dict(r=s.r, miss=1-s.truth, binom=(1-s.binom), binom3=(1-s.binom3))).round(5).to_string(index=False))
