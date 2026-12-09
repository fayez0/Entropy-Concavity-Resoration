from pathlib import Path
import sys, math
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / 'figures'
FIG.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / 'src'))
from entropy_concavity import generalized_gaussian_endpoint, h4_curvature, local_gaussian_threshold, local_gaussian_polynomial, outer_thresholds

# 1. Generalized-Gaussian endpoint curvature
ps = np.linspace(1.505, 4.5, 320)
curv = np.array([generalized_gaussian_endpoint(float(p))['Fpp_endpoint'] for p in ps])
fig, ax = plt.subplots(figsize=(7.0,4.5))
ax.plot(ps, curv)
ax.axhline(0, lw=1)
ax.axvline(2, ls='--', lw=1)
ax.set_xlabel(r'$p$')
ax.set_ylabel(r'$F\prime\prime(0^+)$')
ax.set_title('Generalized-Gaussian endpoint curvature')
ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig(FIG/'generalized_gaussian_endpoint.pdf'); fig.savefig(FIG/'generalized_gaussian_endpoint.png',dpi=180); plt.close(fig)

# 2. Outer-region thresholds
Aplus,Aminus = outer_thresholds()
fig, ax = plt.subplots(figsize=(7.0,4.5))
ax.axvspan(0,Aplus,alpha=.18,label=r'$\kappa_4>0,\ B<0$ residual region')
ax.axvspan(0,Aminus,alpha=.18,label=r'$\kappa_4<0,\ B>0$ residual region')
ax.axvline(Aplus,ls='--',lw=1); ax.axvline(Aminus,ls=':',lw=1.2)
ax.set_xlim(0,0.06); ax.set_ylim(0,1); ax.set_yticks([])
ax.set_xlabel(r'$A=\mathbb{E}[(\rho\prime+1)^2]$')
ax.set_title('Outer-region exclusion thresholds')
ax.legend(loc='upper right',fontsize=9)
fig.tight_layout(); fig.savefig(FIG/'outer_region.pdf'); fig.savefig(FIG/'outer_region.png',dpi=180); plt.close(fig)

# 3. Local Gaussian polynomial
eta=local_gaussian_threshold(); x=np.linspace(0,.35,500); y=local_gaussian_polynomial(x)
fig, ax = plt.subplots(figsize=(7.0,4.5))
ax.plot(x,y); ax.axhline(0,lw=1); ax.axvline(eta,ls='--',lw=1)
ax.set_xlabel(r'$\eta$'); ax.set_ylabel(r'$2\eta^3-2\eta^2-5\eta+1$')
ax.set_title(r'Nonlinear Gaussian-neighborhood threshold, $\eta_*=%.10f$'%eta)
ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig(FIG/'local_gaussian_threshold.pdf'); fig.savefig(FIG/'local_gaussian_threshold.png',dpi=180); plt.close(fig)

# 4. H4 curvature at three q values
fig, ax = plt.subplots(figsize=(7.0,4.5)); ts=np.linspace(0,.5,121)
for q,label in [(0.5,r'$q=1/2$'),(4/7,r'$q=4/7$'),(5/8,r'$q=5/8$')]:
    vals=np.array([h4_curvature(.01,q,float(t),nodes=220) for t in ts])
    ax.plot(ts, vals, label=label)
ax.axhline(0,lw=1); ax.set_xlabel(r'$t$'); ax.set_ylabel(r'$F_{a,q}\prime\prime(t)$')
ax.set_title(r'Fourth-Hermite family, $a=10^{-2}$'); ax.legend(); ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig(FIG/'h4_curvature.pdf'); fig.savefig(FIG/'h4_curvature.png',dpi=180); plt.close(fig)

print('wrote figures to',FIG)

# 5. Thermal damping of the leading symmetric Hermite mode
x = np.linspace(-3.2, 3.2, 700)
He4 = x**4 - 6*x**2 + 3
fig, ax = plt.subplots(figsize=(7.0,4.5))
a = 0.01
for q,label in [(1.0,r'$q=1$'),(5/8,r'$q=5/8$'),(4/7,r'$q=4/7$'),(0.5,r'$q=1/2$'),(0.25,r'$q=1/4$')]:
    ax.plot(x, 1 + a*q*q*He4, label=label)
ax.axhline(1, lw=1)
ax.set_xlabel(r'$x$')
ax.set_ylabel(r'$p_{a,q}(x)/\varphi(x)$')
ax.set_title(r'OU damping of the leading symmetric $H_4$ mode')
ax.legend(ncol=2, fontsize=9)
ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig(FIG/'thermalization_h4_profiles.pdf'); fig.savefig(FIG/'thermalization_h4_profiles.png',dpi=180); plt.close(fig)
