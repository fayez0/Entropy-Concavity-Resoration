import numpy as np
import matplotlib.pyplot as plt
from scipy.special import gamma, roots_hermitenorm

OUT='/mnt/data/enhanced_notes/figures'

def gg_curvature(p):
    a=(gamma(3/p)/gamma(1/p))**(p/2)
    def mom(r): return a**(-r/p)*gamma((r+1)/p)/gamma(1/p)
    evpp2=(a*p*(p-1))**2*mom(2*p-4)
    evp4=(a*p)**4*mom(4*p-4)
    evpp=a*p*(p-1)*mom(p-2)
    A=evpp2-2*evpp+1
    B=evpp2-evp4/3
    k4=mom(4)-3
    return -0.5*A-k4*B/12

# Fig 1
ps=np.linspace(1.505,4.5,700)
ys=np.array([gg_curvature(float(p)) for p in ps])
fig,ax=plt.subplots(figsize=(6.4,4.0))
ax.plot(ps,ys,lw=1.8)
ax.axhline(0,lw=0.8)
ax.axvline(2,ls='--',lw=1.0)
ax.set_xlim(1.5,4.5)
ax.set_ylim(max(-20,np.nanmin(ys)),0.6)
ax.set_xlabel(r'$p$')
ax.set_ylabel(r"$F_p''(0^+)$")
ax.set_title('Generalized-Gaussian endpoint curvature')
ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig(f'{OUT}/generalized_gaussian_curvature.pdf'); plt.close(fig)

# Fig 2
Aplus=(29+4*np.sqrt(7))/729
Aminus=((1+np.sqrt(210))/209)**2
fig,ax=plt.subplots(figsize=(6.4,2.4))
ax.axvspan(0,Aminus,alpha=.25,label=r'$\kappa_4<0,\ B>0$ residual region')
ax.axvspan(0,Aplus,alpha=.15,label=r'$\kappa_4>0,\ B<0$ residual region')
ax.axvline(Aminus,ls='--',lw=1.0)
ax.axvline(Aplus,ls='--',lw=1.0)
ax.set_xlim(0,0.06); ax.set_ylim(0,1); ax.set_yticks([])
ax.set_xlabel(r'$A=\mathbb{E}[(\rho\prime+1)^2]$')
ax.set_title('Outer-region exclusion thresholds')
ax.legend(loc='upper right',fontsize=8)
fig.tight_layout(); fig.savefig(f'{OUT}/outer_region_thresholds.pdf'); plt.close(fig)

# Fig 3
eta=np.linspace(0,0.35,500)
poly=2*eta**3-2*eta**2-5*eta+1
eta_star=0.1884695274
fig,ax=plt.subplots(figsize=(6.4,4.0))
ax.plot(eta,poly,lw=1.8)
ax.axhline(0,lw=0.8)
ax.axvline(eta_star,ls='--',lw=1.0)
ax.set_xlabel(r'$\eta$'); ax.set_ylabel(r'$2\eta^3-2\eta^2-5\eta+1$')
ax.set_title(r'Nonlinear Gaussian-neighborhood threshold, $\eta_*=0.1884695274$')
ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig(f'{OUT}/gaussian_neighborhood_threshold.pdf'); plt.close(fig)

# Fig 4: Gauss-Hermite quadrature for exact H4 curvature
# roots_hermitenorm integrates exp(-x^2/2): E_phi[f]=1/sqrt(2pi)*sum w f(x)
x,w=roots_hermitenorm(180)
w=w/np.sqrt(2*np.pi)
H4=x**4-6*x**2+3
H8=x**8-28*x**6+210*x**4-420*x**2+105

def h4_Fpp(t,a,q):
    e=a*q*q; z=t*(1-t); r=1-2*t; S=1-2*z
    ww=e*S*H4+e*e*z*z*H8
    wt=-2*e*r*H4+2*e*e*z*r*H8
    wtt=4*e*H4+2*e*e*(1-6*z)*H8
    return -np.sum(w*(wtt*np.log1p(ww)+wt*wt/(1+ww)))

ts=np.linspace(0,0.5,240)
fig,ax=plt.subplots(figsize=(6.4,4.0))
for q,label in [(0.5,r'$q=1/2$'),(4/7,r'$q=4/7$'),(5/8,r'$q=5/8$')]:
    vals=[h4_Fpp(t,0.01,q) for t in ts]
    ax.plot(ts,vals,label=label,lw=1.6)
ax.axhline(0,lw=.8)
ax.set_xlabel(r'$t$'); ax.set_ylabel(r"$F_{a,q}''(t)$")
ax.set_title(r'Fourth-Hermite family, $a=10^{-2}$')
ax.legend(); ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig(f'{OUT}/h4_curvature.pdf'); plt.close(fig)

print('generated')
