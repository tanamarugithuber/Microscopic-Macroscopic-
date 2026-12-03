"""Model error sigma_th and mean mu_th by the FRDM2012 maximum-likelihood method (Moller et al. 2016, Eqs. 9-13)."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family']='IPAexGothic'

def ml_error(e, s_exp, mu_free=True, it=200):
    """e = M_exp - M_th, s_exp = sigma_exp. Returns (mu_th, sigma_th)."""
    mu, s2 = (e.mean() if mu_free else 0.0), e.var() + 0.01
    for _ in range(it):
        w = 1.0/(s_exp**2 + s2)
        if mu_free: mu = np.sum(w*e)/np.sum(w)                      # Eq. (10), k_mu = 1
        w2 = w**2
        s2n = np.sum(w2*((e-mu)**2 - s_exp**2))/np.sum(w2)           # Eq. (9),  k_sigma = 2
        s2n = max(s2n, 0.0)
        if abs(s2n-s2) < 1e-12: s2 = s2n; break
        s2 = s2n
    return mu, np.sqrt(s2)

res, tab, outdir = sys.argv[1:4]
sexp = {}
for l in open(tab):
    if l.startswith('#'): continue
    v = l.split(); sexp[(int(v[0]), int(v[1]))] = float(v[16])
d = []
for l in open(res):
    if l.startswith('#'): continue
    v = l.split()
    if v[13] == 'nan': continue
    Z, N = int(v[0]), int(v[1])
    d.append((Z, N, float(v[10]), float(v[11]), float(v[12]), float(v[13]), sexp[(Z, N)]))
d = np.array(d); Z, N = d[:,0].astype(int), d[:,1].astype(int); A = Z+N
Mc, Mfl, Mfrdm, Mexp, se = d[:,2], d[:,3], d[:,4], d[:,5], d[:,6]
oonz = (Z%2==1)&(N%2==1)&(Z==N)
models = [('本コード (FRLDM)', Mexp-Mc), ('FRDM2012 表の FRLDM (M_th^FL)', Mexp-Mfl), ('FRDM2012 表の FRDM (M_th)', Mexp-Mfrdm)]
groups = [('全体', np.ones_like(oonz)), ('全体（奇奇 N=Z を除く）', ~oonz), ('A < 60', A<60), ('A ≥ 60', A>=60), ('A ≥ 150', A>=150)]
with open(outdir+'/sigma_th.txt','w') as f:
    f.write('# FRDM2012 maximum-likelihood model error (Eqs. 9-10): mu_th, sigma_th, sigma_th;mu=0, rms  [MeV], e = M_exp - M_th\n')
    f.write('区分\t核数\tモデル\tmu_th\tsigma_th\tsigma_th(mu=0)\trms\n')
    for gname, g in groups:
        for mname, e in models:
            mu, s = ml_error(e[g], se[g]); _, s0 = ml_error(e[g], se[g], mu_free=False)
            f.write('%s\t%d\t%s\t%+.3f\t%.3f\t%.3f\t%.3f\n' % (gname, g.sum(), mname, mu, s, s0, np.sqrt(np.mean(e[g]**2))))
print(open(outdir+'/sigma_th.txt').read())

e = Mexp-Mc; mu, s = ml_error(e, se)
magic = np.array([2,8,20,28,50,82,126]); isZ = np.isin(Z,magic); isN = np.isin(N,magic); dbl = isZ&isN; sgl = (isZ|isN)&~dbl
fig, ax = plt.subplots(figsize=(8,4.5)); ax.axhline(0,color='gray',lw=0.8)
m = ~oonz
ax.scatter(A[m&~sgl&~dbl], e[m&~sgl&~dbl], s=14, c='#1f6feb', label='計算した核')
ax.scatter(A[m&sgl], e[m&sgl], s=26, facecolors='white', edgecolors='#1a7f37', linewidths=1.4, label='魔法数 (Z または N = 8, 20, 28, 50, 82, 126)', zorder=3)
ax.scatter(A[m&dbl], e[m&dbl], s=110, marker='*', c='#bf8700', edgecolors='k', linewidths=0.5, label='二重魔法核', zorder=4)
el = {8:'O',20:'Ca',28:'Ni',50:'Sn',82:'Pb'}
for i in np.where(m&dbl)[0]:
    off = {16:(-15,-45),40:(-25,50),48:(30,-45),56:(35,40),100:(30,40),132:(0,-35),208:(0,-35)}.get(int(A[i]),(0,-30))
    ax.annotate(r'$^{%d}$%s'%(A[i],el.get(Z[i],'')),(A[i],e[i]),xytext=off,textcoords='offset points',ha='center',va='center',fontsize=10,color='#7d4e00',
                bbox=dict(boxstyle='round,pad=0.15',fc='white',ec='none',alpha=0.85),arrowprops=dict(arrowstyle='-',color='#7d4e00',lw=0.8),zorder=5)
ax.scatter(A[oonz], e[oonz], s=22, marker='x', c='#d1242f', label='奇奇 N = Z 核')
ax.set_xlabel('質量数 A'); ax.set_ylabel(r'$M_\mathrm{exp}$(AME2003) $-$ $M_\mathrm{th}$(本コード) [MeV]')
ax.set_title(r'実験値との比較（%d 核, $\sigma_\mathrm{th}$ = %.3f MeV, $\mu_\mathrm{th}$ = %+.3f MeV）'%(len(A),s,mu),fontsize=11)
ax.legend(fontsize=9,loc='lower right'); ax.grid(alpha=0.3); fig.tight_layout(); fig.savefig(outdir+'/dMexp_vs_A.png',dpi=200)
