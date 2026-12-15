"""All comparison figures (English labels); isotopic chains (same Z) are joined by lines."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.titlesize':18,'axes.labelsize':18,'legend.fontsize':18,'xtick.labelsize':16,'ytick.labelsize':16})
res, tab, emac, outdir = sys.argv[1:5]
T = {}
for l in open(tab):
    if l.startswith('#'): continue
    v = l.split(); T[(int(v[0]), int(v[1]))] = dict(Esp=float(v[11]), Emic=float(v[17]), Mfl=float(v[18]), Mfrdm=float(v[14]), Mexp=float(v[15]), sexp=float(v[16]))
S = {(int(l.split()[0]), int(l.split()[1])): float(l.split()[2]) for l in open(emac)}
R = []
for l in open(res):
    if l.startswith('#'): continue
    v = l.split(); k = (int(v[0]), int(v[1])); t = T[k]
    R.append((k[0], k[1], float(v[8]), float(v[10]), S[k], t['Esp'], t['Emic'], t['Mfl'], t['Mexp'], t['sexp'], float(v[7]) + float(v[9])))
d = np.array(R); Z, N = d[:,0].astype(int), d[:,1].astype(int); A = Z+N
Esp, Mth, Emsph, Esp_t, Emic_t, Mfl, Mexp, sexp = (d[:,i] for i in range(2,10))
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

oonz = (Z%2==1)&(N%2==1)&(Z==N)
magic = np.array([2,8,20,28,50,82,126]); isZ = np.isin(Z,magic); isN = np.isin(N,magic); dbl = isZ&isN; sgl = (isZ|isN)&~dbl
el = {8:'O',20:'Ca',28:'Ni',50:'Sn',82:'Pb'}
rms = lambda x: np.sqrt(np.mean(x**2))

def fig(e, ylab, title, fn, offs, legend_loc='upper right'):
    f, ax = plt.subplots(figsize=(12,8.5)); ax.axhline(0, color='gray', lw=0.8)
    first = True
    for z in np.unique(Z):
        m = (Z == z) & ~oonz
        if m.sum() == 0: continue
        o = np.argsort(A[m])
        ax.plot(A[m][o], e[m][o], '-', color='#1f6feb', lw=0.9, alpha=0.85, label='isotopic chains (same Z)' if first else None)
        first = False
    ax.scatter(A[sgl&~oonz], e[sgl&~oonz], s=12, facecolors='white', edgecolors='#1a7f37', linewidths=1.0, label='Z or N magic (8, 20, 28, 50, 82, 126)', zorder=3)
    ax.scatter(A[dbl], e[dbl], s=110, marker='*', c='#bf8700', edgecolors='k', linewidths=0.5, label='doubly magic', zorder=4)
    for i in np.where(dbl)[0]:
        ax.annotate(r'$^{%d}$%s' % (A[i], el.get(Z[i], '')), (A[i], e[i]), xytext=offs.get(int(A[i]), (0,-30)), textcoords='offset points',
                    ha='center', va='center', fontsize=16, color='#7d4e00', bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.85),
                    arrowprops=dict(arrowstyle='-', color='#7d4e00', lw=0.8), zorder=5)
    ax.scatter(A[oonz], e[oonz], s=22, marker='x', c='#d1242f', label='odd-odd N = Z', zorder=4)
    ax.set_xlabel('Mass number A'); ax.set_ylabel(ylab); ax.set_title(title, fontsize=18)
    ax.legend(fontsize=18, loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=2, markerscale=1.8, frameon=False); ax.grid(alpha=0.3); f.tight_layout(); f.savefig(outdir+'/'+fn, dpi=200); plt.close(f)

off1 = {16:(-5,40),40:(-25,-45),48:(5,45),56:(30,-40),100:(0,-35),132:(0,-35),208:(0,-35)}
m = ~oonz
e = Mth - Mfl
fig(e, r'$M_\mathrm{th}$(this code) $-$ $M_\mathrm{th}^\mathrm{FL}$(FRDM2012) [MeV]',
    'Comparison with FRLDM(2012) (%d nuclei, rms %.3f MeV, w/o odd-odd N=Z)' % (m.sum(), rms(e[m])), 'dM_vs_A.png', off1)
e = Mexp - Mth; mu, s = ml_error(e, sexp)
fig(e, r'$M_\mathrm{exp}$(AME2003) $-$ $M_\mathrm{th}$(this code) [MeV]',
    r'Comparison with experiment (%d nuclei, $\sigma_\mathrm{th}$ = %.3f MeV, $\mu_\mathrm{th}$ = %+.3f MeV)' % (len(A), s, mu), 'dMexp_vs_A.png',
    {16:(-15,-45),40:(-25,50),48:(30,-45),56:(35,40),100:(30,40),132:(0,-35),208:(0,-35)}, 'lower right')
e = Esp - Esp_t
fig(e, r'$E_\mathrm{s+p}$(this code) $-$ $E_\mathrm{s+p}$(FRDM2012) [MeV]',
    r'Shell + pairing correction $E_\mathrm{s+p}$ (%d nuclei, rms %.3f MeV, w/o odd-odd N=Z)' % (m.sum(), rms(e[m])), 'dEsp_vs_A.png', off1)
e = (Mth - Emsph) - Emic_t
fig(e, r'$E_\mathrm{mic}$(this code) $-$ $E_\mathrm{mic}^\mathrm{FL}$(FRDM2012) [MeV]',
    r'Microscopic energy $E_\mathrm{mic}$ (%d nuclei, rms %.3f MeV, w/o odd-odd N=Z)' % (m.sum(), rms(e[m])), 'dEmic_vs_A.png', off1)
e = Emsph - (Mfl - Emic_t)
fig(e, r'$E_\mathrm{mac}^\mathrm{sph}$(this code) $-$ $(M_\mathrm{th}^\mathrm{FL}-E_\mathrm{mic}^\mathrm{FL})$ [MeV]',
    r'Spherical macroscopic energy (%d nuclei, rms %.3f MeV, w/o odd-odd N=Z)' % (m.sum(), rms(e[m])), 'dEmacsph_vs_A.png', off1)
Emz = d[:,10]                            # E_mac(deformed) + E_zp of this code
e = Emz - (Mfl - Esp_t)                  # table: M_th^FL - E_s+p
fig(e, r'$(E_\mathrm{mac}+E_\mathrm{zp})$(this code) $-$ $(M_\mathrm{th}^\mathrm{FL}-E_\mathrm{s+p})$ [MeV]',
    r'Macroscopic + zero-point energy (%d nuclei, rms %.3f MeV, w/o odd-odd N=Z)' % (m.sum(), rms(e[m])), 'dEmaczp_vs_A.png', off1)
f, ax = plt.subplots(figsize=(8,5.5))
sc = ax.scatter(N, Z, c=Mth-Mfl, cmap='coolwarm', vmin=-1, vmax=1, s=10, marker='s')
f.colorbar(sc, label=r'$M_\mathrm{th}-M_\mathrm{th}^\mathrm{FL}$ [MeV]')
ax.set_xlabel('Neutron number N'); ax.set_ylabel('Proton number Z'); ax.set_title('Difference on the nuclear chart', fontsize=11); ax.grid(alpha=0.3)
f.tight_layout(); f.savefig(outdir+'/dM_chart.png', dpi=200)
