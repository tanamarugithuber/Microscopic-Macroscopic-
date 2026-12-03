"""Compare E_s+p and E_mic of this code with the FRDM2012 table (E_s+p, E_mic^FL)."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'IPAexGothic'
res, tab, emac, outdir = sys.argv[1:5]
T = {}
for l in open(tab):
    if l.startswith('#'): continue
    v = l.split(); T[(int(v[0]), int(v[1]))] = (float(v[11]), float(v[17]), float(v[18]))
S = {(int(l.split()[0]), int(l.split()[1])): float(l.split()[2]) for l in open(emac)}
rows = []
for l in open(res):
    if l.startswith('#'): continue
    v = l.split(); k = (int(v[0]), int(v[1]))
    if k not in S: continue
    Esp_t, Emic_t, Mfl = T[k]
    rows.append((k[0], k[1], float(v[8]), float(v[10]), S[k], Esp_t, Emic_t, Mfl))
d = np.array(rows); Z, N = d[:,0].astype(int), d[:,1].astype(int); A = Z+N
Esp, Mth, Emsph, Esp_t, Emic_t, Mfl = d[:,2], d[:,3], d[:,4], d[:,5], d[:,6], d[:,7]
Emic = Mth - Emsph                      # E_mic = M_th - E_mac(sphere), same definition as the table
oonz = (Z%2==1)&(N%2==1)&(Z==N)
magic = np.array([2,8,20,28,50,82,126]); isZ = np.isin(Z,magic); isN = np.isin(N,magic); dbl = isZ&isN; sgl = (isZ|isN)&~dbl
rms = lambda x: np.sqrt(np.mean(x**2))
out = open(outdir+'/micro_stats.txt', 'w')
out.write('# E_mic = M_th - E_mac(sphere); table: E_s+p (FRDM2012 col. E_s+p), E_mic^FL, M_mac^FL(sphere) = M_th^FL - E_mic^FL  [MeV]\n')
out.write('量\t区分\t核数\t平均\trms\n')
qs = [('E_s+p', Esp-Esp_t, r'$E_\mathrm{s+p}$(本コード) $-$ $E_\mathrm{s+p}$(FRDM2012) [MeV]', 'dEsp_vs_A.png'),
      ('E_mic', Emic-Emic_t, r'$E_\mathrm{mic}$(本コード) $-$ $E_\mathrm{mic}^\mathrm{FL}$(FRDM2012) [MeV]', 'dEmic_vs_A.png'),
      ('E_mac(球形)', Emsph-(Mfl-Emic_t), r'$E_\mathrm{mac}^\mathrm{sph}$(本コード) $-$ $(M_\mathrm{th}^\mathrm{FL}-E_\mathrm{mic}^\mathrm{FL})$ [MeV]', 'dEmacsph_vs_A.png')]
for name, e, ylab, fn in qs:
    for gname, g in [('全体', np.ones_like(oonz)), ('奇奇 N=Z を除く', ~oonz), ('A < 60', (A<60)&~oonz), ('A ≥ 60', A>=60)]:
        out.write('%s\t%s\t%d\t%+.3f\t%.3f\n' % (name, gname, g.sum(), e[g].mean(), rms(e[g])))
    fig, ax = plt.subplots(figsize=(8,4.5)); ax.axhline(0, color='gray', lw=0.8)
    m = ~oonz
    ax.scatter(A[m&~sgl&~dbl], e[m&~sgl&~dbl], s=10, c='#1f6feb', label='計算した核')
    ax.scatter(A[m&sgl], e[m&sgl], s=20, facecolors='white', edgecolors='#1a7f37', linewidths=1.2, label='魔法数 (Z または N = 8, 20, 28, 50, 82, 126)', zorder=3)
    ax.scatter(A[m&dbl], e[m&dbl], s=110, marker='*', c='#bf8700', edgecolors='k', linewidths=0.5, label='二重魔法核', zorder=4)
    ax.scatter(A[oonz], e[oonz], s=22, marker='x', c='#d1242f', label='奇奇 N = Z 核')
    ax.set_xlabel('質量数 A'); ax.set_ylabel(ylab, fontsize=9)
    ax.set_title('%s の比較（%d 核, rms %.3f MeV, 奇奇 N=Z 除く）' % (name, m.sum(), rms(e[m])), fontsize=11)
    ax.legend(fontsize=8, loc='best'); ax.grid(alpha=0.3); fig.tight_layout(); fig.savefig(outdir+'/'+fn, dpi=200); plt.close(fig)
out.close(); print(open(outdir+'/micro_stats.txt').read())
