import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family']='IPAexGothic'
src, outdir = sys.argv[1], sys.argv[2]
d=[]; 
for l in open(src):
    if l.startswith('#'): continue
    v=l.split(); d.append(dict(Z=int(v[0]),N=int(v[1]),A=int(v[2]),M=float(v[10]),FL=float(v[11]),FRDM=float(v[12]),exp=float(v[13]),flags=v[16]))
Z=np.array([r['Z'] for r in d]); N=np.array([r['N'] for r in d]); A=Z+N
dM=np.array([r['M']-r['FL'] for r in d]); ok=np.isfinite(dM)
oonz=(Z%2==1)&(N%2==1)&(Z==N)
rms=lambda x: np.sqrt(np.mean(x**2))
rows=[]
def stat(name,m):
    m=m&ok; x=dM[m]
    if m.sum()==0: return
    rows.append((name,m.sum(),x.mean(),rms(x),np.abs(x).max()))
stat('全体',np.ones_like(ok)); stat('全体（奇奇 N=Z を除く）',~oonz)
stat('A < 60',(A<60)&~oonz); stat('60 ≤ A < 150',(A>=60)&(A<150)); stat('A ≥ 150',A>=150)
stat('奇奇 N=Z',oonz)
with open(outdir+'/stats.txt','w') as f:
    f.write('区分\t核数\t平均 (MeV)\trms (MeV)\t最大|差| (MeV)\n')
    for r in rows: f.write('%s\t%d\t%+.3f\t%.3f\t%.3f\n'%r)
print(open(outdir+'/stats.txt').read())
fig,ax=plt.subplots(figsize=(8,4.5))
ax.axhline(0,color='gray',lw=0.8)
m=ok&~oonz
ax.scatter(A[m],dM[m],s=14,c='#1f6feb',label='計算した核')
ax.scatter(A[ok&oonz],dM[ok&oonz],s=22,marker='x',c='#d1242f',label='奇奇 N = Z 核')
ax.set_xlabel('質量数 A'); ax.set_ylabel(r'$M_\mathrm{th}$(本コード) $-$ $M_\mathrm{th}^\mathrm{FL}$(FRDM2012) [MeV]')
ax.set_title('FRDM2012 の基底状態の形での比較（%d 核, rms %.2f MeV, 奇奇 N=Z 除く）'%(m.sum(),rms(dM[m])),fontsize=11)
ax.legend(); ax.grid(alpha=0.3); fig.tight_layout(); fig.savefig(outdir+'/dM_vs_A.png',dpi=200)
fig,ax=plt.subplots(figsize=(8,5.5))
sc=ax.scatter(N[ok],Z[ok],c=dM[ok],cmap='coolwarm',vmin=-1,vmax=1,s=18,marker='s')
fig.colorbar(sc,label=r'$M_\mathrm{th}-M_\mathrm{th}^\mathrm{FL}$ [MeV]')
ax.set_xlabel('中性子数 N'); ax.set_ylabel('陽子数 Z'); ax.set_title('核図表上の差',fontsize=11); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(outdir+'/dM_chart.png',dpi=200)
bad=[r for r in d if r['flags']!='-']
print('flagged:',[(r['Z'],r['N'],r['flags']) for r in bad])
worst=sorted([r for r in d if np.isfinite(r['M']-r['FL'])],key=lambda r:-abs(r['M']-r['FL']))[:10]
print('worst:',[(r['Z'],r['N'],round(r['M']-r['FL'],2)) for r in worst])
