import sys, math
res, tab, out = sys.argv[1], sys.argv[2], sys.argv[3]
el="n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og".split()
emic={}
for l in open(tab):
    if l.startswith('#'): continue
    v=l.split(); emic[(int(v[0]),int(v[1]))]=float(v[17])
rows=[]
for l in open(res):
    if l.startswith('#'): continue
    v=l.split(); rows.append(v)
rows.sort(key=lambda v:(int(v[0]),int(v[1])))
cols=['Z','N','A','nucleus','eps2','eps3','eps4','eps6','E_mac','E_sp','E_mic_FL(tab)','E_zp','M_th(code)','M_th_FL(tab)','dM=code-FL','M_th_FRDM(tab)','M_exp(AME2003)','flags']
with open(out+'.dat','w') as f, open(out+'.csv','w') as g:
    f.write('# Comparison of this code (FRLDM + Strutinsky + LN + ZPE) with FRDM2012 Table 1 (Moller et al., ADNDT 109-110 (2016) 1)\n')
    f.write('# shapes (eps2,eps3,eps4,eps6) taken from the table, gamma = 0; energies in MeV; nan = not measured\n')
    f.write('# E_sp = E_shell + E_pair (code); E_mic_FL(tab) = the table FRLDM microscopic energy (M_th_FL minus spherical macroscopic energy, includes deformation and E_zp)\n')
    f.write('# flags: C_gamma<=0 / C_eps2<=0 = negative stiffness in ZPE fit, LN->BCS = no Lipkin-Nogami solution\n')
    f.write('#'+' '.join('%s'%c for c in cols)+'\n')
    g.write(','.join(cols)+'\n')
    for v in rows:
        Z,N,A=int(v[0]),int(v[1]),int(v[2]); nm='%d%s'%(A,el[Z])
        vals=[Z,N,A,nm]+[float(x) for x in v[3:7]]+[float(v[7]),float(v[8]),emic.get((Z,N),math.nan),float(v[9]),float(v[10]),float(v[11]),float(v[10])-float(v[11]),float(v[12]),float(v[13]),v[16]]
        f.write('%4d %4d %4d %-7s %6.2f %6.2f %6.2f %6.2f %10.3f %8.3f %8.2f %7.3f %10.3f %9.2f %7.3f %9.2f %9.2f %s\n'%tuple(vals))
        g.write(','.join(str(x) if not isinstance(x,float) else ('%.4f'%x if not math.isnan(x) else '') for x in vals)+'\n')
print(len(rows))
