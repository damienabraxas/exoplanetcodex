#!/usr/bin/env python3
"""RYA-717: match P I lines to Nahar & Shafique 2025 BPRM E1 transitions (NORAD p1.f.e1.txt).

Usage: rya717_p_nahar_match.py <NORAD p1.f.e1.txt> <vald_P_lines.csv>
vald csv rows: wavelength_air_A, ep_eV, log_gf, central_depth, loggf_source (no header).
Each row is matched to the NORAD transition nearest in air wavelength and lower-level energy;
NORAD replaces calculated energies by observed ones where known. log gf = log10(g_lower*|f|),
g_lower from the symmetry block header. Output: CSV on stdout.
"""
import csv, math, sys, re
src, vald = sys.argv[1], sys.argv[2]
RY=13.605693; IP=10.486686  # P I ionization energy, eV (NIST)
lines=open(src).read().splitlines()
start=[i for i,l in enumerate(lines) if 'Z, Number of electrons' in l][0]
tr=[]
gi=gfs=None
for l in lines[start+1:]:
    if ': gi Pi gf Pf' in l:
        q=l.split(); gi,gfs=int(q[0]),int(q[2]); continue
    p=l.split()
    if len(p)==8 and p[0].isdigit():
        wl,Ei,Ej,f,S,A=map(float,p[2:8])
        tr.append((wl,Ei,Ej,f,gi if f<0 else gfs))
def vac2air(w):
    s2=(1e4/w)**2; return w/(1+0.0000834254+0.02406147/(130-s2)+0.00015998/(38.9-s2))
rows=[]
for wl,Ei,Ej,f,g in tr:
    if wl>=1e6: continue
    lo,hi=(Ei,Ej) if f<0 else (Ej,Ei)
    ep=IP+lo*RY
    # gf: |f| is f_L for the lower level; need g_lower: not in row, use S: gf = 303.75*S/wl(A)
    rows.append((vac2air(wl),ep,math.log10(g*abs(f))))
print('parsed transitions',len(tr),file=sys.stderr)
out=csv.writer(sys.stdout)
out.writerow(['wavelength_air_A','ep_eV','vald_loggf','vald_src','depth','norad_wl_air','norad_ep','dlambda_A','dEP','norad_loggf','dloggf'])
for v in csv.reader(open(vald)):
    w,ep,lg,dep,s=float(v[0]),float(v[1]),float(v[2]),float(v[3]),v[4]
    best=min(rows,key=lambda r:abs(r[0]-w)/w*1e4+abs(r[1]-ep)*10)
    out.writerow([w,ep,lg,s,dep,round(best[0],3),round(best[1],4),round(best[0]-w,3),round(best[1]-ep,4),round(best[2],3),round(best[2]-lg,3)])
