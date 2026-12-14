"""Second calculation for QC. Run after frozen Study 2. No individual outputs."""
from pathlib import Path
from hashlib import sha256
import sys, re, json, math
from statistics import NormalDist
import numpy as np
import pandas as pd
base=Path(sys.argv[1])
r2=json.loads((base/'run/study2.json').read_text())
r1=json.loads((base/'run/study1.json').read_text())
log=r2['log']
assert __debug__ and log['study1_sha256']==sha256((base/'run/study1.json').read_bytes()).hexdigest()
assert log['input_manifest_sha256']==sha256((base/'inputs.json').read_bytes()).hexdigest()
assert r1['flow']==r2['flow'] and r2['primary']['reconciled_with_study1']
a="SEQN MXPAXTMR PHPFAST MXPSESSR AMPSI CEPSI SGPSI CRP LMPPCNT MVPSI RWP APPSI WCPSI".split()
b="SEQN MXPRDAYS PHRFAST MXRSESSR AMRSI CERSI SGRSI CRR LMRPCNT MVRSI RWR APRSI WCRSI".split()
def read(name,keys,missing):
    sas=(base/'layouts'/(name+'.sas')).read_text(encoding='latin1')
    spans=[]
    for key in keys:
        i,j=re.findall(r'^\s*'+key+r'\s+(\d+)(?:-(\d+))?[ \t\r]*$',sas,re.M)[-1]
        spans.append((int(i)-1,int(j or i)))
    data=pd.read_fwf(base/'records'/(name+'.dat'),colspecs=spans,names=keys,dtype=str)
    for k in keys:
        if k in missing:data[k]=data[k].replace(str(missing[k]),np.nan)
        data[k]=pd.to_numeric(data[k])
    assert data.SEQN.is_unique and data.SEQN.notna().all()
    return data
first=read("lab",a,{"PHPFAST":88888,"AMPSI":888,"CEPSI":888888,"SGPSI":88888,"CRP":88888,"LMPPCNT":88888,"MVPSI":88888,"RWP":88888,"APPSI":8888,"WCPSI":88888})
second=read("labse",b,{"PHRFAST":88888,"CRR":8888,"LMRPCNT":88888,"MVRSI":88888,"RWR":88888,"WCRSI":88888})
rows=first.merge(second,on="SEQN",validate="one_to_one")
rows=rows[rows.MXPAXTMR.between(240,1079)].dropna(subset=a[4:]+b[4:])

rows=rows.sort_values('SEQN').reset_index(drop=True)
days=rows.MXPRDAYS
main=days.between(7,30)
fast=(rows.PHPFAST>=8)&(rows.PHRFAST>=8)
same=(rows.MXPSESSR==rows.MXRSESSR)&rows.MXPSESSR.isin([1,2,3])
masks={'main':main,'01a':main&fast,'01b':main&fast&same,'02':main&(rows.CRP<=1)&(rows.CRR<=1),
  '03a':days.isna()|days.notna(),'03b':days.notna(),'03c':days.isna(),'04':main,'05':main,'06a':main,'06b':main}
def eq(x,y):
    if x is None or y is None:
        assert x is None and y is None
    else: np.testing.assert_allclose(x,y,rtol=0,atol=1e-9)
def score(df, t, check):
    a0=df.MXPAXTMR.to_numpy()/12
    if check=='04' and t:a0+=df.MXPRDAYS.to_numpy()/365.25
    arr=df[(b if t else a)[4:]].to_numpy(float,copy=True)
    if check=='05':arr[arr[:,3]==.21,3]=.15
    arr[:,3]=np.log(arr[:,3])
    xb=-19.907+0.0804*a0+arr@np.array([-.0336,.0095,.1953,.0954,-.012,.0268,.3306,.00188,.0554])
    H=np.exp(xb)*1.51714/.0076927
    p=141.5+np.log(.00553*H)/.09165
    return p,p-a0
def build(v,m,med=False):
    counts=np.sum(m[sample],axis=1)
    draws=np.full(len(counts),np.nan)
    if np.any(m):
        if med:
            for start in range(0,len(sample),200):
                cut=sample[start:start+200]
                nz=m[cut].any(axis=1)
                if nz.any():
                    positions=start+np.flatnonzero(nz)
                    draws[positions]=np.nanmedian(np.where(m[cut[nz]],v[cut[nz]],np.nan),axis=1)
        else:
            totals=(v*m)[sample].sum(axis=1)
            draws[counts>0]=totals[counts>0]/counts[counts>0]
        val=(np.median if med else np.mean)(v[m])
    else: val=None
    return val,draws,[int(m.sum())]
def diff(x,y):
    return (x[0]-y[0] if None not in (x[0],y[0]) else None,x[1]-y[1],x[2]+y[2])
def summary(s,x):
    v,w,sizes=x
    z=w[np.isfinite(w)]
    eq(s['value'],v)
    assert sizes==s['n'] and len(z)==s['valid']
    can=len(z)>=9500 and min(sizes)>=2
    eq(s['bootstrap95'],np.percentile(z,[2.5,97.5]) if can else None)
    assert s['potentially_unstable']==(can and min(sizes)<30)
def prop(s,flag):
    n=len(flag)
    k=int(flag.sum())
    assert n==s['n'] and k==s['k']
    if not n:
        eq(s['pct'],None);eq(s['wilson95'],None);return
    z=NormalDist().inv_cdf(.975)
    lim=100*np.sort(np.roots([n+z*z,-2*k-z*z,k*k/n]))
    eq(s['pct'],100*k/n)
    eq(s['wilson95'],lim)
    return (100*k/n,*lim)
for key,mask in masks.items():
    dat=rows[mask]
    p1,g1=score(dat,0,key);p2,g2=score(dat,1,key)
    if key=='main': s=r2['primary']
    else: s=r2['sensitivity'][key]
    n=len(dat)
    assert n==s['n']
    cutoff={'06a':3,'06b':7}.get(key,5)
    d=p1-p2
    # Defer near-ties to the protocol's decimal adjudication. Stop for review if any can affect a count.
    for gap in [g1,g2]:assert np.all(abs(gap-cutoff)>1e-9)
    a1=g1>=cutoff;a2=g2>=cutoff
    if key!='04':eq(sum(d[a1])-sum(d[a2]),sum(abs(d[a1^a2])))
    gen=np.random.default_rng(20261213)
    sample=np.array([gen.integers(n,size=n) for j in range(10000)]) if n else np.empty((0,0),dtype=int)
    f=build(d,a1);r=build(-d,a2)
    for name,v in [('forward',f),('reverse',r),('forward_minus_reverse',diff(f,r))]:
        summary(s[name],v)
    print('PASS',key,'paired means, difference, valid draws and intervals')
    if key!='main':continue
    assert n==r1['primary']['n'] and (d>=5).sum()==r1['primary']['k']
    assert (-d>=5).sum()==r1['thresholds']['5']['up']['k']
    for cell,m in zip(['both','visit1_only','visit2_only','neither'],[a1&a2,a1&~a2,~a1&a2,~a1&~a2]):
        summary(s['cells_P1_minus_P2'][cell],build(d,m))
    for label,hi,v in [('forward',a1,d),('reverse',a2,-d)]:
        ss=s[label+'_secondary']
        for j,g in enumerate([g1,g2]):summary(ss['high_mean_excess_by_visit'][j],build(g,hi))
        rr=[]
        for group,m in [('high',hi),('complement',~hi)]:
            vals=v[m]
            summary(ss[group]['median'],build(v,m,True))
            prop(ss[group]['any_drop'],vals>0)
            rr.append(prop(ss[group]['five_year'],vals>=5))
        sd=ss['rate_difference_pp']
        summary(sd,diff(build(100.*(v>=5),hi),build(100.*(v>=5),~hi)))
        if all(rr):
            (x,l,u),(y,lo,up)=rr
            eq(sd['newcombe95'],[x-y-math.hypot(x-l,up-y),x-y+math.hypot(u-x,y-lo)])
    print('PASS Study 1 reconciliation, four cells, excess, medians, Wilson and both rate difference intervals')
print('PASS independent recalculation using pandas',pd.__version__,'and NumPy',np.__version__)
