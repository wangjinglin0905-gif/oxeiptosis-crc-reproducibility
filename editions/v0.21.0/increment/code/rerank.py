"""Fixed-order, tie-preserving retabulation. Run from the folder with section NPZ files."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np,pandas as pd
from scipy.stats import rankdata
from pathlib import Path
root=Path(__file__).parent
def raw_score(counts,size,sd,ix):
    # Adding or subtracting the full-section mean is constant across spots.
    z=np.log1p(10000*counts/size[:,None])/sd
    return (z[:,ix[:,0]]+z[:,ix[:,1]]+z[:,ix[:,2]]+z[:,ix[:,3]])/4
def delta(x,t,s):
    y=t|s
    return 2*(rankdata(x[y],axis=0)[t[y]].sum(axis=0)-t.sum()*(t.sum()+1)/2)/(t.sum()*s.sum())-1
def rho(a,b):
    x,y=rankdata(a,axis=0),rankdata(b,axis=0)
    x-=x.mean(0);y-=y.mean(0)
    return (x*y).sum(0)/np.sqrt((x*x).sum(0)*(y*y).sum(0))
def run():
    rows=[]
    for f in sorted(root.glob('*.npz')):
        obj=np.load(f);c,n,t,s,ix,sd,names,si=[obj[k] for k in ['c','n','t','s','ix','sd','names','si']]
        rest=n-c.sum(1)
        d=delta(raw_score(c,n,sd,ix),t,s)
        rr=[]
        for j in range(30):
            rng=np.random.default_rng(np.random.SeedSequence([20261118,int(si),j]))
            a=rng.binomial(c,.5);na=a.sum(1)+rng.binomial(rest,.5)
            rr.append(rho(raw_score(a,na,sd,ix),raw_score(c-a,n-na,sd,ix)))
        md=np.median(rr,axis=0)
        rows.append(pd.DataFrame(dict(section=f.stem,construct=names,delta=d,median_rho=md)))
        print(f.stem,round(float(d[0]),5),round(float(md[0]),5),sum(abs(d[-100:])<=abs(d[0])),sum(md[-100:]<=md[0]),flush=True)
    pd.concat(rows).to_csv(root/'checks.csv',index=False)
if __name__=='__main__':run()
