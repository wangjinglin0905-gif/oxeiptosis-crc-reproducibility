"""Offline checks for the OX4 analyses added in 0.21.0. Run without -O."""
from pathlib import Path
import sys, hashlib
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
if not __debug__:raise RuntimeError("Run without -O")
r=Path(__file__).resolve().parents[1]
def get(n):return pd.read_csv(r/'tables'/(n+'.csv'))
def close(x,y):
    np.testing.assert_allclose(x,y,atol=1e-10,rtol=0,equal_nan=True)
def digest(f):
    with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
for line in (r/'SHA256SUMS.txt').read_text('utf-8').splitlines():
    assert digest(r/line[66:])==line[:64],line[66:]
s=get('S44_detection_by_section')
assert len(s)==s.section.nunique()==20
pt,ps=1-s.zero_T/s.tumour,1-s.zero_S/s.stroma
close(pt-ps,s.one_detected)
close(pt*ps*s.conditional_delta,s.both_detected)
close(s.one_detected+s.both_detected,s.delta)
d=get('S45_deletion_by_section')
close(s.set_index('section').delta.sort_index(),d.set_index('section').OX4.sort_index())
for df,table,cols in [(s,'S44_detection_by_patient',['delta','one_detected','both_detected']),(d,'S45_deletion_by_patient',list(d.columns[3:]))]:
    keys=['cohort','patient']
    by=get(table).set_index(keys).sort_index()
    calc=df.groupby(keys)[cols].mean().sort_index()
    assert len(by)==11 and by.index.equals(calc.index)
    close(calc.values,by[cols].values)
c=get('S46_constructs')
p=get('S46_percentiles').set_index('section')
assert len(c)==2052 and len(p)==20 and not c.duplicated(['section','construct']).any()
for k,a in c.groupby('section'):
    rnd=a[a.construct.str.startswith('random_')]
    ox=a[a.construct=='OX4'].iloc[0]
    assert len(rnd)==100 and np.isfinite(rnd[['delta','median_rho']].values).all()
    close([ox.delta,ox.median_rho],p.loc[k,['delta','rho']].to_numpy(dtype=float))
    assert (rnd.delta.abs()<=abs(ox.delta)).sum()==p.loc[k,'abs_delta_percentile']
    assert (rnd.median_rho<=ox.median_rho).sum()==p.loc[k,'split_rho_percentile']
baseline=pd.concat([get('S36_all_construct_summaries'),get('S42_construct_results')])
cmp=c.merge(baseline,left_on=['section','construct'],right_on=['sample','construct'],validate='1:1')
dd=(cmp.delta-cmp.cliff_delta).abs()>1e-10
dr=(cmp.median_rho-cmp.median_split_rho).abs()>1e-10
assert len(cmp)==2052 and dd.sum()==8 and dr.sum()==21 and cmp[dd|dr].construct.str.startswith('random_').all()
a=get('S7_OS_all45_R')
b=pd.read_csv(r/'increment/tables/S7_OS_all45_R.csv')
assert len(a)==len(b)==45 and (a.variant=='frozen').all() and (b.variant=='primary').all()
pd.testing.assert_frame_equal(a.drop(columns='variant'),b[a.columns].drop(columns='variant'),check_exact=False,atol=1e-12,rtol=0)
close(false_discovery_control(a.p),b.BH_all_45)
m=(a.score=='OX4')&(a.model=='M1')
assert m.sum()==3 and b.loc[~m,'BH_OX4_M1'].isna().all()
close(false_discovery_control(a.loc[m,'p']),b.loc[m,'BH_OX4_M1'])
if len(sys.argv)>1:
    run=Path(sys.argv[1])
    for f in (r/'tables').glob('S4[456]_*.csv'):
        x=pd.read_csv(run/('checks.csv' if f.name=='S46_constructs.csv' else f.name))
        pd.testing.assert_frame_equal(x,pd.read_csv(f),check_exact=False,atol=1e-10,rtol=0)
    print("All seven recomputed tables agree.")
print("Verified archive, detection components, patient means, 2,052 construct-section pairs, background positions and BH adjustments.")
