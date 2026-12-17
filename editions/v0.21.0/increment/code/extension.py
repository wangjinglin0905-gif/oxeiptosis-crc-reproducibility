"""Additional descriptive summaries for the same annotated sections."""
from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu
folder=Path(__file__).parent
data=pd.read_csv(folder/'spatial.csv')
x=data.query('score=="OX4"').copy()
x['one_detected']=x.zero_S/x.stroma-x.zero_T/x.tumour
x['both_detected']=x.delta-x.one_detected
x['conditional_delta']=x.both_detected/((1-x.zero_T/x.tumour)*(1-x.zero_S/x.stroma))
for row in x.itertuples():
    obj=np.load(folder/(row.section+'.npz'))
    c,n,t,s,ix,sd=[obj[k] for k in ('c','n','t','s','ix','sd')]
    z=(np.log1p(c[:,ix[0]]*10000/n[:,None])/sd[ix[0]]).sum(axis=1)
    a,b=z[t&(z>0)],z[s&(z>0)]
    u=mannwhitneyu(a,b,method='asymptotic').statistic
    assert abs(2*u/len(a)/len(b)-1-row.conditional_delta)<1e-10
    assert np.isclose(row.delta,(len(a)*row.stroma-len(b)*row.tumour+2*u-len(a)*len(b))/(row.stroma*row.tumour))
keys=['cohort','patient','section']
q=x[keys+['tumour','stroma','zero_T','zero_S','delta','one_detected','both_detected','conditional_delta']].copy()
q.to_csv(folder/'S44_detection_by_section.csv',index=False)
cols=['delta','one_detected','both_detected']
y=q.groupby(keys[:2])[cols].mean()
y.to_csv(folder/'S44_detection_by_patient.csv')
print(y.round(4).to_string());print(y.groupby(level=0).mean())
print('positive components',y.gt(0).groupby(level=0).sum())
u=data[data.score.str.startswith('omit_')|data.score.eq('OX4')].pivot(index=keys,columns='score',values='delta')
u.to_csv(folder/'S45_deletion_by_section.csv')
r=u.groupby(level=[0,1]).mean()
r.to_csv(folder/'S45_deletion_by_patient.csv')
print(r.groupby(level=0).mean());print(r.gt(0).groupby(level=0).sum())
a=pd.read_csv(folder/'checks.csv');rows=[]
for k,g in a.groupby('section'):
    b=g[g.construct.str.startswith('random_')]; assert len(b)==100
    ox=g[g.construct=='OX4'].iloc[0];v=x[x.section==k].iloc[0]
    assert abs(ox.delta-v.delta)<1e-10 and abs(ox.median_rho-v.rho)<1e-10
    rows.append(dict(cohort=v.cohort,section=k,delta=ox.delta,rho=ox.median_rho,abs_delta_percentile=int((abs(b.delta)<=abs(ox.delta)).sum()),split_rho_percentile=int((b.median_rho<=ox.median_rho).sum())))
pd.DataFrame(rows).to_csv(folder/'S46_percentiles.csv',index=False)

data.loc[data.score.isin(['OX4','stromal','epithelial']),keys+['score','eligible','tumour','stroma','zero_all','zero_T','zero_S','rho','rho_T','rho_S']].to_csv(folder/'S44_coverage.csv',index=False)
