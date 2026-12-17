from pathlib import Path
import os,sys,hashlib,io,gzip,zipfile,tarfile,json
os.environ["OPENBLAS_NUM_THREADS"]="1"
import subprocess
import pandas as pd,numpy as np,h5py
from scipy import sparse,stats
from scipy.io import mmread
w=Path(__file__).parent
if len(sys.argv)!=5: sys.exit('Usage: python prepare.py RELEASE_ROOT ZENODO_DIR GEO_DIR LABELS.RDS')
rel,z,geo,rds=map(Path,sys.argv[1:])
p=rel/'tables'
def sha(f):
 with open(f,'rb') as a:return hashlib.file_digest(a,'sha256').hexdigest()
def table(i):return pd.read_csv(next(p.glob('S'+str(i)+'_*.csv')),keep_default_na=False)
meta=json.loads((p/'S40_input_provenance.json').read_text())
assert sha(rds)==meta['annotation_sha256']
subprocess.run(['Rscript',str(w/'export_annotations.R'),str(rds),str(w/'source.csv')],check=True)
L=pd.read_csv(w/'source.csv');L[['sample','spot']]=L.Barcode.str.split('~',n=1,expand=True)
Z=pd.read_csv(p/'S35_verified_inputs.csv').set_index('filename')
lab=pd.read_csv(p/'S35_label_mapping.csv',keep_default_na=False).set_index('original_label').coarse_label
anno=next(z.rglob('Pathology_SpotAnnotations.zip'));assert sha(anno)==Z.loc[anno.name,'sha256']
fixed={'OX4':['KEAP1','PGAM5','AIFM1','OTUD1'],'epithelial':['EPCAM','KRT8','KRT18','KRT19'],'stromal':['COL1A1','COL1A2','COL3A1','DCN']}
def delta(x):
 a=x[t];b=np.sort(x[s])
 return (np.searchsorted(b,a,'left').sum()+np.searchsorted(b,a,'right').sum())/(len(a)*len(b))-1
def prep1(k):
 f=next(z.rglob(k+'.zip'));assert sha(f)==Z.loc[f.name,'sha256']
 with zipfile.ZipFile(f) as a:
  h=h5py.File(io.BytesIO(a.read(k+'/filtered_feature_bc_matrix.h5')),'r');m=h['matrix']
  X=sparse.csc_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=m['shape'][:]).tocsr();X.eliminate_zeros()
  genes=m['features/name'][:].astype(str).tolist();bc=m['barcodes'][:].astype(str);assert set(m['features/feature_type'][:])=={b'Gene Expression'}
  tissue=pd.read_csv(a.open(k+'/spatial/tissue_positions_list.csv'),header=None,index_col=0).loc[bc,1].to_numpy()==1
 with zipfile.ZipFile(anno) as a:
  lab0=pd.read_csv(a.open('Pathology_SpotAnnotations/Pathologist_Annotations_'+k+'.csv'),index_col=0,keep_default_na=False).iloc[:,0].reindex(bc,fill_value='')
 group=lab0.map(lab)
 assert group.notna().all(), lab0[group.isna()].unique()
 return X,genes,tissue&~group.isin(['unlabelled','author_exclude']).to_numpy(),group.to_numpy()
def prep2(k):
 r=next(x for x in meta['archives'] if x['sample']==k);f=geo/r['filename'];assert sha(f)==r['sha256']
 parts={}
 with tarfile.open(f,'r|gz') as a:
  for m in a:
   if m.isfile() and m.name.startswith((k+'/filtered_feature_bc_matrix/',k+'/spatial/')) and m.name.split('/')[-1] in ('barcodes.tsv.gz','features.tsv.gz','matrix.mtx.gz','tissue_positions.csv','scalefactors_json.json','tissue_hires_image.png'): parts[m.name.split('/')[-1]]=a.extractfile(m).read()
 bc=gzip.decompress(parts['barcodes.tsv.gz']).decode().splitlines()
 features=pd.read_csv(io.BytesIO(gzip.decompress(parts['features.tsv.gz'])),sep='\t',header=None)
 X=mmread(gzip.GzipFile(fileobj=io.BytesIO(parts['matrix.mtx.gz']))).tocsr()
 ix=features[2].eq('Gene Expression');genes=features.loc[ix,1].tolist();assert 'KRT18' not in genes
 X=X[ix.to_numpy()]
 pos=pd.read_csv(io.BytesIO(parts['tissue_positions.csv']),index_col=0).loc[bc]
 scale=json.loads(parts['scalefactors_json.json'])['tissue_hires_scalef'];im=parts['tissue_hires_image.png']
 inside=(pos.pxl_col_in_fullres*scale).between(0,int.from_bytes(im[16:20],'big'),inclusive='left')&(pos.pxl_row_in_fullres*scale).between(0,int.from_bytes(im[20:24],'big'),inclusive='left')
 l=L[L['sample']==k].set_index('spot',verify_integrity=True).reindex(bc)
 usable=pos.in_tissue.eq(1)&inside&l.Layer1.eq('Primary Colon')&~l[['Layer2','Layer3']].fillna('').isin(['Other','']).any(axis=1)
 def category(h):
  if h.Layer2!='Primary colon carcinoma':return 'other'
  return 'tumor' if str(h.Layer3).startswith('Tumor cells ') else 'stroma' if str(h.Layer3).startswith('Tumor stroma ') else 'other'
 return X,genes,usable.to_numpy(),l.apply(category,axis=1).to_numpy()
for ext in (False,True):
 sec=pd.read_csv(p/('S42_construct_results.csv' if ext else 'S36_all_construct_summaries.csv'))
 rr=pd.read_csv(p/('S43_split_results.csv' if ext else 'S37_technical_splits.csv'))
 co=pd.read_csv(p/('S42_construct_membership.csv' if ext else 'S36_matched_memberships.csv')).rename(columns={'section_name':'sample'})
 for si,k in enumerate(sorted(sec['sample'].unique())):
  dst=w/(k+'.csv')

  X,g,ok,labels=(prep2 if ext else prep1)(k)
  total=np.asarray(X.sum(axis=0)).ravel().astype('int64');ok=ok&(total>=500)
  t=labels[ok]=='tumor';s=labels[ok]=='stroma';n=total[ok];ref=sec[sec['sample']==k].set_index('construct')
  assert (len(t),t.sum(),s.sum())==tuple(ref.iloc[0][['n_eligible' if ext else 'n_analyzable','n_tumor','n_stroma']])
  reg={row.construct:[row.gene1,row.gene2,row.gene3,row.gene4] for row in co[co['sample']==k].itertuples()}
  if not ext:reg={**fixed,**reg}
  assert reg['OX4']==fixed['OX4']
  idx={v:g.index(v) for v in set(sum(reg.values(),[]))};u=sorted(idx.values());c=X[u][:,ok].toarray().T.astype('int64');del X
  ix=np.array([[u.index(idx[v]) for v in vs] for vs in reg.values()])
  nf=len(ix)-100
  x=np.log1p(10000*c/n[:,None]);mu=x.mean(0);sd=x.std(0,ddof=1);std=(x-mu)/sd
  def calc(x,ix):return np.column_stack([x[:,i].mean(1) for i in ix])
  sc=calc(std,ix);sc/=sc.std(axis=0,ddof=1)
  d=np.apply_along_axis(delta,0,sc);h=np.stack([np.ones(len(n)),np.log1p(n)],axis=1)
  adj=np.apply_along_axis(delta,0,sc-h@np.linalg.lstsq(h,sc,rcond=None)[0])
  err=abs(ref.loc[list(reg)].cliff_delta.to_numpy()-d).max()
  aerr=abs(ref.loc[list(reg)].depth_adjusted_delta.to_numpy()-adj).max()
  print(k,err,aerr,'fixed',max(abs(ref.loc[list(reg)].cliff_delta.to_numpy()-d)[:nf]),'diffs',[(list(reg)[i],round(float(d[i]),6)) for i in np.where(abs(ref.loc[list(reg)].cliff_delta.to_numpy()-d)>1e-9)[0]][:10],flush=True);assert max(abs(ref.loc[list(reg)].depth_adjusted_delta.to_numpy()-adj)[:nf])<1e-9 and max(abs(ref.loc[list(reg)].cliff_delta.to_numpy()-d)[:nf])<1e-9
  rest=n-c.sum(1);results=[]
  for j in range(30):
   rng=np.random.default_rng(np.random.SeedSequence([20261118,si,j]));ca=rng.binomial(c,.5);na=ca.sum(1)+rng.binomial(rest,.5)
   aa,bb=[calc((np.log1p(10000*v/b[:,None])-mu)/sd,ix[:nf]) for v,b in [(ca,na),(c-ca,n-na)]]
   for a,b,nm in zip(aa.T,bb.T,list(reg)[:nf]):
    results.append([nm,j,*[stats.spearmanr(a[i],b[i]).statistic for i in [slice(None),t,s]],delta(a),delta(b)])
  keys=['construct','rep','rho_all','rho_tumor','rho_stroma','delta_half_a','delta_half_b']
  y=pd.DataFrame(results,columns=keys).set_index(keys[:2]);obs=rr[rr['sample']==k].set_index(keys[:2]).loc[y.index,keys[2:]]
  se=abs(obs-y).max().max();print('split',se,flush=True);print((obs-y).abs().groupby(level=0).max().to_string() if se>1e-9 else '')
  assert se<1e-9
  rows=[]
  np.savez_compressed(w/(k+'.npz'),c=c,n=n,t=t,s=s,ix=ix,mu=mu,sd=sd,d=d,names=np.array(list(reg)),si=si); 
  for nm,i in zip(list(reg)[:nf],ix[:nf]):
   v=ref.loc[nm];r=y.loc[nm];zeros=c[:,i].sum(1)==0
   rows.append(dict(cohort='GSE294385' if ext else 'Valdeolivas',patient=v.patient,section=k,score=nm,eligible=len(t),tumour=t.sum(),stroma=s.sum(),delta=delta(sc[:,list(reg).index(nm)]),adjusted=adj[list(reg).index(nm)],rho=r.rho_all.median(),rho_T=r.rho_tumor.median(),rho_S=r.rho_stroma.median(),zero_all=zeros.sum(),zero_T=zeros[t].sum(),zero_S=zeros[s].sum(),full_error=err,adj_error=aerr,split_error=se))
  for jj,gene in enumerate(fixed['OX4']):
   for nm,members in [('omit_'+gene,np.delete(ix[0],jj))]:
    a=std[:,members].mean(1);rows.append(dict(cohort=rows[0]['cohort'],patient=v.patient,section=k,score=nm,delta=delta(a),adjusted=delta(a-h@np.linalg.lstsq(h,a,rcond=None)[0])))
  pd.DataFrame(rows).to_csv(dst,index=False)
out=pd.concat([pd.read_csv(f) for pat in ('SN*.csv','M-ST-*.csv') for f in sorted(w.glob(pat))]);out.to_csv(w/'spatial.csv',index=False)
print(out.groupby(['cohort','patient','score'])[['delta','adjusted']].mean().groupby(['cohort','score']).mean())



