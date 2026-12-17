"""Render OX4 main and ancillary panels."""
from pathlib import Path
import io, hashlib, json, zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
from PIL import Image, ImageDraw

import sys
if len(sys.argv)!=3:sys.exit('Usage: python plot.py ZENODO_DIR OUTPUT_DIR')
REL=Path(__file__).resolve().parents[1]
CAN=Path(sys.argv[2])
QA=CAN
for folder in (CAN,QA): folder.mkdir(exist_ok=True,parents=True)
hashes={line[66:].strip().lstrip('*'):line[:64] for line in (REL/'SHA256SUMS.txt').read_text().splitlines() if len(line)>66}
ledger={}
def getfile(name):
    path=REL/name
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    assert hashes.get(name)==digest,(name,hashes.get(name),digest)
    ledger[name]=digest
    return path
def read(name):
    return pd.read_csv(getfile('tables/'+name+'.csv'))
def ox(name):
    return read(name).query("construct=='OX4'").reset_index(drop=True)
W=170/25.4
blue='#176082'; orange='#9C4D0F'; ink='#20292F'; grey='#596870'; grid='#D8DFE2'
colors=[blue,orange]; marks=['o','^']
names=['Valdeolivas','GSE294385']; cohorts=['TCGA-COADREAD','GSE39582','GSE17538']
plt.rcParams.update({'font.family':'Arial','font.size':8.3,'axes.titlesize':9,'axes.labelsize':8.2,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#859097','axes.linewidth':.65,'xtick.color':ink,'ytick.color':ink,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':3,'ytick.major.size':3,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white','figure.facecolor':'white','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False})
def make(h): return plt.figure(figsize=(W,h/25.4))
def ax(fig,x,y,w,h): return fig.add_axes([x,y,w,h])
def title(fig,x,y,letter,name):
    fig.text(x,y,letter,fontsize=11,fontweight='bold',va='baseline')
    fig.text(x+.031,y,name,fontsize=8.9,fontweight='bold',va='baseline')
def guide(a,axis='y'):
    a.set_axisbelow(True); a.grid(axis=axis,color=grid,lw=.5)
def key(c,m,label): return Line2D([],[],color=c,marker=m,ls='none',markersize=5,label=label)
def save(f,i):
    i={1:1,2:2,3:"S2",4:"S3",5:3,6:"S4"}[i]
    f.savefig(CAN/f'Figure_{i}.png',dpi=600)
    img=Image.open(CAN/f'Figure_{i}.png').convert('RGB');img.save(CAN/f'Figure_{i}.png',dpi=(600,600))
    plt.close(f)

# Figure 1: archive source, crop, registration and cutoffs are fixed by original provenance.
prov=json.loads(getfile('provenance/Figure_1_provenance.json').read_text())
sample=prov['sample']
archive=Path(sys.argv[1])/(sample+'.zip')
with archive.open('rb') as zf: assert hashlib.file_digest(zf,'sha256').hexdigest()==prov['archive_sha256']
with zipfile.ZipFile(archive) as z: raw=z.read(next(n for n in z.namelist() if n.endswith('/spatial/tissue_hires_image.png')))
assert hashlib.sha256(raw).hexdigest()==prov['image_sha256']
x0,y0,side,_=prov['crop_hires_pixels']
base=Image.open(io.BytesIO(raw)).convert('RGB').crop((x0,y0,x0+side,y0+side))
sp=read('Figure_1_spots')
assert (len(sp),sum(sp.source_compartment_group=='tumor'),sum(sp.source_compartment_group=='stroma'))==(2049,337,249)
assert (sum(sp.OX4>2),sum(sp.OX4< -2))==(65,0)
scale=prov['hires_scalefactors']; diam=scale['spot_diameter_fullres']*scale['tissue_hires_scalef']; bar=500*diam/55
hist=['#70255A','#007875']
cmap=mpl.colormaps['cividis']; norm=Normalize(-2,2,clip=True)
surfaces=[base]
for mode in [1,2]:
    img=Image.blend(base,Image.new('RGB',base.size,'white'),.57); draw=ImageDraw.Draw(img)
    for row in sp.itertuples():
        x,y=row.x_hires-x0,row.y_hires-y0
        if mode==1 and row.source_compartment_group not in ('tumor','stroma'): continue
        if mode==1 and row.source_compartment_group=='stroma':
            r=diam*.46; draw.rectangle((x-r,y-r,x+r,y+r),fill=hist[1]); r=diam*.19
            draw.rectangle((x-r,y-r,x+r,y+r),fill='white')
        else:
            fill=hist[0] if mode==1 else tuple(round(255*c) for c in cmap(norm(row.OX4))[:3]); r=diam/2
            draw.ellipse((x-r,y-r,x+r,y+r),fill=fill)
    surfaces.append(img)
f=make(130)
for i,(pos,name,img) in enumerate(zip([.021,.353,.685],['H&E','Histological compartments','OX4 transcript score'],surfaces)):
    title(f,pos,.957,'abc'[i],name)
    a=ax(f,pos,.526,.29,.39); a.imshow(img); a.axis('off')
    a.plot([.008,.008+bar/side],[-.032,-.032],transform=a.transAxes,clip_on=False,color=ink,lw=1.6,solid_capstyle='butt')
    a.text(.023+bar/side,-.032,'500 μm',transform=a.transAxes,va='center',fontsize=7.4)
f.legend(handles=[key(hist[0],'o','Tumour'),Line2D([],[],color=hist[1],marker='s',ls='none',mfc='white',mew=1.45,ms=4.8,label='Stroma')],loc='center',bbox_to_anchor=(.502,.474),ncol=2,handletextpad=.3,columnspacing=.9,fontsize=7.4)
cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=ax(f,.691,.475,.141,.015),orientation='horizontal',ticks=[-2,0,2]);cb.ax.set_xticklabels(['≤−2','0','≥2']);cb.ax.tick_params(labelsize=6.9,pad=1,length=2);f.text(.844,.479,'Section SD',fontsize=7.1,va='center')
patients=[ox('S32_patient_effects'),ox('S38_patient_effects')]
inf=[ox('S32_patient_inference'),ox('S38_patient_inference')]
rank=read('spatial_plot_values').query("panel=='c'")
assert [len(t) for t in patients]==[6,5] and len(rank)==20
for pos,ch,txt in zip([.021,.353,.685],'def',['Patient-level effects','Total-count adjustment','Local rank stability']): title(f,pos,.400,ch,txt)
a=ax(f,.083,.119,.211,.240); b=ax(f,.41,.119,.211,.240); c=ax(f,.756,.119,.214,.240)
for j,(t,ci) in enumerate(zip(patients,inf)):
    delta=t.cliff_delta.to_numpy(); a.scatter(j+np.linspace(-.11,.03,len(t)),delta,s=16,marker=marks[j],color=colors[j],zorder=3)
    mu,lo,hi=ci.loc[0,['mean_delta','bootstrap_lo','bootstrap_hi']].astype(float)
    a.errorbar(j+.20,mu,yerr=[[mu-lo],[hi-mu]],color=ink,lw=1.2,marker='D',ms=4,capsize=2)
    for row in t.itertuples():
        b.plot([0,1],[row.cliff_delta,row.depth_adjusted_delta],color=colors[j],marker=marks[j],ms=2.7,lw=.75,ls='-' if j==0 else '--')
    tt=rank[rank.cohort==names[j]]
    c.scatter(tt.stromal_rho,tt.ox4_rho,marker=marks[j],color=colors[j],s=19,edgecolors='white',linewidths=.35,zorder=3)
for q in [a,b]:
    q.axhline(0,lw=.8,color=grey); q.set_ylim(-.15,.70);q.set_yticks([-.1,0,.2,.4,.6]);guide(q)
a.set_xlim(-.4,1.47);a.set_xticks([0,1],['Valdeolivas\n6 patients','GSE294385\n5 patients'],fontsize=6.8);a.set_ylabel("Cliff’s δ")
b.set_xlim(-.17,1.17);b.set_xticks([0,1],['Full','Adjusted']);b.set_ylabel("Cliff’s δ")
c.plot([0,1],[0,1],ls='--',lw=.8,color=grey);c.set_xlim(0,1);c.set_ylim(0,1);c.set_xticks([0,.5,1]);c.set_yticks([0,.5,1]);c.set_xlabel('Stromal reference ρ');c.set_ylabel('OX4 ρ');guide(c)
c.set_aspect('equal',adjustable='box')
f.legend(handles=[key(blue,'o',names[0]),key(orange,'^',names[1]),key(ink,'D','Cohort mean (95% interval)')],loc='center',bbox_to_anchor=(.45,.028),ncol=3,fontsize=7.5,handletextpad=.35,columnspacing=1.35)
save(f,1)

# Figure 2: common percentile axes; section positions are never jittered.
f=make(144)
dy=read('S44_detection_by_patient')
for j,cohort in enumerate(names):
    t=dy[dy.cohort==cohort].sort_values('delta')
    pos=[.042,.541][j]
    title(f,pos,.955,'ab'[j],cohort+'  ·  '+str(len(t))+' patients')
    p=ax(f,pos+.096,.655,.319,.239)
    p.axvline(0,color=grey,lw=.9)
    y=np.arange(len(t))
    p.plot([t.one_detected.values,t.both_detected.values],[y+.092,y-.092],color='#B1BEC4',lw=1.0)
    for v,colour,m in zip(['one_detected','both_detected'],['#754785','#007566'],['o','s']):
        p.scatter(t[v],y+(.092 if m=='o' else -.092),marker=m,color=colour,s=24,zorder=3)
    p.set(xticks=[-.1,0,.1,.2,.3,.4,.5],xlim=(-.108,.51),yticks=y,ylim=(-.5,len(y)-.5))
    p.set_yticklabels(t.patient if j==0 else 'Patient '+t.patient.astype(str))
    p.tick_params(axis='y',length=0);p.spines['left'].set_visible(False);guide(p,'x')
    p.set_xlabel('Contribution to Cliff’s δ')
f.legend(handles=[key('#754785','o','Only one spot with detection'),key('#007566','s','Both spots with detection')],loc='center',bbox_to_anchor=(.51,.533),ncol=2,fontsize=8.1,handletextpad=.3,columnspacing=1.7)
for j,(keyname,ncol,npt,npa) in enumerate([('S34_matched_positions','abs_delta_percentile',12,6),('S41_background_positions','absolute_delta_percentile',8,5)]):
    t=read('S46_percentiles');t=t[t.cohort==names[j]];assert len(t)==npt;ncol='abs_delta_percentile'
    pos=[.042,.541][j];title(f,pos,.455,'cd'[j],names[j]+'  ·  '+str(npt)+' sections')
    p=ax(f,pos+.096,.106,.319,.293);p.axvline(50,color=grey,ls=':',lw=.8);p.axhline(50,color=grey,ls=':',lw=.8)
    p.scatter(t[ncol],t.split_rho_percentile,marker=marks[j],s=24,color=colors[j],edgecolors='white',linewidths=.4,clip_on=False,zorder=3)
    p.set(xlim=(0,100),ylim=(0,100),xticks=[0,25,50,75,100],yticks=[0,25,50,75,100]);guide(p)
    if j==0:p.set_ylabel('Split-rank ρ percentile')
f.text(.51,.026,'Absolute tumour–stroma effect percentile',ha='center',fontsize=8.5)
save(f,2)

# Figure S2: align the nine model results and display log-scale HR estimates.
t=read('S7_OS_all45_R').query("score=='OX4'");f=make(87)
a=ax(f,.413,.157,.285,.697);yl=(-.75,9.95);a.set_ylim(yl)
for x,txt in [( .02,'Cohort'),(.224,'Patients / deaths'),(.375,'Model'),(.736,'HR (95% CI)')]:
    f.text(x,.922,txt,fontweight='bold',fontsize=7.9,ha='center' if x in (.224,.375) else 'left')
f.add_artist(Line2D([.02,.975],[.888,.888],color=grid,lw=.8,transform=f.transFigure))
a.set_xscale('log');a.set_xlim(.45,1.85);a.xaxis.set_major_locator(FixedLocator([.5,.75,1,1.5]));a.xaxis.set_major_formatter(FixedFormatter(['0.50','0.75','1.00','1.50']));a.xaxis.set_minor_formatter(NullFormatter());a.tick_params(axis='x',which='minor',length=0)
a.axvline(1,ls='--',color=grey,lw=.8);a.set_yticks([]);a.spines['left'].set_visible(False);a.set_xlabel('Hazard ratio per score SD')
def fy(v):return .157+(v-yl[0])/(yl[1]-yl[0])*.697
for j,co in enumerate(cohorts):
    rows=t[t.cohort==co].set_index('model');assert len(rows)==3 and rows.lo95.min()>=.45 and rows.hi95.max()<=1.85
    y=9-j*3.7
    f.text(.02,fy(y-1),co,va='center',fontsize=7.7,fontweight='bold')
    f.text(.235,fy(y-1),f'{int(rows.n.iloc[0])} / {int(rows.events.iloc[0])}',va='center',ha='center',fontsize=7.7)
    if j<2:f.add_artist(Line2D([.02,.975],[fy(y-2.85)]*2,transform=f.transFigure,color=grid,lw=.6,zorder=2))
    for k,model in enumerate(['M0','M1','M2']):
        row=rows.loc[model]; value=y-k;cl=blue if k==1 else grey;bold='bold' if k==1 else 'normal'
        f.text(.375,fy(value),model,va='center',ha='center',fontsize=7.7,color=cl,fontweight=bold)
        a.errorbar(row.HR,value,xerr=[[row.HR-row.lo95],[row.hi95-row.HR]],fmt='s' if k==1 else 'o',color=cl,lw=1,capsize=2,ms=4)
        f.text(.736,fy(value),f'{row.HR:.3f} ({row.lo95:.3f}–{row.hi95:.3f})',va='center',fontsize=8,color=cl,fontweight=bold)
save(f,3)

# Figure S3: empirical steps over the complete observed distribution.
data=read('S24_matched_null_all6000_R');summ=read('S23_matched_null_summary')
f=make(78);upper=np.ceil(max(abs(np.log(data.HR)))*10)/10
for j,co in enumerate(cohorts):
    x=.018+j*.331;title(f,x,.923,'abc'[j],co);p=ax(f,x+.053,.301,.252,.491)
    for k,ds in enumerate(['M1_msd','M2_msd_coexpr']):
        tt=data[(data.cohort==co)&(data.design==ds)];assert len(tt)==1000
        vals=np.sort(np.abs(np.log(tt.HR)));p.step(np.r_[0,vals,upper],np.r_[0,np.arange(1,1001)/1000,1],where='post',color=colors[k],ls='-' if k==0 else (0,(3,2)),lw=1.25)
    s=summ[summ.cohort==co];assert np.ptp(s.observed_abs_logHR)<1e-8
    p.axvline(s.observed_abs_logHR.iloc[0],color=ink,ls=':',lw=1.35)
    p.set(xlim=(0,upper),ylim=(0,1.017),yticks=[0,.5,1]);p.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4));guide(p)
    if j==0:p.set_ylabel('Cumulative fraction')
    else:p.tick_params(labelleft=False)
f.text(.5,.144,'Absolute log hazard ratio',ha='center',fontsize=8.4)
f.legend(handles=[Line2D([],[],color=blue,label='MSD'),Line2D([],[],color=orange,ls='--',label='MSD + OX4 correlation'),Line2D([],[],color=ink,ls=':',label='Observed OX4')],loc='center',bbox_to_anchor=(.5,.048),ncol=3,fontsize=7.8)
save(f,4)

# Figure 3: match row order in the two panels and label correlations directly.
t=read('S9_transcript_and_subcohort_correlations')
order=['S_mito_c','S_prolif_c','S_nrf2']; lab=['MitoCarta','Proliferation','SINGH-NRF2']; co=['TCGA','GSE39582','GSE17538']
v=np.array([[t.query('cohort==@group and reference==@ref').rho.iloc[0] for group in co] for ref in order])
assert v.shape==(3,3) and ((v>=0)&(v<=1)).all()
f=make(77);title(f,.02,.915,'a','OX4 and reference scores');title(f,.568,.915,'b','GSE17538 subcohort adjustment')
p=ax(f,.157,.33,.340,.425);im=p.imshow(v,cmap='Blues',vmin=0,vmax=1,aspect='auto',interpolation='nearest')
p.set_xticks([0,1,2],['TCGA-\nCOADREAD','GSE39582','GSE17538'],fontsize=7.2);p.set_yticks(range(3),lab,fontsize=7.3);p.tick_params(length=0,pad=4)
for spine in p.spines.values():spine.set_visible(False)
for i in range(3):
    for j in range(3):
        rgba=mpl.colormaps['Blues'](v[i,j]);rgb=np.array(rgba[:3]);lin=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4);lum=lin@np.array([.2126,.7152,.0722])
        p.text(j,i,f'{v[i,j]:.3f}',ha='center',va='center',fontsize=8.2,color='white' if lum<.179 else '#111111')
cb=f.colorbar(im,cax=ax(f,.164,.135,.183,.033),orientation='horizontal',ticks=[0,.5,1]);cb.ax.tick_params(labelsize=7,length=2,pad=2);f.text(.359,.140,'Spearman ρ',fontsize=7.4)
p=ax(f,.623,.33,.332,.425);p.set_ylim(2.5,-.5);p.set_xlim(.4,.86);p.set_yticks(range(3),[]);p.tick_params(axis='y',length=0);p.spines['left'].set_visible(False);p.set_xticks([.4,.5,.6,.7,.8]);guide(p,'x')
for i,ref in enumerate(order):
    row=t[(t.cohort=='GSE17538')&(t.reference==ref)].iloc[0];p.plot([row.rho,row.subcohort_adjusted_rho],[i,i],color='#8A999F',lw=1.35)
    for value,cl,m,ha,dx in [(row.rho,blue,'o','left',.010),(row.subcohort_adjusted_rho,orange,'D','right',-.010)]:
        p.scatter(value,i,color=cl,marker=m,s=24,zorder=3);p.text(value+dx,i,f'{value:.3f}',ha=ha,va='center',fontsize=7.0)
p.set_xlabel('Spearman ρ');f.legend(handles=[key(blue,'o','Raw'),key(orange,'D','Subcohort-adjusted')],loc='center',bbox_to_anchor=(.78,.092),ncol=2,fontsize=7.3,handletextpad=.3,columnspacing=.7)
save(f,5)

# Figure S4: signed associations, fixed axes, and all 108 paired observations.
t=read('S11_reference_pair_all108');f=make(77)
for j,co in enumerate(cohorts):
    tt=t[t.cohort==co];assert len(tt)==36 and len(tt[['set_a','set_b']].drop_duplicates())==36
    x=.018+j*.331; title(f,x,.926,'abc'[j],co);f.text(x+.031,.856,f'{int(tt.n.iloc[0])} profiles',fontsize=8,color=grey)
    p=ax(f,x+.061,.230,.238,.524);p.axhline(0,color='#A9B2B5',lw=.65)
    p.axhline(.5,color=grey,ls='--',lw=.8);p.axvline(.05,color=grey,ls='--',lw=.8)
    p.scatter(tt.jaccard_measured_clean_audit,tt.rho_clean_audit,s=15,facecolor=blue,edgecolors='white',linewidths=.32,zorder=3)
    p.set(xlim=(-.011,.20),ylim=(-.4,1.055),xticks=[0,.05,.10,.15,.20],yticks=[-.25,0,.25,.5,.75,1]);p.tick_params(axis='x',labelsize=7);p.xaxis.set_major_formatter(mpl.ticker.FormatStrFormatter('%.2f'))
    assert tt.rho_clean_audit.between(-.4,1.055).all() and tt.jaccard_measured_clean_audit.between(-.011,.20).all()
    if j==0:p.set_ylabel('Spearman ρ')
    else:p.tick_params(labelleft=False)
f.text(.51,.061,'Jaccard index of measured genes',ha='center',fontsize=8.5)
save(f,6)
(QA/'render_provenance.json').write_text(json.dumps(dict(frozen_inputs=ledger,source_image_sha256=prov['image_sha256'],source_archive_sha256=prov['archive_sha256'],scale_bar_source_px=bar,render_width_mm=170,score_clip=[-2,2],figure1_eligible_spots=len(sp)),indent=2))

