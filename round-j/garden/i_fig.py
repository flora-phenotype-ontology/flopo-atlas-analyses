"""Figure: the two steps (planting, establishment) behind the form-temperature relation of introduced plants.
Writes fig_garden.pdf, fig_garden.png and the plotted numbers out/fig_steps.tsv, out/fig_status.tsv, out/fig_within.tsv."""
from lib import *
import d_within_lib as W, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':7,'font.family':'DejaVu Sans','axes.linewidth':0.6,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'xtick.major.width':0.6,'ytick.major.width':0.6})
CN,CG,CE='#555555','#E69F00','#0072B2'   # grey, orange, blue (Okabe-Ito); markers and line styles differ as well
fig,ax=plt.subplots(2,2,figsize=(183/25.4,150/25.4),constrained_layout=True); A,B,C,Dx=ax.ravel()
# a: regions
P=pairs(); s=std_sets(P,'fti'); d=pd.concat(s,axis=1).join(AM).dropna(subset=list(s)+['mat']); xx=np.linspace(d.mat.min(),d.mat.max(),10)
for k,c,m,ls,lab,fc in [('native',CN,'s',':','native species',CN),('grown only',CG,'^','--','foreign, grown only',"none"),('grown and established',CE,'o','-','foreign, grown and recorded',CE)]:
    A.scatter(d.mat,d[k],s=7,marker=m,facecolors=fc,edgecolors=c,linewidths=0.5,alpha=0.55,rasterized=True); b=np.polyfit(d.mat,d[k],1); A.plot(xx,np.polyval(b,xx),ls,color=c,lw=1.6,label=f'{lab} ({b[0]:.2f})')
A.set_xlabel('Mean annual temperature of the country (°C)'); A.set_ylabel('Mean form temperature index (°C)'); A.legend(frameon=False,fontsize=5.5,loc='upper left',handlelength=2.6,bbox_to_anchor=(0.0,0.93)); A.set_ylim(9,24.5); A.set_title('a',loc='left',fontweight='bold'); A.text(0.03,0.95,f'{len(d)} botanical countries',transform=A.transAxes,ha='left',va='top',fontsize=6)
# b: steps
dd,ks,ob,Bs,BB=slopes(s); h=pd.read_csv(G+'out/h6_null.tsv',sep='\t').set_index('quantity'); iv={k:q(BB[:,i]) for i,k in enumerate(ks)}
steps=[('Grown only, drawn at random\nfrom the world grown pool',h.value['planting at random from the global grown pool'],None,'#999999','D'),('Grown only, drawn by home temperature\nalone (within 2.5 °C class)',h.value['planting at random within home class'],None,'#999999','D'),
       ('Grown only',ob[ks.index('grown only')],iv['grown only'],CG,'^'),('All grown foreign species',ob[ks.index('all grown')],iv['all grown'],'#000000','v'),
       ('Recorded, if drawn among the grown\nby home temperature alone',h.value['established drawn among the grown of the region within home class'],None,'#999999','D'),
       ('Grown and recorded',ob[ks.index('grown and established')],iv['grown and established'],CE,'o'),('Native species',ob[ks.index('native')],iv['native'],CN,'s')]
for i,(lab,v,ci,c,m) in enumerate(steps):
    y=len(steps)-1-i
    if ci is not None: B.plot(ci,[y,y],color=c,lw=1.2)
    B.plot(v,y,m,color=c,ms=5,mfc=c if m in 'oDsv' else 'white')
B.axvline(ob[ks.index('native')],color=CN,lw=0.6,ls=':'); B.axvline(0,color='k',lw=0.4); B.set_yticks(range(len(steps))); B.set_yticklabels([x[0] for x in steps][::-1],fontsize=6); B.set_xlabel('Slope of form index on temperature'); B.set_title('b',loc='left',fontweight='bold'); B.set_ylim(-0.6,len(steps)-0.4)
pd.DataFrame([dict(step=l.replace('\n',' '),slope=v,lo_blocks=ci[0] if ci is not None else np.nan,hi_blocks=ci[1] if ci is not None else np.nan) for l,v,ci,c,m in steps]).assign(regions=len(dd)).to_csv(G+'out/fig_steps.tsv',sep='\t',index=False,float_format='%.4g')
# c: status continuum (GloNAF), same regions for all classes
gn=pd.read_parquet(G+'data/glonaf.parquet'); ga=set(open(G+'data/glonaf_areas.txt').read().split()); gs=gn.set_index(['taxon','area']).status
Q=P[P.area.isin(ga)].copy(); Q['gl']=gs.reindex(pd.MultiIndex.from_frame(Q[['taxon','area']])).values
st={'Grown; no record\nin either source':region_means(Q[(Q.est==0)&Q.gl.isna()],'fti'),'Introduced (WCVP),\nnot naturalised in GloNAF':region_means(Q[(Q.est==1)&Q.gl.isna()],'fti'),'Naturalised (GloNAF),\nnot invasive':region_means(Q[Q.gl=='Naturalized'],'fti'),'Invasive (GloNAF)':region_means(Q[Q.gl=='Invasive'],'fti',10),'Native species':native_means('fti')}
d3,k3,o3,B3,BB3=slopes(st); cols=[CG,'#56B4E9',CE,'#000000',CN]; mk=['^','o','o','o','s']
for i,k in enumerate(k3):
    y=len(k3)-1-i; C.plot(q(BB3[:,i]),[y,y],color=cols[i],lw=1.2); C.plot(o3[i],y,mk[i],color=cols[i],ms=5,mfc='white' if i==0 else cols[i])
C.axvline(o3[-1],color=CN,lw=0.6,ls=':'); C.set_yticks(range(len(k3))); C.set_yticklabels(k3[::-1],fontsize=6); C.set_xlabel('Slope of form index on temperature'); C.set_title('c',loc='left',fontweight='bold'); C.set_ylim(-0.6,len(k3)-0.4); C.text(0.98,0.03,f'{len(d3)} botanical countries',transform=C.transAxes,ha='right',fontsize=6); C.set_xlim(left=0)
pd.DataFrame([dict(status=k.replace('\n',' '),slope=o3[i],lo_blocks=q(BB3[:,i])[0],hi_blocks=q(BB3[:,i])[1],lo_regions=q(B3[:,i])[0],hi_regions=q(B3[:,i])[1]) for i,k in enumerate(k3)]).assign(regions=len(d3),blocks=d3.l2.nunique()).to_csv(G+'out/fig_status.tsv',sep='\t',index=False,float_format='%.4g')
# d: within species. Establishment against mismatch, species and region effects and the other two mismatches removed
R=W.prep(P); t=W.terms(R); g1=pd.factorize(R.taxon)[0]; g2=pd.factorize(R.area)[0]; M=W.demean2(np.column_stack([R.est.values,t['form'],t['home'],t['other']]),g1,g2); out=[]
for j,(nm,c,m,ls) in enumerate([('form',CE,'o','-'),('home',CN,'s',':')],start=1):
    oth=[k for k in (1,2,3) if k!=j]; Z=M[:,oth]; r=lambda v:v-Z@np.linalg.lstsq(Z,v,rcond=None)[0]; x=r(M[:,j])*5; y=r(M[:,0]); b=(x@y)/(x@x)
    bins=pd.qcut(x,15,labels=False); bx=pd.Series(x).groupby(bins).mean(); by=pd.Series(y).groupby(bins).mean()
    if nm=='form': continue
    Dx.plot(bx,100*by,m,color=c,ms=3.5,mfc=c if nm=='form' else 'white'); xr_=np.array([bx.min(),bx.max()]); Dx.plot(xr_,100*b*xr_,ls,color=c,lw=1.4,label=f'{100*b*5:+.1f} points per 5 °C')
    out+=[dict(term=nm,bin=i,mismatch_residual_C=a,establishment_residual_points=100*e) for i,(a,e) in enumerate(zip(bx,by))]
Dx.axhline(0,color='k',lw=0.4); Dx.set_xlabel('Difference to the native temperature (°C)'); Dx.set_ylabel('Share recorded as introduced (points)'); Dx.legend(frameon=False,fontsize=5.2,loc='lower left',handlelength=1.6,borderaxespad=0.2); Dx.set_ylim(-27,16); Dx.set_title('d',loc='left',fontweight='bold')
Dx.text(0.98,0.97,f'{R.taxon.nunique():,} species, {R.area.nunique()} countries\nmean share {100*R.est.mean():.0f}%',transform=Dx.transAxes,ha='right',va='top',fontsize=6)
pd.DataFrame(out).to_csv(G+'out/fig_within.tsv',sep='\t',index=False,float_format='%.4g')
fig.savefig(G+'fig_garden.pdf',dpi=600); fig.savefig(G+'fig_garden.png',dpi=300); print(open(G+'out/fig_status.tsv').read()); print(open(G+'out/fig_steps.tsv').read())
