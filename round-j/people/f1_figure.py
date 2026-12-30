"""Figure for A and B together: fig_people.pdf / .png, 183 mm wide. Colours Okabe-Ito blue and orange, markers differ in shape and fill (readable in grey)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P='/mnt/data1/leechuck/paper-j/people/'; plt.rcParams.update({'font.size':7,'font.family':'DejaVu Sans','axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6,'pdf.fonttype':42})
BL,OR,GR='#0072B2','#E69F00','#555555'; mm=1/25.4
fig=plt.figure(figsize=(183*mm,175*mm)); gs=fig.add_gridspec(2,2,left=0.14,right=0.985,top=0.96,bottom=0.17,wspace=0.5,hspace=0.62,width_ratios=[1,1.12])
NAME={'height':'Plant height','fruit_length':'Fruit length','petal_length':'Petal length','flower_diameter':'Flower diameter','leaf_length':'Leaf length','seed_length':'Seed length','n_flowers':'Flowers per inflorescence'}
def lab(ax,t): ax.text(-0.02,1.04,t,transform=ax.transAxes,fontsize=9,fontweight='bold',ha='right',va='bottom')
# a: use on size, before and after attention
ax=fig.add_subplot(gs[0,0]); a=pd.read_csv(P+'out/a1_attention.tsv',sep='\t'); tr=['height','fruit_length','petal_length','flower_diameter','leaf_length','seed_length']
for j,(test,col,mk,fc,nm) in enumerate([('a base (same species)',BL,'o',BL,'range, climate, life form, flora'),('a + all attention',OR,'s','white','+ specimens, photographs, Wikipedia,\n   year of description, DNA sequence')]):
    x=a[(a.test==test)&(a.outcome=='any use')].set_index('trait').loc[tr]; r=100*x.rel; se=100*x.rel/x.z; y=np.arange(len(tr))[::-1]+(0.16 if j==0 else -0.16)
    ax.errorbar(r,y,xerr=1.96*se,fmt=mk,color=col,mfc=fc,ms=4.5,lw=0.9,capsize=0,label=nm)
ax.axvline(0,color='k',lw=0.6); ax.set_yticks(np.arange(len(tr))[::-1]); ax.set_yticklabels([NAME[t] for t in tr]); ax.set_xlabel('Change in the chance of a recorded use\nper doubling of size (% of the mean rate)'); ax.legend(frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(0.42,-0.24),handletextpad=0.2,borderpad=0)
ax.spines[['top','right']].set_visible(False); ax.set_title('Used species are larger than unused congeners',fontsize=7.5,loc='left'); lab(ax,'a')
# b: organ x use, joint model
ax=fig.add_subplot(gs[0,1]); s=pd.read_csv(P+'out/a3_sharp.tsv',sep='\t'); s=s[s.test=='S5 joint model, 4 organs']; org=['height','leaf_length','fruit_length','petal_length']; uses=['human food','materials','fuel','environmental','medicine','poison','animal food','social']
UN={'human food':'Human food','materials':'Materials','fuel':'Fuel','environmental':'Environmental\n(incl. ornamental)','medicine':'Medicine','poison':'Poison','animal food':'Animal food','social':'Social'}
REL={('fruit_length','human food'),('height','materials'),('height','fuel'),('petal_length','environmental')}
for i,u in enumerate(uses):
    for j,o in enumerate(org):
        q=s[(s.outcome==u)&(s.trait==o)]
        if not len(q): continue
        z=float(q.z.iloc[0]); r=float(q.rel.iloc[0]); yy=len(uses)-1-i
        ax.scatter(j,yy,s=18+55*min(abs(z),6),marker='o' if z>0 else 'D',facecolor=(BL if z>0 else OR) if abs(z)>=2 else 'white',edgecolor=BL if z>0 else OR,lw=0.9,alpha=1 if abs(z)>=3 else 0.55,zorder=3)
        ax.text(j+0.33,yy,f'{100*r:+.0f}',va='center',ha='left',fontsize=5.8,color='k')
        if (o,u) in REL: ax.add_patch(plt.Rectangle((j-0.4,yy-0.46),1.02,0.92,fill=False,ec='k',lw=0.8,zorder=2))
ax.set_xticks(range(len(org))); ax.set_xticklabels(['Height','Leaf\nlength','Fruit\nlength','Petal\nlength']); ax.set_yticks(range(len(uses))); ax.set_yticklabels([UN[u] for u in uses][::-1]); ax.set_xlim(-0.6,len(org)-0.2); ax.set_ylim(-0.7,len(uses)-0.3)
ax.tick_params(length=0); ax.spines[['top','right','left','bottom']].set_visible(False); ax.set_title('Four organs in one model',fontsize=7.5,loc='left'); lab(ax,'b')
ax.text(1.0,-0.17,'number: change in % of the mean rate per doubling; symbol area grows with |z|;\ncircle: positive, diamond: negative; open: |z| < 2, pale: |z| < 3; box: organ expected to be used',transform=ax.transAxes,fontsize=5.6,ha='right',va='top')
# c: selfers against outcrossers (Grossenbacher clades), our petal length and our ranges
ax=fig.add_subplot(gs[1,0]); g=pd.read_csv(P+'out/b1_gross.tsv',sep='\t').set_index('test'); items=[('(a) petal length (doublings), selfer minus outcrosser','Petal length'),('(a) height (comparison)','Plant height'),('(b) log2 countries, selfer minus outcrosser','Native countries'),('(b) log2 summed area','Area of native\ncountries')]
for i,(k,nm) in enumerate(items):
    bb=g.loc[k,'b']; se=bb/g.loc[k,'z']; yy=len(items)-1-i; ax.errorbar(bb,yy,xerr=1.96*abs(se),fmt='o' if i<2 else 's',color=BL if i<2 else OR,ms=5,lw=0.9); ax.text(2.2,yy,f"n = {int(g.loc[k,'n'])}",fontsize=6,va='center',ha='right',color=GR)
ax.axvline(0,color='k',lw=0.6); ax.set_yticks(range(len(items))); ax.set_yticklabels([n for _,n in items][::-1]); ax.set_xlim(-1.4,2.25); ax.set_ylim(-0.6,len(items)-0.4)
ax.set_xlabel('Selfing minus outcrossing species of a clade (doublings)'); ax.spines[['top','right']].set_visible(False); ax.set_title('Known selfers: smaller petals, wider ranges',fontsize=7.5,loc='left'); lab(ax,'c')
# d: range on petal length: all, annual, not annual; three estimators
ax=fig.add_subplot(gs[1,1]); an=pd.read_csv(P+'out/b7_annuals.tsv',sep='\t').set_index('test'); w=pd.read_csv(P+'out/b0_widening.tsv',sep='\t'); w=w[w.trait=='petal_length'].set_index('test'); ph=pd.read_csv(P+'out/p1_phylo.tsv',sep='\t'); ph=ph[ph.pairs_set=='pairs within a genus'].set_index('test')
G=[('All species',[(w.loc['species value (as in the table)','b'],w.loc['species value (as in the table)','se']),(w.loc['printed high','b'],w.loc['printed high','se']),(ph.loc['range (log2 countries) on petal_length','b'],ph.loc['range (log2 countries) on petal_length','b']/ph.loc['range (log2 countries) on petal_length','z'])]),
   ('Annuals',[(an.loc['WCVP annuals: log2 countries on petal length','b'],an.loc['WCVP annuals: log2 countries on petal length','se']),(an.loc['WCVP annuals: log2 countries on printed high petal length','b'],an.loc['WCVP annuals: log2 countries on printed high petal length','se']),(ph.loc['range on petal_length, WCVP annuals','b'],ph.loc['range on petal_length, WCVP annuals','b']/ph.loc['range on petal_length, WCVP annuals','z'])]),
   ('Perennials and\nwoody plants',[(an.loc['not annual: log2 countries on petal length','b'],an.loc['not annual: log2 countries on petal length','se']),(an.loc['not annual: log2 countries on printed high petal length','b'],an.loc['not annual: log2 countries on printed high petal length','se']),(ph.loc['range on petal_length, not annual','b'],ph.loc['range on petal_length, not annual','b']/ph.loc['range on petal_length, not annual','z'])])]
ST=[('o',BL,BL,'species value, within genus'),('s',OR,'white','largest printed value (cautious), within genus'),('^',GR,GR,'independent pairs on the tree')]
for i,(nm,vals) in enumerate(G):
    for j,(bb,se) in enumerate(vals):
        yy=len(G)-1-i+0.24-0.24*j; pc=lambda v:100*(2**v-1); ax.errorbar(pc(bb),yy,xerr=[[pc(bb)-pc(bb-1.96*abs(se))],[pc(bb+1.96*abs(se))-pc(bb)]],fmt=ST[j][0],color=ST[j][1],mfc=ST[j][2],ms=4.5,lw=0.9,label=ST[j][3] if i==0 else None)
ax.axvline(0,color='k',lw=0.6); ax.set_yticks(range(len(G))); ax.set_yticklabels([n for n,_ in G][::-1]); ax.set_ylim(-0.6,len(G)-0.3); ax.set_xlabel('Change in the number of native botanical countries\nper doubling of petal length (%)')
ax.legend(frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(0.45,-0.26),handletextpad=0.2,borderpad=0); ax.spines[['top','right']].set_visible(False); ax.set_title('Larger flowers, smaller ranges: in annuals only',fontsize=7.5,loc='left'); lab(ax,'d')
fig.savefig(P+'fig_people.pdf'); fig.savefig(P+'fig_people.png',dpi=300); print('ok')
