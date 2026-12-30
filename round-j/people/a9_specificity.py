"""A3 follow-up (contrast fixed in hypotheses as 'relevant' against 'irrelevant' organs; the formal test of the difference was added after the joint table was seen):
joint model of four organs; effect of the organ expected to be used minus the mean effect of the other three, cluster-robust. -> out/a9_specificity.tsv"""
import numpy as np, pandas as pd, lib
from lib import *
b=load(); C=controls(b); l2=lambda s:np.log2(s+1)
ATT=pd.DataFrame({'spec':l2(b.n_spec),'spec2':l2(b.n_spec)**2,'photo':l2(b.n_photo),'photo2':l2(b.n_photo)**2,'wiki':l2(b.n_wiki),'year':b.year0,'seq':b.seq}); CA=pd.concat([C,ATT],axis=1)
org=['height','leaf_length','fruit_length','petal_length']; J=pd.DataFrame({v:b[v]/L2 for v in org}); rows=[]
for o,col,rel in [('human food','u_HF','fruit_length'),('materials','u_MA','height'),('fuel','u_FU','height'),('environmental (incl. ornamental)','u_EU','petal_length'),('medicine','u_ME',None),('poison','u_PO',None),('any use','use',None)]:
    for tag,c in [('base',C),('+ attention',CA)]:
        r=fit(b,b[col],J,c); be,V,mu=lib.LAST_BETA/lib.LAST_MEAN,lib.LAST_V/lib.LAST_MEAN**2,lib.LAST_MEAN
        if rel:
            w=np.array([1.0 if v==rel else -1/3 for v in org]); d=w@be; se=np.sqrt(w@V@w); rows.append(dict(use=o,model=tag,contrast=f'{rel} minus mean of the other three',n=r[0][1],diff_rel=d,z=d/se))
        else:
            # is any organ different from the others? Wald test of equality of the four relative effects
            Cm=np.array([[1,-1,0,0],[0,1,-1,0],[0,0,1,-1]],float); d=Cm@be; W=float(d@np.linalg.solve(Cm@V@Cm.T,d)); from scipy import stats
            rows.append(dict(use=o,model=tag,contrast='equality of the four organ effects (Wald chi2, 3 df; z column = p)',n=r[0][1],diff_rel=W,z=stats.chi2.sf(W,3)))
            w=np.ones(4)/4; d=w@be; se=np.sqrt(w@V@w); rows.append(dict(use=o,model=tag,contrast='mean effect of the four organs',n=r[0][1],diff_rel=d,z=d/se))
r=pd.DataFrame(rows); r.to_csv(P+'out/a9_specificity.tsv',sep='\t',index=False,float_format='%.4g'); pd.set_option('display.width',200); print(r.round(3).to_string())
