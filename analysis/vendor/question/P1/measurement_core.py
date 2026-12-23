import numpy as np

def gate(s,cycle):
    threshold=.90 if cycle=='pooled' else .85
    return bool(s['R'] is not None and s['R']>=.70 and s['coverage'] is not None and s['coverage']>=threshold and s['valid_fraction'] is not None and s['valid_fraction']>=.90)

def change_quantiles(chunks):
    values=np.concatenate(chunks) if chunks else np.array([])
    values=values[np.isfinite(values)]
    return np.quantile(values,[.5,.95,1]).tolist() if len(values) else []

def features(share,m60):
    a,b=np.asarray(share,float),np.asarray(m60,float)
    if len(a)!=len(b) or len(a)<4 or not np.isfinite(a).all() or not np.isfinite(b).all():
        return np.array([np.nan,np.nan])
    if np.any((a<0)|(a>1)) or np.any(b<0):
        raise ValueError('invalid physical daily range')
    return np.array([a.mean(),np.log1p(np.std(b,ddof=1))])

def delete_days(share,m60):
    if len(share)!=len(m60):raise ValueError('unequal daily lengths')
    if len(share)<5:return np.empty((0,2))
    return np.stack([features(np.delete(share,i),np.delete(m60,i)) for i in range(len(share))])

def summary(full,weights,deletions):
    x,w=np.asarray(full,float),np.asarray(weights,float)
    if len(x)!=len(w) or len(x)!=len(deletions) or not np.isfinite(x).all() or not np.isfinite(w).all() or np.any(w<=0):raise ValueError('bad participants')
    valid=[len(a)>0 and np.isfinite(a).all() for a in deletions]
    nplan=sum(len(a) for a in deletions); nvalid=sum(np.isfinite(a).sum() for a in deletions)
    coverage=float(w[valid].sum()/w.sum()) if len(w) else None
    if not any(valid):return dict(R=None,coverage=coverage,attempted=nplan,valid=int(nvalid),valid_fraction=None if nplan==0 else nvalid/nplan,supported_n=0)
    xv,wv=x[valid],w[valid];wv=wv/wv.sum()
    variance=float(np.dot(wv,(xv-np.dot(wv,xv))**2))
    mse=float(sum(ww*np.mean((a-xx)**2) for xx,ww,a in zip(x,w/ w[valid].sum(),deletions) if len(a)>0 and np.isfinite(a).all()))
    return dict(R=None if variance<=1e-12 else 1-mse/variance,coverage=coverage,attempted=nplan,valid=int(nvalid),valid_fraction=None if nplan==0 else nvalid/nplan,supported_n=int(sum(valid)),mse=mse,variance=variance)
