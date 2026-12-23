"""Independent aggregate audit. Standard-library only; never reads individual data."""
import csv, json, math
from pathlib import Path
ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'results' if (ROOT / 'results').exists() else ROOT

def rows(name, original=False):
    directory=DATA
    if not original and name.startswith('MI_') and (DATA/'MI_scale_corrected'/name).exists():directory=DATA/'MI_scale_corrected'
    with (directory / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def betacf(a,b,x):
    qab=a+b; qap=a+1; qam=a-1; c=1.; d=1-qab*x/qap
    d=1/max(abs(d),1e-300)*(1 if d>=0 else -1); h=d
    for m in range(1,10001):
        aa=m*(b-m)*x/((qam+2*m)*(a+2*m))
        d=1+aa*d; d=d if abs(d)>1e-300 else 1e-300
        c=1+aa/c; c=c if abs(c)>1e-300 else 1e-300
        d=1/d; h*=d*c
        aa=-(a+m)*(qab+m)*x/((a+2*m)*(qap+2*m))
        d=1+aa*d; d=d if abs(d)>1e-300 else 1e-300
        c=1+aa/c; c=c if abs(c)>1e-300 else 1e-300
        d=1/d; delta=d*c; h*=delta
        if abs(delta-1)<3e-14:return h
    raise AssertionError('Incomplete beta did not converge')

def ibeta(a,b,x):
    if x<=0:return 0.
    if x>=1:return 1.
    bt=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    return bt*betacf(a,b,x)/a if x<(a+1)/(a+b+2) else 1-bt*betacf(b,a,1-x)/b

def tp(t,df):return ibeta(df/2,.5,df/(df+t*t))
def holm(ps):
    order=sorted(range(len(ps)),key=ps.__getitem__);out=[0.]*len(ps);last=0.
    for k,i in enumerate(order):
        last=max(last,min(1.,(len(ps)-k)*ps[i]));out[i]=last
    return out

def close(a,b,tol=1e-9):
    assert abs(a-b)<tol,(a,b,abs(a-b))

errors=[];checked=[]
for name,col in [('quantile_coefficients.csv','p_holm6'),('quantile_heterogeneity.csv','p_holm2'),('MI_quantile_coefficients.csv','p_holm6'),('MI_quantile_heterogeneity.csv','p_holm2')]:
    if not (DATA/name).exists():continue
    rr=rows(name)
    for scenario in sorted(set(r['scenario'] for r in rr)):
        group=[r for r in rr if r['scenario']==scenario]
        hh=holm([float(r['p_raw']) for r in group])
        for r,h in zip(group,hh):
            close(h,float(r[col])); e=abs(tp(float(r['estimate'])/float(r['se']),float(r['df']))-float(r['p_raw']))
            assert e<1e-9;e2=abs((float(r['lower_95'])+float(r['upper_95']))/2-float(r['estimate']));assert e2<1e-9
            errors.append(e)
        checked.append(name+':'+scenario)

co=rows('quantile_coefficients.csv');ct=rows('quantile_heterogeneity.csv')
covchecked=[]
for scenario in ['primary','wear_normalized']:
    name='covariance_'+scenario+'.csv'
    if not (DATA/name).exists():continue
    cv=rows(name); keys=[r['coefficient'] for r in cv]; V={r['coefficient']:{k:float(r[k]) for k in keys} for r in cv}
    for r in [r for r in co if r['scenario']==scenario]:
        k=r['term']+'@'+str(float(r['tau']));close(math.sqrt(V[k][k]),float(r['se']))
    for r in [r for r in ct if r['scenario']==scenario]:
        a=r['term']+'@0.75';b=r['term']+'@0.25';var=V[a][a]+V[b][b]-2*V[a][b]
        close(math.sqrt(var),float(r['se']))
        slopes={float(z['tau']):float(z['estimate']) for z in co if z['scenario']==scenario and z['term']==r['term']}
        close(slopes[.75]-slopes[.25],float(r['estimate']))
    covchecked.append(scenario)

mi_checked=[]
if (DATA/'MI_covariance_T.csv').exists():
    matrices={}
    for label in ['U','B','T']:
        rr=rows('MI_covariance_'+label+'.csv');ks=[r['coefficient'] for r in rr]
        matrices[label]={r['coefficient']:{k:float(r[k]) for k in ks} for r in rr}
    U,B,T=(matrices[k] for k in ['U','B','T'])
    if (DATA/'SUBSET_SCALE_CORRECTION.csv').exists():
        scale=rows('SUBSET_SCALE_CORRECTION.csv')[0];full=rows('design_audit.csv')[0]
        close(float(full['scale']),1/998);close(float(scale['corrected_scale']),1/398)
        factor=(998/398)/(999/399);close(float(scale['covariance_multiplier']),factor)
        oldU=rows('MI_covariance_U.csv',original=True);oldB=rows('MI_covariance_B.csv',original=True)
        for u,b in zip(oldU,oldB):
            key=u['coefficient']
            for k in ks:close(U[key][k],float(u[k])*factor);close(B[key][k],float(b[k]))
        oldco=rows('MI_quantile_coefficients.csv',original=True)
        for a,b in zip(rows('MI_quantile_coefficients.csv'),oldco):close(float(a['estimate']),float(b['estimate']))
        checked.append('metadata-derived scale correction: factor '+str(factor))
    for a in ks:
        for b in ks:
            close(T[a][b],U[a][b]+1.025*B[a][b]);close(T[a][b],T[b][a])
    for name,contrast in [('MI_quantile_coefficients.csv',False),('MI_quantile_heterogeneity.csv',True)]:
        for r in rows(name):
            if contrast:
                a=r['term']+'@0.75';b=r['term']+'@0.25'
                u=U[a][a]+U[b][b]-2*U[a][b];bb=B[a][a]+B[b][b]-2*B[a][b]
            else:
                a=r['term']+'@'+str(float(r['tau']));u=U[a][a];bb=B[a][a]
            total=u+1.025*bb;lam=1.025*bb/total
            old=math.inf if lam<1e-14 else 39/lam**2;observed=12/14*11*(1-lam);df=1/(1/old+1/observed)
            close(math.sqrt(total),float(r['se']));close(lam,float(r['missing_information']));close(df,float(r['df']));close(u,float(r['within_variance']));close(bb,float(r['between_variance']))
    mi_checked=['authoritative corrected MI directory','T=U+1.025B all36cells','cross-tau contrasts','scalar Barnard-Rubin df','within/between variances','lambda']
    mirows=rows('MI_model_audit.csv');assert len(mirows)==40
    assert all(int(r['replicates_success'])==399 and int(r['n'])==1628 and int(r['rank'])==22 and int(r['df'])==11 for r in mirows)
    assert len(list(DATA.glob('replicate_audit_MI_*.csv')))==40
    for path in DATA.glob('replicate_audit_*.csv'):
        rr=rows(path.name);expected=399 if 'MI_' in path.name else 999
        assert len(rr)==expected and all(r['ok']=='TRUE' for r in rr)
    mc=rows('bootstrap_MC_stability_corrected.csv');assert len(mc)==24 and all(r['flag']=='FALSE' for r in mc)
    checked.append('corrected first399/first499 MC screens')

figure_checked=[]
for name,resultnames,keycols in [('quantile_coefficients.csv',['quantile_coefficients.csv','MI_quantile_coefficients.csv'],['scenario','term','tau']),('quantile_heterogeneity.csv',['quantile_heterogeneity.csv','MI_quantile_heterogeneity.csv'],['scenario','term'])]:
    file=ROOT/'figure_sources'/name
    if not file.exists():continue
    with file.open(encoding='utf-8-sig',newline='') as f: source=list(csv.DictReader(f))
    original=[r for nm in resultnames for r in rows(nm)]
    lookup={tuple(r[k] for k in keycols):r for r in original};assert len(source)==len(original)
    for r in source:
        z=lookup[tuple(r[k] for k in keycols)]
        for col in ['estimate','se','lower_95','upper_95','p_raw']:close(float(r[col]),float(z[col]))
    figure_checked.append(name)

out={'status':'PASS','checks':checked,'max_t_two_sided_p_difference':max(errors),'covariance_contrast_checks':covchecked,'MI_checks':mi_checked,'figure_source_checks':figure_checked,'boundary':'Aggregate independent audit; no raw-data reanalysis. Replicate fitting is checked from retained audit records, not independently rerun.'}
print(json.dumps(out,indent=2))
(ROOT/'INDEPENDENT_NUMERIC_AUDIT.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
