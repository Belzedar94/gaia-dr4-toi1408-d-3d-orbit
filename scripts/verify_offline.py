"""TOI-1408 d v3 | Offline reduction, orbit tests and conditional inference.

All random streams are local. Replays take only this file and data/. Catalog
derivatives never enter the likelihood. Fit functions have no access to truth.
"""
from pathlib import Path
from types import SimpleNamespace as NS
from concurrent.futures import ProcessPoolExecutor
import argparse
import csv
import json
import ast
import hashlib
import platform
import re
import math
import importlib.metadata as md
import numpy as np
from scipy import optimize as opt
from scipy.special import logsumexp
from scipy.stats import qmc, beta
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

PI = np.pi
TAU = 2*PI
WORKERS = 9
JUP = 1047.5655
AUYR = 4740.470463533349
JD0 = 2451545.0 + 17.5*365.25
AO = (2459830.5-JD0)/365.25
TARGET = '2275130045974715904'
HD = '1779546757669063552'
EPOCHS = np.array([2024.45, 2026.99, 2027.50, 2028.00])
OSC = np.array([4.42587, 2.16640, 2458740.8581, 2458739.847, 82.4, 82.6])
HYP = np.array([4.424703, 2.19592, 2458740.8584, 2458739.845, 82.4, 82.6])
HERR = np.array([.000001, .00002, .0002, .002, .2, .3])
# Coordinates are log P, log primary semimajor axis, e, omega*, M0, node, cos i.
def check(ok, why):
    if not ok:
        raise ValueError(why)

def reject(x):
    raise ValueError('Nonfinite constant '+str(x))

def unique(pairs):
    check(len(dict(pairs)) == len(pairs), 'duplicate JSON key')
    return dict(pairs)

def load(f):
    return json.loads(f.read_text('utf8'), parse_constant=reject, object_pairs_hook=unique)

def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def dump(f, obj):
    def normal(x):
        if isinstance(x, np.ndarray):
            return x.tolist()
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(type(x))
    f.write_text(json.dumps(obj, default=normal, sort_keys=True, indent=2,
                            allow_nan=False)+'\n', encoding='utf8', newline='\n')
    load(f)

def rows(f):
    with f.open(encoding='utf-8-sig',newline='') as h:
        return list(csv.DictReader(h))

def table(f, data):
    with f.open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in data for k in r)),
                         lineterminator='\n')
        w.writeheader()
        w.writerows(data)

def tdb(j):
    # IAU 2006 B3 linear TCB -> TDB. All input dates here are already barycentric.
    return j - 1.550519768e-8*(j-2443144.5003725) - 6.55e-5/86400

def read_rv(d, out):
    src=d/'korth2024_toi1408_rvs.mrt'
    lines=src.read_text('utf8').splitlines()
    start=lines.index('Notes:')+2
    check(set(lines[start-1])=={'-'}, 'MRT header')
    obs=[]
    for n,line in enumerate(lines[start:],start+1):
        if not line.strip():
            continue
        t,v,err,label=line.split(maxsplit=3)
        check(label.strip() and float(err)>0, f'bad MRT row {n}')
        obs.append(dict(series=label.strip(),BJD_TDB=t,rv_ms=float(v),sigma_ms=float(err),
                        source_line=n,source='Korth',exclusion='',transit_id=''))
    check(len(obs)==len({(r['BJD_TDB'],r['series']) for r in obs})==520,'MRT count')
    check(max(float(r['BJD_TDB']) for r in obs)==2460480.62579708, 'late end')
    # Verify both columns and the authors' footnote directly against the TeX.
    fg=rows(d/'galazutdinov2023_fforest.csv')
    raw=[]
    for l in (d/'fforest_table_excerpt.tex').read_text('utf8').splitlines()[2:12]:
        cells=l.replace('\\\\','').split('&')
        for k in (0,2):
            if cells[k].strip():
                value,err=cells[k+1].split(r'$\pm$')
                raw.append((float(cells[k])+2450000,float(value),float(err.split('$')[0]),int('*' in err)))
    check(len(fg)==len(raw)==19,'FFOREST count')
    for n,(r,q) in enumerate(zip(fg,sorted(raw)),2):
        check(tuple(map(float,r.values()))==q,'FFOREST transcription')
        obs.append(dict(series='FFOREST',BJD_TDB=r['BJD'],rv_ms=q[1],sigma_ms=q[2],
                        source_line=n,source='Galazutdinov',transit_id='',
                        exclusion='author-marked in transit' if q[3] else ''))
    check([r['BJD_TDB'] for r in obs if r['exclusion']]==['2459798.36145'],'transit')
    for n,r in enumerate(rows(d/'gaia_dr4_epoch_rvs_toi1408.csv'),2):
        check(r['source_id']==TARGET,'RVS target')
        obs.append(dict(series='RVS',BJD_TDB=tdb(2455197.5+float(r['obs_time_rv'])),
                        rv_ms=float(r['radial_velocity'])*1000,sigma_ms=float(r['radial_velocity_error'])*1000,
                        source_line=n,source='ESA',transit_id=r['transit_id'],outlier_status=r['outlier_status'],
                        exclusion='' if r['rv_validity_flag']=='true' else 'rv_validity_flag=false code '+r['rv_invalid_reason']))
    summary=[]
    for s in sorted({r['series'] for r in obs}):
        rr=[r for r in obs if r['series']==s]
        good=[r for r in rr if not r['exclusion']]
        bad=[r for r in rr if r['exclusion']]
        check(len(rr)==len(good)+len(bad),'row accounting')
        summary.append(dict(series=s,raw_rows=len(rr),used_rows=len(good),excluded_rows=len(bad),
                            min_BJD=min(float(r['BJD_TDB']) for r in good),
                            max_BJD=max(float(r['BJD_TDB']) for r in good),
                            restored_vs_R1=sum(float(r['BJD_TDB'])>=2460000 for r in good if r['source']=='Korth'),
                            reason=' | '.join(f"{r['BJD_TDB']} {r['exclusion']}" for r in bad) or 'none',
                            scope='sensitivity only' if s=='FFOREST' else 'joint'))
    check({s['series']:s['restored_vs_R1'] for s in summary if s['restored_vs_R1']}==
          {'TRES':5,'McD HJST':29,'HARPS-N':32,'SOFIE':1},'lost rows')
    check(len(summary)==13 and len(obs)==575,'series count')
    table(out/'rv_reconciliation.csv',summary)
    table(out/'rv_ledger.csv',obs)
    good=[r for r in obs if not r['exclusion']]
    t,y,e=np.array([[float(r[k]) for k in ['BJD_TDB','rv_ms','sigma_ms']] for r in good]).T
    s=np.array([r['series'] for r in good])
    check(len(np.unique(t[s=='RVS']))==sum(s=='RVS')==34 and np.isfinite(t+y+e).all(),'RVS')
    return NS(t=t,y=y,e=e,s=s,status=np.array([int(r.get('outlier_status',0)) for r in good]))

def tres(d,rv,out):
    """Differential check adapted from the R1 order-shift experiment."""
    from astropy.io import fits
    scans=[]
    for rec in rows(d/'tres_files.csv'):
        f=d/'tres'/rec['spectrum']
        check(sha(f)==rec['sha256'],'TRES file')
        data,h=fits.getdata(f,header=True)
        wat=''.join(h[k].ljust(68) for k in h if k.startswith('WAT2_'))
        sol=[np.fromstring(z,sep=' ') for z in re.findall('"([^"]+)"',wat)]
        check(len(sol)==len(data) and all(j[11]==2 and j[12]==5 and j[6]==0 for j in sol),'WAT2')
        wav=np.stack([np.polynomial.legendre.legval(np.linspace(-1,1,data.shape[-1]),j[15:]) for j in sol])
        scans.append((h['WS_BJD'],h['BCV'],wav,data.astype(float)))
    time,bcv,wav,flux=map(np.asarray,zip(*scans))
    ix=np.flatnonzero(rv.s=='TRES')
    ix=ix[np.argsort(rv.t[ix])]
    check(len(ix)==18 and np.max(abs(rv.t[ix]-time))<1e-7,'TRES dates')
    local,info=[],[]
    for j in np.flatnonzero((wav[0,:,1150]>4200)&(wav[0,:,1150]<6200)):
        wl=wav[:,j]
        y=flux[:,j]
        w=np.log(wl)*299792.458+bcv[:,None]
        yy=np.clip(y/np.maximum(gaussian_filter1d(y,30.,axis=1),1)-1,-.9,.35)
        mid=wl[0,140:-140]
        u=w[0,140:-140][(mid<5865)|(mid>5910)]
        Y=np.stack([CubicSpline(x,g)(u) for x,g in zip(w,yy)])
        tpl=CubicSpline(u,gaussian_filter1d(Y[-5:].mean(axis=0),1.2))
        dv=np.zeros(len(Y))
        for _ in range(4):
            for i,sp in enumerate(Y):
                xr=u-dv[i]
                mat=np.column_stack([np.ones(len(u)),tpl(xr),-tpl(xr,1)])
                err=mat@np.linalg.lstsq(mat,sp,rcond=None)[0]-sp
                m=abs(err)<4*np.std(err)
                co=np.linalg.lstsq(mat[m],sp[m],rcond=None)[0]
                dv[i]+=co[2]/co[1]
        local.append(dv*1000)
        info.append(np.sum(tpl(u,1)**2)*np.minimum(1200,np.median(y,axis=1)))
    v,w=map(np.array,(local,info))
    shift=np.average(v,axis=0,weights=w)
    shift-=shift[-5:].mean()
    pub=rv.y[ix]-rv.y[ix[-5:]].mean()
    diff=shift-pub
    table(out/'tres_calibration.csv',[dict(BJD=t,series='2020 (Dec 2019 UT)' if i<2 else '2021-2024',
          published_rel_June_ms=pub[i],orders_rel_June_ms=shift[i],difference_ms=diff[i]) for i,t in enumerate(time)])
    return dict(orders=len(v),epochs=len(time),gap_d=time[2]-time[1],r=np.corrcoef(shift,pub)[0,1],
                pair_measured=shift[0]-shift[1],pair_published=pub[0]-pub[1],
                early_bias=diff[:2].mean(),mid_bias=diff[2:-5].mean())

def iad(f,sid):
    points=[]
    for k,r in enumerate(rows(f)):
        check(r['source_id']==sid,'IAD ID')
        cols=[r[field][1:-1].replace(' ','').split(',') for field in
              'used_by_agis_al obs_time_tcb scan_pos_angle centroid_pos_al centroid_pos_error_al'.split()]
        for j,(ok,t,a,y,err) in enumerate(zip(*cols,strict=True)):
            if ok=='true':
                check(1<=j<=9,'AF selection')
                points.append((k,(int(t)+float(r['obs_time_bary_corr']))/31557600e9-7.5,
                          np.deg2rad(float(a)),float(y),float(err),float(r['parallax_factor_al'])))
    k,t,psi,y,e,pf=np.array(points).T
    s,c=np.sin(psi),np.cos(psi)
    X=np.column_stack([s,c,pf,t*s,t*c,t*t*s/2,t*t*c/2,t**3*s/6,t**3*c/6])
    g=np.unique(k,return_inverse=True)[1]
    return NS(X=X,y=y,e=e,g=g,s=s,c=c,t=t,yr=(tdb(JD0+t*365.25)-JD0)/365.25)

def ls(a,n,mask=slice(None)):
    m=a.X[mask,:n]/a.e[mask,None]
    z=a.y[mask]/a.e[mask]
    co=np.linalg.lstsq(m,z,rcond=None)[0]
    r=z-m@co
    return NS(chi=r@r,b=co,res=r,V=np.linalg.inv(m.T@m),Z=m)

def curvature(d,out,a):
    h=iad(d/'gaia_dr4_epoch_astrometry_hd209458_cal.csv',HD)
    cat=rows(d/'gaia_dr4_source_hd209458_cal.csv')[0]
    ctrl=ls(h,5)
    delta=ctrl.b[2:]-[float(cat[k]) for k in ('parallax','pmra','pmdec')]
    check(cat['source_id']==HD and len(h.t)==616 and max(abs(delta))<.0003 and
          abs(ctrl.chi-float(cat['astrometric_chi2_al']))<.02,'HD 209458 sign and units')
    check(len(a.t)==700 and a.g.max()==78,'AL count')
    n=79
    f,u,v=[ls(a,j) for j in (5,7,9)]
    gain=f.chi-u.chi
    score=np.stack([u.Z[a.g==j].T@u.res[a.g==j] for j in range(n)])
    V=u.V@score.T@score@u.V*n/(n-1)*699/693
    radius=lambda C: np.sqrt(u.b[5:]@np.linalg.solve(C[5:,5:],u.b[5:]))
    check(abs(radius(u.V)**2-gain)<1e-6 and abs(gain-406.425366)<1e-5,'curvature')
    loo=[]
    for j in range(n):
        k=a.g!=j
        co=[ls(a,p,k) for p in (5,7)]
        ch=[np.sum(((a.y[~k]-a.X[~k,:len(x.b)]@x.b)/a.e[~k])**2) for x in co]
        loo.append(dict(index=j,retained_gain=co[0].chi-co[1].chi,held_gain=ch[0]-ch[1]))
    table(out/'al_leave_transit_out.csv',loo)
    controls=[]
    for row in rows(d/'null_controls_catalog.csv'):
        sid=row['source_id']
        t=iad(d/'null_controls_iad'/('iad_'+sid+'.csv'),sid)
        controls.append(dict(source_id=sid,n=len(t.t),transits=t.g.max()+1,
                             gain=ls(t,5).chi-ls(t,7).chi))
    check(len(controls)==16 and sum(c['n'] for c in controls)==10175,'controls')
    table(out/'empirical_null_controls.csv',controls)
    signs=np.random.default_rng(1508).choice([-1.,1.],size=(500,n))
    Q=np.linalg.qr(u.Z)[0][:,5:]
    boot=np.sum(((signs[:,a.g]*v.res)@Q)**2,axis=1)
    emp=np.array([c['gain'] for c in controls])
    table(out/'block_null.csv',[dict(trial=j,gain=x) for j,x in enumerate(boot)])
    return dict(hd209458=dict(n=len(h.t),chi=ctrl.chi,parallax_pm=ctrl.b[2:],minus_catalog=delta),
          n=len(a.t),transits=n,chi5=f.chi,chi7=u.chi,chi9=v.chi,acc=u.b[5:],cov=u.V[5:,5:],
          sandwich=V[5:,5:],delta_chi2=gain,wald=radius(u.V),cluster_wald=radius(V),
          loo_min=min(r['retained_gain'] for r in loo),held_wins=sum(r['held_gain']>0 for r in loo),
          field_max=max(emp),field_ge=int(sum(emp>=gain)),boot_max=max(boot),boot_ge=int(sum(boot>=gain)))


# Block Gaussian model. Whitening is exact for D + tau^2 11' in each block.
from scipy.sparse import csr_matrix

def inner(t,h=HYP,ttv=(0.,0.)):
    pb,pc,tb,tc,ib,ic=h
    # Optional 138 d timing displacement in quadrature, with anti-phased planets.
    wave=TAU*(t-2458739.84)/138
    u=ttv[0]*np.sin(wave)+ttv[1]*np.cos(wave)
    b=TAU*(t-tb+8/1440*u)/pb
    c=TAU*(t-tc-8/24*u)/pc
    sb=np.sin(np.deg2rad(ib))/np.sin(np.deg2rad(HYP[4]))
    sc=np.sin(np.deg2rad(ic))/np.sin(np.deg2rad(HYP[5]))
    return np.column_stack([-np.sin(b)*sb,np.cos(b)*sb,np.sin(2*b)*sb,np.cos(2*b)*sb,
                            -np.sin(c)*sc,np.cos(c)*sc])

def dataset(a,rv,rvs=True,ff=False,split=False,drop=False,white=False,status=False,
            hold=False,free=False,h=HYP):
    early=(rv.s=='TRES')&(rv.t<2459000)
    take=((rv.s!='RVS')|rvs)&((rv.s!='FFOREST')|ff)&(~early| (not drop))
    if status:
        take &= rv.status==0
    if hold:
        take &= rv.t<2460000
    s,t,y,e=[v[take] for v in (rv.s,rv.t,rv.y,rv.e)]
    labels,ix=np.unique(s,return_inverse=True)
    offsets=np.eye(len(labels))[ix]
    if split:
        offsets=np.column_stack([offsets,early[take]])
    # Independent random night within each RV label. RVS epochs are singletons.
    ng=np.unique(ix*10000000+np.floor(t).astype(int),return_inverse=True)[1]
    ar=np.zeros_like(a.e) if white else np.full_like(a.e,.20)
    rr=np.where((s=='RVS')|white,0.,.45)
    return NS(a=a,t=t,s=s,y=y,e=e,ix=ix,labels=labels,split=split,offsets=offsets,
              yr=(t-JD0)/365.25,g=ng,red=rr,ared=ar,free=free,h=h,
              et=np.r_[a.yr,(t-JD0)/365.25],na=len(a.t))

def noisegrid(z):
    # Independent grid in each scale, with a log-flat finite reference measure.
    err=np.r_[z.a.e,z.e]
    ix=np.r_[np.zeros(z.na,int),z.ix+1]
    groups=np.r_[z.a.g,z.g+z.a.g.max()+1]
    frac=np.r_[z.ared,z.red]
    tol=np.array([.002]+[8 if s=='RVS' else 1.5 for s in z.labels])
    high=np.array([.30]+[1200 if s=='RVS' else 400 for s in z.labels])
    levels=np.geomspace(tol,high,55)
    j=levels[:,ix]
    inv=1/(err**2+j**2*(1-frac))
    group,first=np.unique(groups,return_index=True)
    G=csr_matrix((np.ones(len(ix)),(groups,np.arange(len(ix)))))
    var=(j*j*frac)[:,first]
    den=1+(G@inv.T).T*var
    S=csr_matrix((np.ones(len(ix)),(ix,np.arange(len(ix)))))
    T=csr_matrix((np.ones(len(group)),(ix[first],group)))
    ld=(S@(-np.log(inv)).T+T@np.log(den).T).T
    def costs(raw):
        b=inv*raw
        return .5*(ld+(S@(b*raw).T-T@(((G@b.T).T**2)*(var/den)).T).T)
    return NS(levels=levels,costs=costs)

def whiten(e,j,frac,g):
    v=e*e+(1-frac)*j*j
    inv=1/np.sqrt(v)
    var=j*j*frac
    _,ii=np.unique(g,return_index=True)
    norm=np.bincount(g,weights=inv*inv)
    fac=1+norm*var[ii]
    adj=((1/np.sqrt(fac)-1)/norm)[g]
    ids=np.arange(len(g))
    G=csr_matrix((inv,(g,ids)))
    # W = (I + D^(-1/2) U U' D^(-1/2))^(-1/2) D^(-1/2)

    R=(G.T@G).tocoo()
    W=csr_matrix((np.r_[inv,R.data*adj[R.row]*inv[R.col]],
                  (np.r_[ids,R.row],np.r_[ids,R.col])),shape=(len(g),len(g)))
    return W,.5*(np.log(v).sum()+np.log(fac).sum())

def model(z,noise,h=None,ttv=(0.,0.),rival=0):
    """Eliminate offsets, inner coefficients and the four linear sky columns.

    Keep the parallax column separate. Its coefficient also scales the orbit.
    """
    a=z.a
    Wa,da=whiten(a.e,noise[0],z.ared,a.g)
    Wr,dr=whiten(z.e,noise[1:][z.ix],z.red,z.g)
    sky=a.X[:,[0,1,3,4]]
    X=np.column_stack([z.offsets,inner(z.t,z.h if h is None else h,ttv)])
    if rival>=2:
        sky=np.column_stack([sky,a.X[:,5:7 if rival==2 else 9]])
        X=np.column_stack([X]+[(z.yr-4)**p for p in range(1,rival+1)])
    D=np.zeros((6,X.shape[1]))
    D[:,z.offsets.shape[1]:z.offsets.shape[1]+6]=np.diag(1/np.array([35.,16.,12.,12.,5.,5.]))
    if z.free:
        D[:]=0
    prior=D[:,z.offsets.shape[1]:z.offsets.shape[1]+6]@np.array([192.,0,0,0,2.45,0])
    A=Wa@sky
    B=np.vstack([Wr@X,D])
    qa,ra=np.linalg.qr(A)
    qr,rr=np.linalg.qr(B)
    la=np.linalg.inv(ra)@qa.T
    lr=np.linalg.inv(rr)@qr.T
    wy=Wa@a.y
    wr=np.r_[Wr@z.y,prior]
    ay=wy-qa@(qa.T@wy)
    ry=wr-qr@(qr.T@wr)
    pf=Wa@a.X[:,2]
    pf-=qa@(qa.T@pf)
    ndet=np.log(abs(np.diag(ra))).sum()+np.log(abs(np.diag(rr))).sum()
    return NS(z=z,Wa=Wa,Wr=Wr,sky=sky,X=X,qa=qa,qr=qr,la=la,lr=lr,wy=wy,wr=wr,
              ay=ay,ry=ry,pf=pf,ndet=ndet,ld=da+dr,noise=noise)

def amplitude(p,m,star=1.312):
    ms=m/JUP
    return ms*(p/(star+ms))**(2/3)

def mass(p,axis,star=1.312):
    k=axis/p**(2/3)
    ms=k*star**(2/3)
    for _ in range(8):
        v=(star+ms)**(1/3)
        ms-=(ms-k*v*v)/(1-(2/3)*k/v)
    return ms*JUP

def eccentric(M,e):
    # Starter on the correct side of the nearest multiple of pi.
    E=M+.85*e*np.sign(np.sin(M))
    for _ in range(6):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E

def coords(x,t):
    p,b=np.exp(x[:2])
    e,w,m,o,c=x[2:]
    E=eccentric(m+TAU*t/p,e)
    f=np.cos(E)
    g=np.sin(E)
    j=np.sqrt(1-e*e)
    u=(f-e)*np.cos(w)-j*g*np.sin(w)
    v=(f-e)*np.sin(w)+j*g*np.cos(w)
    east=b*(u*np.sin(o)+c*v*np.cos(o))
    north=b*(u*np.cos(o)-c*v*np.sin(o))
    vel=b*AUYR*TAU/p*np.sqrt(1-c*c)*(j*f*np.cos(w)-g*np.sin(w))/(1-e*f)
    return east,north,vel

def signal(z,x,jac=False,light=1.):
    """Projected primary displacement in AU and signed receding velocity in m/s."""
    p,b=np.exp(x[:2])
    e,w,m,o,c=x[2:]
    L=TAU*z.et/p
    E=eccentric(m+L,e)
    co,si=np.cos(E),np.sin(E)
    r=1-e*co
    j=np.sqrt(1-e*e)
    sw,cw=np.sin(w),np.cos(w)
    so,cn=np.sin(o),np.cos(o)
    na=z.na
    f,g=co[:na],si[:na]
    u=(f-e)*cw-j*g*sw
    v=(f-e)*sw+j*g*cw
    F=light*b*(z.a.s*so+z.a.c*cn)
    G=light*b*(z.a.s*cn-z.a.c*so)
    sky=u*F+c*v*G
    h,l,R=co[na:],si[na:],r[na:]
    K=b*AUYR*TAU/p*np.sqrt(1-c*c)
    rv=K*(j*h*cw-l*sw)/R
    if not jac:
        return sky,rv
    A=F*cw+c*G*sw
    B=c*G*cw-F*sw
    dm=(-g*A+j*f*B)/r[:na]
    dmr=(-K*(j*l*cw+h*sw)-rv*e*l)/R**2
    da=np.column_stack([-L[:na]*dm,sky,g*dm-A-e/j*g*B,-v*F+c*u*G,dm,u*G-c*v*F,v*G])
    dr=np.column_stack([-rv-L[na:]*dmr,rv,l*dmr+(rv*h-K*e/j*h*cw)/R,
                        -K*(j*h*sw+l*cw)/R,dmr,np.zeros_like(rv),-rv*c/(1-c*c)])
    return sky,rv,da,dr

def residual(f,x,light=1.,jac=False,detail=False):
    a,v,*jacob=signal(f.z,x,jac,light)
    z=f.z
    wa=f.Wa@a
    wv=f.Wr@v
    pf=f.pf+wa-f.qa@(f.qa.T@wa)
    par=f.ay@pf/(pf@pf)
    al=f.ay-par*pf
    rv=f.ry+f.qr@(f.qr[:-6].T@wv)
    rv[:-6]-=wv
    res=np.concatenate([al,rv])
    if jac:
        pa=f.Wa@jacob[0]
        pa-=f.qa@(f.qa.T@pa)
        pv=f.Wr@jacob[1]
        dp=((al-par*pf)@pa)/(pf@pf)
        dvel=f.qr@(f.qr[:-6].T@pv)
        dvel[:-6]-=pv
        jacobian=np.vstack([-par*pa-pf[:,None]*dp,dvel])
        return res,jacobian
    if not detail:
        return res
    ca=f.la@(f.wy-par*(f.Wa@(z.a.X[:,2]+a)))
    cr=f.lr@(f.wr-np.r_[wv,np.zeros(6)])
    ra=z.a.y-f.sky@ca-par*(z.a.X[:,2]+a)
    rr=z.y-f.X@cr-v
    return NS(x=x,licht=light,par=par,spar=1/np.linalg.norm(pf),a=a,v=v,ca=ca,cr=cr,
              al=al,rv=rv,ra=ra,rr=rr,raw=np.r_[ra,rr],noise=f.noise,chi= res@res,
              ll=-.5*(res@res)-f.ld,lm=-.5*(res@res)-f.ld-f.ndet-np.log(np.linalg.norm(pf)),
              cov=f.lr@f.lr.T)

def base(z,grid,rank,initial=None):
    """Independent polynomial on each stream, or rank=1 for no outer signal."""
    j=initial if initial is not None else grid.levels[32]
    for _ in range(12):
        f=model(z,j,rival=rank)
        fit=residual(f,ZERO,detail=True)
        new=best_noise(grid,fit.raw)
        if np.array_equal(new,j):
            break
        j=new
    return f,fit

ZERO=np.array([0.,-100.,0.,0.,0.,0.,0.])

def best_noise(grid,raw):
    return grid.levels[grid.costs(raw).argmin(axis=0),np.arange(grid.levels.shape[1])]

def bounds(pmin=2.5,pmax=80,emax=.93):
    return np.array([[np.log(pmin),np.log(.002),.00001,-np.inf,-np.inf,-np.inf,-.99995],
                     [np.log(pmax),np.log(6.),emax,np.inf,np.inf,np.inf,.99995]])

def local(f,seed,box,fix=None,star=None,limit=110,omega=None,tol=3e-9):
    """Analytic variable-projection least squares. Fixed mass couples axis to P."""
    x=seed.copy()
    free=np.ones(7,bool)
    if fix is not None:
        x[0]=np.log(fix)
        free[0]=False
    light=1.
    if star is not None:
        ms,flux=star
        light=1-flux/(1+flux)*(1.312+ms)/ms
        free[1]=False
    if omega is not None:
        x[3]=omega
        free[3]=False
    lim=box[:,free]
    def expand(q):
        x[free]=q
        if star is not None:
            x[1]=np.log(amplitude(np.exp(x[0]),star[0]*JUP))
        return x
    last=[None,None]
    def both(q):
        if last[0] is None or not np.array_equal(last[0],q):
            ans,J=residual(f,expand(q),light,jac=True)
            if star is not None:
                J[:,0]+=(2/3)*J[:,1]
            last[:]=[q.copy(),(ans,J[:,free])]
        return last[1]
    sol=opt.least_squares(lambda q:both(q)[0],np.clip(x[free],*lim),jac=lambda q:both(q)[1],
                          bounds=lim,x_scale='jac',max_nfev=limit,ftol=tol,xtol=tol)
    z=expand(sol.x).copy()
    z[3:5]%=TAU
    if not np.isfinite(box[0,5]):
        z[5]%=TAU
    fit=residual(f,z,light,detail=True)
    fit.stop=int(sol.status)
    return fit

def refit(z,grid,f,seed,box,fix=None,star=None,iters=8):
    for _ in range(iters):
        q=local(f,seed,box,fix,star)
        if q.stop<=0:
            q=local(f,q.x,box,fix,star,limit=600)
        noise=best_noise(grid,q.raw)
        if np.array_equal(noise,f.noise):
            break
        f=model(z,noise)
        seed=q.x
    else:
        q=local(f,q.x,box,fix,star,limit=600)
    return f,q

def physical(x,star=1.312):
    p,b=np.exp(x[:2])
    e,w,m,o,c=x[2:]
    ms=mass(p,b,star)
    K=b*TAU*AUYR/p*np.sqrt((1-c*c)/(1-e*e))
    return dict(P_yr=p,M_Mj=ms,a1_AU=b,e=e,omega_star_deg=np.rad2deg(w)%360,
                M0_deg=np.rad2deg(m)%360,node_deg=np.rad2deg(o)%360,
                i_deg=np.rad2deg(np.arccos(c)),K_ms=K)

def initial(p,ms,e,w,m,o,i):
    return np.r_[np.log([p,amplitude(p,ms)]),e,np.deg2rad([w,m,o]),np.cos(np.deg2rad(i))]


def sieve(f,box,seed=192031,star=None,power=11):
    """Global blind start bank. Unit semimajor axis is regressed out for screening only."""
    z=f.z
    sob=qmc.Sobol(6,scramble=True,seed=seed).random_base2(power)
    ang=np.arctan2(*ls(z.a,7).b[5:7])%TAU
    # Four quadrants, plus concentration near both measured directions.
    xx=np.zeros((len(sob),7))
    xx[:,0]=box[0,0]+sob[:,0]*np.ptp(box[:,0])
    xx[:,2]=.01+sob[:,1]*(box[1,2]-.01)
    xx[:,3:5]=sob[:,2:4]*TAU
    xx[:,5]=np.where(sob[:,4]<.5,ang+(sob[:,4]-.25)*1.4,
                     ang+PI+(sob[:,4]-.75)*1.4)%TAU
    xx[::3,5]=(sob[::3,4]*TAU)
    xx[:,6]=(2*sob[:,5]-1)*.995
    plx=f.ay@f.pf/(f.pf@f.pf)
    Y=f.ay-plx*f.pf
    par=f.pf/np.linalg.norm(f.pf)
    light=1. if star is None else 1-star[1]/(1+star[1])*(1.312+star[0])/star[0]
    scores=[]
    for part in np.array_split(xx,len(xx)//128):
        p,b,e,w,m,o,c=part.T[:,:,None]
        p=np.exp(p)
        E=eccentric(m+TAU*z.et/p,e)
        j=np.sqrt(1-e*e)
        g,h=np.sin(E),np.cos(E)
        sw,cw=np.sin(w),np.cos(w)
        x,y=h[:,:z.na]-e,j*g[:,:z.na]
        S=z.a.s*np.sin(o)+z.a.c*np.cos(o)
        C=z.a.s*np.cos(o)-z.a.c*np.sin(o)
        sky=plx*light*((x*cw-y*sw)*S+(x*sw+y*cw)*c*C)
        V=AUYR*TAU/p*np.sqrt(1-c*c)*(j*h[:,z.na:]*cw-g[:,z.na:]*sw)/(1-e*h[:,z.na:])
        sa=f.Wa@sky.T
        sr=f.Wr@V.T
        sa-=f.qa@(f.qa.T@sa)+np.outer(par,par@sa)
        r=f.qr[:-6].T@sr
        num=Y@sa+f.ry[:-6]@sr
        den=(sa*sa).sum(0)+(sr*sr).sum(0)-(r*r).sum(0)
        axis=np.clip(num/den,.0021,5.99) if star is None else amplitude(p[:,0],star[0]*JUP)
        part[:,1]=np.log(axis)
        scores.extend(axis*(2*num-den*axis))
    return xx,np.array(scores)

def search(z):
    """Same full search for target and for every held-out artificial sky."""
    grid=noisegrid(z)
    _,trend=base(z,grid,2)
    _,smooth=base(z,grid,3)
    _,quiet=base(z,grid,1)
    f=model(z,trend.noise)
    box=bounds()
    xx,score=sieve(f,box)
    pool=[]
    bins=np.log([2.5,5.5,9.,17.,35.,80.])
    for lo,hi in zip(bins[:-1],bins[1:]):
        for hemi in (True,False):
            ii=np.flatnonzero((xx[:,0]>=lo)&(xx[:,0]<hi)&((xx[:,5]<PI)==hemi))
            for ix in ii[score[ii].argsort()[-2:]]:
                pool.append(local(f,xx[ix],box,limit=65))
    pool.sort(key=lambda q:-q.ll)
    finalists=[]
    for q in pool:
        if all(abs(q.x[0]-u.x[0])>.035 or abs(q.x[2]-u.x[2])>.06 or
               np.cos(q.x[5]-u.x[5])<.9 for u in finalists):
            finalists.append(q)
        if len(finalists)>=4:
            break
    fits=[refit(z,grid,f,q.x,box) for q in finalists]
    model_best,best=max(fits,key=lambda t:t[1].ll)
    n=z.na+len(z.y)
    # Negative BIC difference favours the joint orbit. Same nuisances in all.
    b2=3*np.log(n)-2*(best.ll-trend.ll)
    b3=-2*(best.ll-smooth.ll)
    return NS(q=best,f=model_best,trend=trend,smooth=smooth,quiet=quiet,bic2=b2,bic3=b3,
              dBIC=max(b2,b3),gain=2*(best.ll-quiet.ll),seeds=len(pool),nf=len(fits))

def summary(z,q,scenario,branch,ref,design):
    oi=len(z.labels)
    return dict(sample=scenario,branch=branch,nAL=z.na,ground=len(z.t)-sum(z.s=='RVS'),
               RVS=sum(z.s=='RVS'),**physical(q.x),parallax_mas=q.par,
               ll=q.ll,delta_ll=q.ll-design.ll,reference_R2_short_ll=design.ll,
               delta_ll_vs_best_short=q.ll-ref.ll,chi_AL=q.al@q.al,chi_RV=q.rv[:-6]@q.rv[:-6],
               inner_penalty=q.rv[-6:]@q.rv[-6:],AL_jitter=q.noise[0],
               TRES_early_minus_late=q.cr[oi] if z.split else '',
               TRES_cond_SE=np.sqrt(q.cov[oi,oi]) if z.split else '',
               FFOREST_offset=q.cr[list(z.labels).index('FFOREST')] if 'FFOREST' in z.labels else '',
               stop=q.stop,**{'j_'+k:v for k,v in zip(z.labels,q.noise[1:])})

def scenario(a,rv,key):
    return dataset(a,rv,rvs='ground' not in key,ff='FF' in key,split='split' in key,
                   drop='drop' in key,white='white' in key,free='free' in key,
                   status='status' in key,hold='hold' in key,
                   h=OSC if 'osc' in key else (np.r_[HYP[0],2.1613,HYP[2:]] if 'cRV' in key else HYP))

def node_box(node,lo=2.5,hi=80):
    box=bounds(lo,hi)
    box[:,5]=[PI,TAU] if node=='A' else [0,PI]
    return box

def node_seed(node,p):
    # For named profiles only. Blind estimation never calls this function.
    if node=='A':
        return initial(p,15.4*(p/7.3)**.58,1-.63*(p/7.3)**(-.55),319,360-990/p,289,87)
    return initial(p,18*(p/7.3)**.48,max(.07,1-.53*(p/40)**(-.47)),57,360-1150/p,109,86)

def profile_starts(node,p):
    """Cross the two edges and their interiors with distinct e, phase and tilt.

    At 7.3 yr the second track is the R2 counterexample, including its AU scale.
    The other periods scale time to pericentre, not the angles at the epoch.
    """
    yield 'ridge',node_seed(node,p)
    if node=='B':
        yield 'low_e',initial(p,30,.25,130,360-1550/p,110,85)
    lower=0 if node=='B' else 180
    for angle in (0,1,90,179,180):
        for label,axis,e,w,m,i in [
                ('mild',.045,.32,315,225,85),
                ('eccentric',.08908,.729,267.285,219.106,48.254),
                ('retrograde',.072,.19,355,214,138)]:
            r=p/7.3
            yield f'{label}_{lower+angle}',np.r_[
                np.log([p,axis*r**.95]),min(.925,1-(1-e)*r**(-.55)),
                np.deg2rad([w,360-(360-m)/r,lower+angle]),np.cos(np.deg2rad(i))]
    for label,e,w,t,o,i in [
            ('pericentre',.921,226,2.86,94,77),('far_phase',.33,178,7.4,116,86),
            ('tilted',.54,39,3.55,179,23),('circular',.04,265,-.8,111,88)]:
        yield label,initial(p,32*(p/7.3)**.5,e,w,360-360*t/p,lower+o,i)

def profile_cell(z,g,f,cu,key,branch,starts,log):
    """Compare actual joint refits, including discrete jitter alternatives."""
    free=branch=='short'
    fix=None if free else float(branch[1:])
    box=node_box('A',5.5,9.) if free else node_box(branch[0])
    candidates=[]
    def record(label,work,x,q,parent=None):
        k=len(log)
        log.append(dict(sample=key,branch=branch,start=label,
            parent='' if parent is None else log[parent]['start'],
            origin=label if parent is None else log[parent]['origin'],seed_P_yr=np.exp(x[0]),
            seed_a1_AU=np.exp(x[1]),seed_e=x[2],seed_omega_deg=np.rad2deg(x[3])%360,
            seed_M0_deg=np.rad2deg(x[4])%360,seed_node_deg=np.rad2deg(x[5]),
            seed_i_deg=np.rad2deg(np.arccos(x[6])),
            seed_grid=' '.join(map(str,np.argmin(abs(g.levels-work.noise),axis=0))),
            ll=q.ll,stop=q.stop,node_deg=np.rad2deg(q.x[5]),e=q.x[2],winner=False))
        candidates.append((k,q))
    def run(label,work,x,parent=None):
        _,q=refit(z,g,work,x,box,fix=fix,iters=16)
        record(label,work,x,q,parent)
    for label,x in starts:
        run(label,f,x)
    # Independent noise starts. Changing only the orbit can leave a different
    # discrete maximum even when the final geometry looks almost identical.
    for label,j in [('cubic',cu.noise),('low',g.levels[15]),('high',g.levels[38])]:
        run('noise_'+label,model(z,j),starts[0][1])
    if branch in ('B7.3','B10'):
        # R2 row 40 as a noise start, aligned by label across sample variants.
        grid_idx=dict(zip(['AL','CAFE','HARPS-N','HERMES','MaHPS 1','MaHPS 2','McD HJST',
                     'OES','RVS','SOFIE','TLS Andor','TLS CCD3','TRES','FFOREST'],
                     [43,38,22,43,23,30,26,38,42,21,35,36,27,39]))
        idx=[grid_idx[k] for k in ['AL',*z.labels]]
        work=model(z,g.levels[idx,np.arange(len(idx))])
        x=dict(starts)['eccentric_1']
        if key=='split' and branch=='B7.3':
            check(abs(residual(work,x,detail=True).ll+1351.396755)<1.e-5,'R2 seed')
        run('R2_grid',work,x)
        # A competing very eccentric interior basin crosses these periods.
        high=np.r_[np.log([fix,.127 if fix==7.3 else .215]),.921,
                   np.deg2rad([226,360-1020/fix,96]),np.cos(np.deg2rad(81))]
        for label,j in [('low',g.levels[15]),('high',g.levels[40]),('R2',work.noise)]:
            run('high_e_'+label,model(z,j),high)
        rng=np.random.default_rng(576612)
        for k in range(12):
            ii=rng.integers(10,45,len(idx))
            run(f'mixed_grid_{k}',model(z,g.levels[ii,np.arange(len(ii))]),
                high if fix==10 or k%2 else x)
    def winner():
        return max(candidates,key=lambda pair:pair[1].ll)
    # Joint displacements also challenge grid points stable to a single step.
    parent,best=winner()
    rng=np.random.default_rng(23871)
    ix=np.argmin(abs(g.levels-best.noise),axis=0)
    for k in range(24 if branch in ('B10','B7.3') else 6):
        trial=np.clip(ix+rng.integers(-2,3,len(ix)),0,len(g.levels)-1)
        run(f'joint_grid_{k}',model(z,g.levels[trial,np.arange(len(ix))]),best.x,parent)
    # Adjacent grid steps are tested with the nonlinear and linear terms
    # reoptimized. Iterate if another scale wins. Preserve every contender.
    seen=set()
    while True:
        parent,best=winner()
        ix=np.argmin(abs(g.levels-best.noise),axis=0)
        if tuple(ix) in seen:
            break
        seen.add(tuple(ix))
        for j,k in enumerate(ix):
            for h in (k-1,k+1):
                if 0<=h<len(g.levels):
                    noise=best.noise.copy()
                    noise[j]=g.levels[h,j]
                    run(f'grid_{len(seen)}_{j}_{h}',model(z,noise),best.x,parent)
    parent,best=winner()
    work=model(z,best.noise)
    q=local(work,best.x,box,fix=fix,limit=600,tol=1.e-13)
    record('polish',work,best.x,q,parent)
    ix,best=winner()
    check(best.stop>0 and np.array_equal(best.noise,best_noise(g,best.raw)),
          f'unsettled profile {key} {branch}')
    log[ix]['winner']=True
    return best

def profiles(a,rv,key):
    z=scenario(a,rv,key)
    g=noisegrid(z)
    _,tr=base(z,g,2)
    _,cu=base(z,g,3)
    f=model(z,tr.noise)
    fitted={}
    log=[]
    # Keep the simulation design fixed across revisions, independent of which
    # multistart wins. This anchor never enters the search on a blind trial.
    anchor=local(f,node_seed('A',7.3),node_box('A'),fix=7.3)
    _,base73=refit(z,g,f,anchor.x,node_box('A'),fix=7.3)
    _,design=refit(z,g,f,base73.x,node_box('A',5.5,9.0))
    for node in ('A','B'):
        prev=None
        periods=[7.3,10,15,25,40,80] if node=='A' else [80,40,25,15,10,7.3]
        for p in periods:
            seeds=list(profile_starts(node,p))
            if prev is not None:
                alt=prev.copy()
                alt[4]=TAU+((alt[4]-TAU+PI)%TAU-PI)*np.exp(alt[0])/p
                alt[1]+=.95*(np.log(p)-alt[0])
                seeds.append(('continuation',alt))
            q=profile_cell(z,g,f,cu,key,node+str(p),seeds,log)
            fitted[node+str(p)]=q
            prev=q.x
    seeds=list(profile_starts('A',7.3))+[('A7.3',fitted['A7.3'].x),('baseline',design.x)]
    short=profile_cell(z,g,f,cu,key,'short',seeds,log)
    fitted={'short':short,**fitted}
    return fitted,tr,cu,log,design

def rival_rows(key,z,ref,tr,cu):
    return [dict(sample=key,comparison='orbit - '+label,n=len(z.y)+z.na,
            delta_ll=ref.ll-r.ll,extra_k=k,
            delta_BIC=k*np.log(len(z.y)+z.na)-2*(ref.ll-r.ll),
            sky_acc_E=r.ca[4],sky_acc_N=r.ca[5],slope=r.cr[z.offsets.shape[1]+6],
            quadratic=r.cr[z.offsets.shape[1]+7],cubic=r.cr[-1] if k==0 else 0.,
            origin_yr=2021.5) for label,r,k in
            [('accel + quadratic',tr,3),('jerk + cubic',cu,0)]]

def drift_ms(row,epoch):
    """Fixed-clock trend at the fitted maximum, relative to the common epoch."""
    dt=np.array([EPOCHS[0],float(epoch)])-row['origin_yr']
    return np.diff(dt*(row['slope']+dt*(row['quadratic']+dt*row['cubic'])))[0]


def charts(f,ref,window,nk):
    """Trace one local ridge. Gaussian along the six transverse coordinates
    is only a proposal. All weights below use the original nonlinear likelihood.
    """
    lp=np.linspace(*np.log(window),nk)
    anchor=ref.x
    center=np.zeros((nk,7))
    cov=np.zeros((nk,6,6))
    bend=np.zeros((nk,4,3))
    for direction in (-1,1):
        prev=anchor.copy()
        idx=np.flatnonzero((lp<=anchor[0]) if direction==-1 else (lp>anchor[0]))
        if direction==-1:
            idx=idx[::-1]
        for j in idx:
            guess=prev.copy()
            guess[1]+=lp[j]-prev[0]
            guess[4]=TAU+((guess[4]+PI)%TAU-PI)*np.exp(prev[0]-lp[j])
            q=local(f,guess,bounds(),fix=np.exp(lp[j]),limit=65)
            x=q.x.copy()
            x[3:6]=prev[3:6]+(x[3:6]-prev[3:6]+PI)%TAU-PI
            prev=x
            # log(a1 sin i), instead of log a1, straightens the RV constraint.
            jac=residual(f,x,jac=True)[1][:,1:].copy()
            jac[:,-1]+=jac[:,0]*x[6]/(1-x[6]**2)
            center[j]=x
            center[j,1]+=.5*np.log1p(-x[6]**2)
            cov[j]=np.linalg.inv(jac.T@jac+np.diag([.8,1.,.1,.1,.1,.35]))
            # Second-order triangular change of variables. Compensate curvature
            # in the four remaining coordinates when omega and cos i move.
            keep=[0,1,3,4]
            weak=[2,5]
            deriv=cov[j][keep][:,weak]@np.linalg.inv(cov[j][weak][:,weak])
            project=np.linalg.pinv(jac[:,keep])
            def off(dw,dc):
                y=center[j].copy()
                y[[3,6]]+=[dw,dc]
                y[[1,2,4,5]]+=deriv@[dw,dc]
                if not (.00001<y[2]<.93 and abs(y[6])<.99999):
                    return np.zeros(4)
                y[1]-=.5*np.log1p(-y[6]**2)
                return -project@residual(f,y)
            h=.006
            u0=off(0,0)
            bend[j]=np.stack([(off(h,0)+off(-h,0)-2*u0)/2,
                             (off(0,h)+off(0,-h)-2*u0)/2,
                             (off(h,h)+off(-h,-h)-off(h,-h)-off(-h,h))/4],axis=1)/h**2
            if np.max(abs(bend[j]))>15:
                bend[j]=0
    return lp,center,cov,bend

def propose(bank,rng,n):
    lp,center,cov,bend=bank
    k=len(lp)
    # Piecewise linear proposal interpolated in log period, full Student tails.
    u=rng.uniform(0.,k-1,n)
    i=u.astype(int)
    a=(u-i)[:,None]
    x=center[i]*(1-a)+center[i+1]*a
    C=cov[i]*(1-a[:,:,None])+cov[i+1]*a[:,:,None]
    L=np.linalg.cholesky(C)
    v=rng.normal(size=(n,6))/np.sqrt(rng.chisquare(9,size=(n,1))/9)
    dev=(L@v[:,:,None])[:,:,0]
    x[:,1:]+=dev
    T=bend[i]*(1-a[:,:,None])+bend[i+1]*a[:,:,None]
    u,vv=dev[:,2],dev[:,5]
    x[:,[1,2,4,5]]+=(T@np.stack([u*u,vv*vv,u*vv],axis=1)[:,:,None])[:,:,0]
    log_inv_q=np.log(L.diagonal(axis1=1,axis2=2)).sum(1)+7.5*np.log1p((v*v).sum(1)/9)
    ok=(abs(x[:,6])<.99995)&(x[:,2]>.00001)&(x[:,2]<.93)
    x[:,1]-=.5*np.log1p(-np.minimum(.999999,x[:,6]**2))
    ok&=(x[:,1]>np.log(.002))&(x[:,1]<np.log(6.))
    return x,log_inv_q,ok

def batched(f,X,coef=False):
    """Exact marginal log density up to common constants, with flat linear
    offsets, a single parallax, Gaussian inner coefficients and log determinants.
    """
    z=f.z
    n=z.na
    x=X.T[:,:,None]
    ea,no,_=coords(x,z.a.yr)
    sky=(ea*z.a.s+no*z.a.c).T
    v=coords(x,z.yr)[2].T
    pf=f.Wa@sky
    pf+=f.pf[:,None]-f.qa@(f.qa.T@pf)
    inv=1/np.sum(pf**2,axis=0)
    par=(f.ay@pf)*inv
    ca=np.sum((f.ay[:,None]-pf*par)**2,axis=0)
    vals=f.Wr@v
    rv=f.ry[:,None]+f.qr@(f.qr[:-6].T@vals)
    rv[:-6]-=vals
    ll=-.5*(ca+np.sum(rv**2,axis=0))-f.ld-f.ndet+.5*np.log(inv)
    if coef:
        return ll,par,np.sqrt(inv),f.lr@f.wr[:,None]-f.lr[:,:-6]@vals
    return ll,par,np.sqrt(inv)

def quant(v,w,levels=(.025,.16,.50,.84,.975)):
    idx=np.argsort(v)
    u=w[idx]
    t=np.cumsum(u)-.5*u
    return np.interp(levels,t/u.sum(),np.asarray(v)[idx])

def ess(w):
    return float(w.sum()**2/(w@w))

def weights(lw):
    return np.exp(lw-logsumexp(lw))

def mutual(i,ib,w):
    """Rao-Blackwellized, exactly uniform unknown inner node."""
    a,b=np.deg2rad(i),np.deg2rad(ib)
    k=np.cos(a)*np.cos(b)
    r=np.sin(a)*np.sin(b)
    def cdf(x):
        return w@np.arccos(np.clip((np.cos(np.deg2rad(x))-k)/r,-1,1))/PI
    return np.array([opt.brentq(lambda x:cdf(x)-p,0,180) for p in [.025,.16,.5,.84,.975]])

def posterior(z,ref,window,seed,blocks=240,draws=48,reps=4,nk=13,details=True):
    """Independent importance replicates with exact jitter-grid proposal correction.

    Each block shares one joint noise/ephemeris proposal. Both block and row
    ESS are recorded. No relative normalization across orbital ridges is used.
    """
    g=noisegrid(z)
    f=model(z,ref.noise)
    bank=charts(f,ref,window,nk)
    curved=details and ref.x[5]<PI and window[0]>=32
    if curved:
        bank=wide_chart(f,bank,ref)
        attempts=np.zeros((reps,12),int)
    cost=g.costs(ref.raw)
    # Broaden the proposal where precise spectra can reweight the orbit.
    temp=np.array([.92]+[.60 if k=='HARPS-N' else .90 for k in z.labels])
    logq=-temp*cost+np.log(g.levels)*np.array([.3]+[2. if k=='HARPS-N' else .6 for k in z.labels])
    logq-=logsumexp(logq,axis=0)
    if details:
        # A fixed residual can make low SOFIE scatter artificially inaccessible
        # when phase or calibration shifts. Protect this tail; keep full weights.
        i=1+list(z.labels).index('SOFIE')
        logq[:,i]=np.log(.75*np.exp(logq[:,i])+.25*weights(-.25*cost[:,i]))
    cdf=np.cumsum(np.exp(logq),axis=0)
    # Piecewise-constant phase proposal with full circular support.
    mid=TAU*(np.arange(24)+.5)/24
    lp=np.array([residual(model(z,ref.noise,HYP,(np.sin(ph),np.cos(ph))),ref.x,detail=True).lm for ph in mid])
    pp=.9*weights(.85*lp)+.1/len(lp)
    pieces=[]
    for rep,rng in enumerate(map(np.random.default_rng,np.random.SeedSequence(seed).spawn(reps))):
        for j in range(blocks):
            jj=(rng.random(len(ref.noise))>cdf).sum(0)
            a=jj,np.arange(len(jj))
            sig=g.levels[a]
            hyp=HYP+HERR*rng.normal(size=6)
            # A common phase of the timing variations, integrated over a circle.
            phase_bin=rng.choice(len(pp),p=pp)
            phase=TAU*(phase_bin+rng.random())/len(pp)
            ttv=np.array([np.sin(phase),np.cos(phase)])
            x,linv,ok=(wide_draw if curved else propose)(bank,rng,draws)
            # B40 already uses the canonical [0,2*pi) turn. Do not truncate it
            # by applying the unwrapped, reference-centred omega test as well.
            if curved:
                attempts[rep]+=np.bincount(sector(x[:,3]),minlength=12)
                ok&=np.all(abs(x[:,4:6]-ref.x[4:6])<[PI,PI/2],axis=1)
            else:
                ok&=np.all(abs(x[:,3:6]-ref.x[3:6])<[PI,PI,PI/2],axis=1)
            if not np.any(ok):
                continue
            work=model(z,sig,hyp,ttv)
            X=x[ok]
            l,par,sp,cr=batched(work,X,True)
            nw=len(X)
            columns=[X,(l+linv[ok]-logq[a].sum()-np.log(pp[phase_bin]))[:,None],
                     np.full((nw,1),blocks*rep+j),rng.normal(par,sp)[:,None]]
            if details:
                # Restore the joint conditional linear RV draws, including the TRES step.
                L=np.linalg.cholesky(work.lr@work.lr.T)
                cf=cr.T+rng.normal(size=(nw,len(cr)))@L.T
                columns.extend([np.tile(np.r_[hyp,phase,sig],(nw,1)),cf])
            pieces.append(np.column_stack(columns))
    check(len(pieces)>0,'importance: empty chart')
    P=np.vstack(pieces)
    x=P[:,:7].T
    w=weights(P[:,7])
    block=P[:,8].astype(int)
    bw=np.bincount(block,weights=w,minlength=reps*blocks)
    rng=np.random.default_rng(seed+300000)
    star=rng.normal(size=len(P))
    ms=1.312+.009*star
    vals=physical(x,ms)
    vals['parallax_mas']=P[:,9]
    vals['Mstar']=ms
    vals['Mwide_Mj']=mass(vals['P_yr'],vals['a1_AU'],1.312+.04*star)
    stat=dict(row_ESS=ess(w),block_ESS=ess(bw),max_weight=w.max(),max_block=bw.max(),
              attempted=blocks*draws*reps,finite=len(w),replicates=reps)
    if not details:
        return {k:quant(vals[k],w) for k in ('P_yr','M_Mj','i_deg','node_deg')},stat
    coverage=[]
    if curved:
        coverage=angular_audit(attempts,x,w,block,blocks)
        missing=(vals['omega_star_deg']>=145)&(vals['omega_star_deg']<350)
        stat.update(omega_150_density_per_rad=omega_density(np.deg2rad(150.)),
                    probe_150_log_orbit_density=probe_density(bank,ref),
                    min_valid_per_sector=min(r['valid'] for r in coverage),
                    outside_old_arc_weight=w[missing].sum(),
                    outside_old_arc_valid=missing.sum())
    hyp=P[:,10:16]
    phi=P[:,16]
    sig=P[:,17:17+len(ref.noise)]
    co=P[:,17+len(ref.noise):]
    vals.update({k:v for k,v in zip(['Pb_d','Pc_d','T0b','T0c','ib_deg','ic_deg'],hyp.T)})
    vals.update({'j_'+k:v for k,v in zip(['AL',*z.labels],sig.T)})
    if z.split:
        vals['TRES_step']=co[:,len(z.labels)]
    vals['b_amplitude']=np.hypot(co[:,-6],co[:,-5])
    vals['c_amplitude']=np.hypot(co[:,-2],co[:,-1])
    vals['min_angle']=abs(vals['i_deg']-vals['ib_deg'])
    theta=rng.uniform(0,TAU,len(w))
    inc=np.deg2rad(vals['i_deg'])
    ib=np.deg2rad(vals['ib_deg'])
    vals['i_mut']=np.rad2deg(np.arccos(np.clip(np.cos(inc)*np.cos(ib)+np.sin(inc)*np.sin(ib)*np.cos(theta),-1,1)))
    check((vals['i_mut']+1e-8>=vals['min_angle']).all(),'geometry')
    ea,no,_=coords(x,AO)
    vals['rho_AO_mas']=np.hypot(ea,no)*vals['parallax_mas']*(1+ms*JUP/vals['M_Mj'])
    # Predict a single same-series difference vs a hypothetical independent 2024.45
    # measurement. A common base draw is reused across future epochs.
    hp=np.flatnonzero(z.labels=='HARPS-N')[0]
    formal=np.median(z.e[z.s=='HARPS-N'])
    noise=np.hypot(sig[:,hp+1],formal)
    inn=[]
    for t in (EPOCHS-2017.5)*365.25+JD0:
        X=inner(t,hyp.T,(np.sin(phi),np.cos(phi)))
        inn.append(np.sum(X*co[:,-6:],axis=1))
    inn=np.stack(inn).T
    orbit=coords(x[:,:,None],EPOCHS-2017.5)[2]
    base_noise=rng.normal(size=len(w))*noise
    for j,ep in enumerate(EPOCHS[1:],1):
        tag=f'{ep:.2f}'
        diff=orbit[:,j]-orbit[:,0]
        din=inn[:,j]-inn[:,0]
        pred=diff+din-quant(din,w,[.5])[0]+noise*rng.normal(size=len(w))-base_noise
        vals['outer_'+tag]=diff
        vals['obs_'+tag]=pred
    interval={k:quant(v,w) for k,v in vals.items()}
    interval['i_mut']=mutual(vals['i_deg'],vals['ib_deg'],w)
    interval['reflected_mut']=mutual(vals['i_deg'],180-vals['ib_deg'],w)
    runs=[]
    for j in range(reps):
        take=block//blocks==j
        sub=w[take]
        row=dict(rep=j,weight=sub.sum(),row_ESS=ess(sub),block_ESS=ess(bw[j*blocks:(j+1)*blocks]))
        if curved:
            row['outside_old_arc_weight']=w[take&missing].sum()/sub.sum()
        for k in ('P_yr','M_Mj','i_deg','node_deg','outer_2027.50','obs_2027.50','parallax_mas'):
            vv=vals[k]
            q=quant(vv[take],sub)
            for tag,v in zip(('q025','q16','q50','q84','q975'),q):
                row[k+'_'+tag]=v
        runs.append(row)
    for k in ('P_yr','M_Mj','i_deg','outer_2027.50'):
        stat[k+'_rep_median_span']=np.ptp([r[k+'_q50'] for r in runs])
        stat[k+'_tail_ESS']=min(ess(w[vals[k]<=interval[k][0]]),ess(w[vals[k]>=interval[k][-1]]))
    return NS(x=x,w=w,vals=vals,stat=stat,interval=interval,runs=runs,hyp=hyp,phi=phi,
              co=co,block=block,formal=formal,coverage=coverage)


def sed_grid(d):
    # Approximate differential experiment at fixed host luminosity. No reuse
    # of the proper motions, parallaxes or colours in the dynamical fits.
    grid=sorted(rows(d/'mamajek_dwarfs.csv'),key=lambda r:float(r['Msun']))
    def bands(m,axis='Msun'):
        def col(key):
            return np.array([float(r[key]) for r in grid])
        x=col(axis)
        k=x.argsort()
        G,K,bp,gp,jh,hk,kw=[np.interp(m,x[k],col(n)[k]) for n in
                               'MG MK BP_RP G_RP J_H H_K K_W1'.split()]
        return np.array([G,G-gp+bp,G-gp,K+jh+hk,K+hk,K,K-kw])
    gaia=load(d/'toi1408_multirelease_gaia.json')
    sed=load(d/'toi1408_sed_2mass_wise.json')
    s,w=sed['2MASS'],sed['AllWISE']
    host=bands(6117,'Teff')
    # Match the primary G luminosity (a free normalization), use dwarf colours only.
    host+=gaia['DR4_GS']['phot_g_mean_mag']+5*np.log10(gaia['DR4_ACC']['parallax']/100)-host[0]
    A=np.array([[0,1,-1,0,0,0,0],[1,0,0,0,0,-1,0],[0,0,0,1,-1,0,0],
                [0,0,0,0,1,-1,0],[0,0,0,0,0,1,-1]])
    ob=np.array([gaia['DR4_GS']['bp_rp'],gaia['DR4_GS']['phot_g_mean_mag']-s['k_m'],
                 s['j_m']-s['h_m'],s['h_m']-s['k_m'],s['k_m']-w['w1mpro']])
    err=np.array([.005,.01,.01,s['j_cmsig'],s['h_cmsig'],s['k_cmsig'],w['w1sigmpro']])
    C=(A*err**2)@A.T+np.diag(np.array([.05,.08,.05,.05,.05])**2)
    def score(y):
        r=A@y-ob
        return float(r@np.linalg.solve(C,r))
    out=[]
    for ms in (.08,.15,.30,.50,.80,1.,1.2,.60):
        dark=ms==.60
        comp=bands(ms)
        ratio=np.zeros_like(comp) if dark else 10**(-.4*(comp-host))
        comb=host-2.5*np.log10(1+ratio)
        out.append(dict(star_Msun=ms,kind='dark remnant' if dark else 'dwarf',flux_G=ratio[0],
                   delta_K=comp[5]-host[5] if not dark else '',chi_color=score(comb),
                   delta_chi_color=score(comb)-score(host),BP_RP=(A@comb)[0],
                   G_K=(A@comb)[1],K_W1=(A@comb)[4],K_brightening=host[5]-comb[5]))
    return out,dict(observed=ob,assumed_single=A@host,cov=C,baseline_chi=score(host),
           W1_W3=w['w1mpro']-w['w3mpro'],W1_W3_se=np.hypot(w['w1sigmpro'],w['w3sigmpro']))

def contrast(d):
    src=d/'exofop_keck_nirc2_kcont_contrast.tbl'
    check('Date_Obs [UT] = 2022-09-08' in src.read_text('utf8'),'AO date')
    a=np.loadtxt(src,skiprows=9,delimiter=',')
    return a[a[:,0]>0].T

def binary_task(a,rv,sed,ao,key,ref):
    z=scenario(a,rv,key)
    grid=noisegrid(z)
    f=model(z,ref.noise)
    result=[]
    for row in sed:
        ms,flux=row['star_Msun'],row['flux_G']
        star=ms,flux
        # A compact and an extended fixed-mass search, both using actual timestamps.
        limits=[np.sqrt(np.array([4.,10.])**3/(1.312+ms)),(2.5,160.)]
        carry=None
        for space,lim in zip(('4-10 AU','extended'),limits):
            box=bounds(*lim)
            xx,score=sieve(f,box,star=star,power=11)
            seeds=[]
            for hemi in (True,False):
                ids=np.flatnonzero((xx[:,5]<PI)==hemi)
                seeds.extend(xx[ids[score[ids].argsort()[-5:]]])
            for node in ('A','B'):
                seeds.extend(node_seed(node,p) for p in (12,19,45,95) if lim[0]<p<lim[1])
            if carry is not None:
                seeds.append(carry)
            pool=sorted([local(f,x,box,star=star,limit=85) for x in seeds],key=lambda q:-q.ll)
            finals=[refit(z,grid,f,trial.x,box,star=star)[1] for trial in pool[:2]]
            q=max(finals,key=lambda t:t.ll)
            if q.stop<=0:
                # A shallow stationary solution can stall on the upper wall.
                # Optimize within the face, then open the period coordinate again.
                edge=min(lim,key=lambda p:abs(np.log(p)-q.x[0]))
                sf=model(z,q.noise)
                wall=local(sf,q.x,box,fix=edge,star=star,limit=1200)
                sf,candidate=refit(z,grid,sf,wall.x,box,star=star)
                if candidate.ll>=q.ll:
                    q=candidate
            carry=q.x
            x,y,_=coords(q.x,AO)
            rho=np.hypot(x,y)*(1.312+ms)/ms*q.par
            inside=ao[0,0]*1000<=rho<=ao[0,-1]*1000
            limit=np.interp(rho/1000,ao[0],ao[1]) if inside else ''
            rms=np.interp(rho/1000,ao[0],ao[2]) if inside else ''
            cmp='blind' if not inside else ('dark' if row['delta_K']=='' else
                 ('brighter than curve' if row['delta_K']<=limit else 'below sensitivity'))
            result.append(dict(sample=key,domain=space,**row,**physical(q.x),
                      rel_AU=np.exp(q.x[1])*(1.312+ms)/ms,parallax=q.par,light_signed=q.licht,
                      delta_ll=q.ll-ref.ll,AO_mas=rho,AO_dK=limit,AO_rms=rms,
                      AO_comparison=cmp,stop=q.stop))
    return result

def motion(d):
    gaia=load(d/'toi1408_multirelease_gaia.json')
    ag=rows(d/'archive/all_source_astrometry.csv')[0]
    dr3=rows(d/'archive/dr3.csv')[0]
    nss=rows(d/'archive/acc.csv')[0]
    check(nss['solution_type']=='JerkColour' and ag['source_id']==dr3['source_id']==nss['source_id']==TARGET,'Gaia archive')
    rr=list(map(float,nss['correlations'][1:-1].split(',')))
    check(len(rr)==45 and np.isclose(float(nss['significance']),19.132185),'NSS catalog')
    out=dict(agis_RUWE=float(ag['ruwe']),agis_ipd=float(ag['ipd_frac_multi_peak']),
             agis_multipeak=int(ag['matched_multi_peak_transits']),NSS_significance=float(nss['significance']))
    for name,row,r in [('DR3',dr3,float(dr3['pmra_pmdec_corr'])),('DR4',nss,rr[9])]:
        v=np.array([float(row[k]) for k in ('pmra','pmdec')])
        e=np.array([float(row[k]) for k in ('pmra_error','pmdec_error')])
        out[name]=dict(pm=v,cov=np.outer(e,e)*np.array([[1.,r],[r,1.]]))
    out['delta']=out['DR4']['pm']-out['DR3']['pm']
    out['cov_independence_only']=out['DR4']['cov']+out['DR3']['cov']
    out['max_sd_unknown_cross']=np.sqrt(np.diag(out['DR4']['cov']))+np.sqrt(np.diag(out['DR3']['cov']))
    return out

def errdraw(rng,formal,jitter,frac,group):
    return (np.hypot(formal,jitter*np.sqrt(1-frac))*rng.normal(size=len(formal))+
            np.sqrt(frac)*jitter*rng.normal(size=group.max()+1)[group])

def generate(z,ref,trend,stars,kind,index):
    """Simulation side of the blind experiment. Returns observations and separate key."""
    rng=np.random.default_rng(411700+index+1000*['short','long','stellar','trend','quiet'].index(kind))
    a=z.a
    x=None
    light=1.
    ra=0.
    rr=0.
    true={}
    step=rng.normal(0,60)
    if kind in ('short','long','stellar'):
        if kind=='short':
            p,m=rng.uniform(6.4,8.2),rng.uniform(12,24)
        elif kind=='long':
            p,m=[15,20,25,40][index%4],rng.uniform(25,60)
        else:
            star=stars[index%4]
            p,m=rng.uniform(7,40),star['star_Msun']*JUP
            fg=star['flux_G']
            light=1-fg/(1+fg)*(1+1.312*JUP/m)
        x=initial(p,m,rng.uniform(.12,.62),*rng.uniform(0,360,3),rng.uniform(55,125))
        ra,rr=signal(z,x,light=light)
        ra*=ref.par
        true=physical(x)
    elif kind=='trend':
        # The sky and the radial drift are fitted independently, then varied independently.
        ra=(a.X[:,5:7]@trend.ca[4:6])*rng.uniform(.85,1.15)
        rr=(np.column_stack([z.yr-4,(z.yr-4)**2])@trend.cr[-2:])*rng.uniform(.85,1.15)
    noise=ref.noise*np.exp(.10*rng.normal(size=len(ref.noise)))
    sky=a.X[:,[0,1,3,4]]@ref.ca+a.X[:,2]*ref.par+ra+errdraw(rng,a.e,noise[0],z.ared,a.g)
    theta=rng.uniform(0,TAU)
    co=ref.cr.copy()
    co[len(z.labels)]=step
    inn=inner(z.t,HYP+HERR*rng.normal(size=6),(np.cos(theta),np.sin(theta)))
    y=z.offsets@co[:-6]+inn@co[-6:]+rr+errdraw(rng,z.e,noise[1:][z.ix],z.red,z.g)
    # Strip all template values and truth before calling the estimator.
    new=NS(**vars(z))
    new.a=NS(**vars(a))
    new.a.y=sky
    new.y=y
    return new,dict(kind=kind,trial=index,TRES_step_ms=step,photocentre_factor=light,
                    **{'true_'+k:v for k,v in true.items()})

def interval_window(res):
    p=np.exp(res.q.x[0])
    jac=residual(res.f,res.q.x,jac=True)[1]
    sigma=np.sqrt(np.linalg.inv(jac.T@jac+np.eye(7)*1.e-8)[0,0])
    width=min(.35,4.5*sigma)
    return [max(2.5,p*np.exp(-width)),min(80.,p*np.exp(width))]

def blinded(z,seed):
    r=search(z)
    ok=r.q.stop>0
    p=physical(r.q.x)
    verdict='orbit' if r.dBIC<=-6 and ok else ('trend' if r.dBIC>=6 and ok else 'unresolved')
    row=dict(**p,delta_BIC=r.dBIC,vs_quad=r.bic2,vs_cubic=r.bic3,gain=r.gain,
             verdict=verdict,nAL=z.na,ground=sum(z.s!='RVS'),RVS=sum(z.s=='RVS'),
             stop=r.q.stop,at_limit=p['P_yr']>79.99 or p['P_yr']<2.501 or p['e']>.9299)
    # No truth-dependent stopping. Integrate even if the decision favours a rival.
    win=interval_window(r)
    row.update(window_lo=win[0],window_hi=win[1])
    try:
        ci,stat=posterior(z,r.q,win,seed,blocks=48,draws=36,reps=2,nk=9,details=False)
        if stat['row_ESS']<45 or stat['block_ESS']<8:
            ci,stat=posterior(z,r.q,win,seed+98765,blocks=96,draws=48,reps=2,nk=15,details=False)
        row.update(ESS=stat['row_ESS'],block_ESS=stat['block_ESS'],attempts=stat['attempted'])
        for k,q in ci.items():
            for n,v in zip(('025','16','50','84','975'),q):
                row[k+'_q'+n]=v
        row['ci_ok']=stat['row_ESS']>=30 and stat['block_ESS']>=6
    except (ValueError,np.linalg.LinAlgError) as err:
        row.update(ci_ok=False,issue=str(err))
    return row

def trial_task(z,ref,trend,stars,kind,index):
    # The estimator accepts only the new observations and an independent RNG stream.
    data,truth=generate(z,ref,trend,stars,kind,index)
    row=blinded(data,74081+index)
    if 'true_P_yr' in truth:
        node=abs((row['node_deg']-truth['true_node_deg']+180)%360-180)
        goodp=abs(row['P_yr']/truth['true_P_yr']-1)<=.25
        goodm=abs(row['M_Mj']/truth['true_M_Mj']-1)<=.25
        row.update(period_ok=goodp,mass_ok=goodm,wrong_node=node>90,
            wrong_branch=(row['P_yr']<10)!=(truth['true_P_yr']<10),
            alias=not goodp,recovered=(row['verdict']=='orbit' and goodp and goodm and
                  node<=30 and abs(row['i_deg']-truth['true_i_deg'])<=15))
        for k in ('P_yr','M_Mj','i_deg'):
            for tag,l,h in [('68','16','84'),('95','025','975')]:
                row[k+'_covers'+tag]=bool(k+'_q'+l in row and row[k+'_q'+l]<=truth['true_'+k]<=row[k+'_q'+h])
    return dict(**truth,**row)

def rates(trials):
    report=[]
    for name in ('short','long','stellar','trend','quiet'):
        rr=[r for r in trials if r['kind']==name]
        def add(k,pred,denom=rr):
            n=len(denom)
            h=sum(bool(pred(r)) for r in denom)
            report.append(dict(kind=name,test=k,count=h,total=n,fraction=h/n if n else '',
                    lower95=beta.ppf(.025,h,n-h+1) if h else 0,
                    upper95=beta.ppf(.975,h+1,n-h) if n>h else 1))
        for tag in ('orbit','trend','unresolved'):
            add(tag,lambda r:r['verdict']==tag)
        add('raw_gain_ge50',lambda r:r['gain']>=50)
        add('orbit_below80',lambda r:r['verdict']=='orbit' and r['M_Mj']<80)
        add('ci_ok',lambda r:r['ci_ok'])
        add('at_limit',lambda r:r['at_limit'])
        add('solver_failed',lambda r:r['stop']<=0)
        if name in ('trend','quiet'):
            continue
        for k in ('period_ok','mass_ok','wrong_node','wrong_branch','alias','recovered'):
            add(k,lambda r:r[k])
        for k in ('P_yr','M_Mj','i_deg'):
            for level in ('68','95'):
                label=k+'_covers'+level
                add(label,lambda r:r[label])
                add(label+'_ESS_pass',lambda r:r[label],[r for r in rr if r['ci_ok']])
    return report


WINDOWS={'short':(5.5,9.),'A10':(9.,12.),'A15':(12.,20.),'A25':(20.,32.),
         'A40':(32.,50.),'B40':(32.,50.),'tight':(7.,7.6)}
CASES=['joint','ground','split','split_ground','FF','FF_ground','FF_split','FF_split_ground',
       'drop','drop_ground','white','white_split','white_osc_free','osc_free','cRV','status','hold']
# All tests, not only those giving the steepest slopes, are retained.
CHAINS=[('joint','short'),('split','short'),('split','A10'),('split','A15'),
        ('split','A25'),('split','A40'),('split','B40'),('split_ground','short'),
        ('FF_split','short'),('FF_split_ground','short'),('FF_split','A25'),
        ('FF_split','B40'),('split','tight'),('split_ground','A25')]
LEVELS=('q025','q16','q50','q84','q975')

def conditional_map(z,ref,window):
    """Joint (not marginalized) MAP in the stated coordinates, for one window.
    The stellar-mass prior is independent when the fitted amplitude is a1.
    """
    g=noisegrid(z)
    noise=ref.noise
    angles=np.arange(20)*TAU/20
    phase=min(angles,key=lambda x:np.linalg.norm(residual(
        model(z,noise,HYP,(np.sin(x),np.cos(x))),ref.x)))
    y=np.r_[ref.x,np.zeros(6),phase]
    lo,hi=bounds(*window)
    lo[5],hi[5]=ref.x[5]-PI/2,ref.x[5]+PI/2
    limits=np.stack([np.r_[lo,np.full(7,-np.inf)],np.r_[hi,np.full(7,np.inf)]])
    for _ in range(7):
        def at(t):
            return model(z,noise,HYP+HERR*t[7:13],(np.sin(t[-1]),np.cos(t[-1])))
        def fun(t):
            return np.r_[residual(at(t),t[:7]),t[7:13]]
        def jac(t):
            v,J=residual(at(t),t[:7],jac=True)
            out=np.zeros((len(v)+6,len(t)))
            out[:-6,:7]=J
            out[-6:,7:13]=np.eye(6)
            for i in range(7,len(t)):
                h=t.copy()
                h[i]+=.0002
                out[:-6,i]=(residual(at(h),t[:7])-v)/.0002
            return out
        sol=opt.least_squares(fun,np.clip(y,*limits),jac=jac,bounds=limits,
                              x_scale='jac',ftol=1.e-8,max_nfev=55)
        y=sol.x
        q=residual(at(y),y[:7],detail=True)
        s=best_noise(g,q.raw)
        if np.array_equal(s,noise):
            break
        noise=s
    return dict(**physical(y[:7]),phase_rad=y[-1]%TAU,parallax_mas=q.par,
            log_joint=q.ll-.5*y[7:13]@y[7:13],stop=sol.status,
            **dict(zip(['Pb','Pc','T0b','T0c','ib','ic'],HYP+HERR*y[7:13])),
            **{'j_'+k:v for k,v in zip(['AL',*z.labels],q.noise)},
            **{'coef_'+str(i):v for i,v in enumerate(q.cr)}),y[:7]

def posterior_task(z,ref,idx,pilot=None):
    key,branch=CHAINS[idx]
    window=WINDOWS[branch]
    ident=dict(sample=key,branch=branch,lo=window[0],hi=window[1])
    mm,xx=conditional_map(z,ref,window)
    seed=166091+idx*709
    blocks=1200 if branch=='B40' else (460 if branch=='short' else 360)
    p=posterior(z,ref if pilot is None else pilot,window,seed,blocks=blocks,draws=44)
    interval=[dict(**ident,quantity=k,**dict(zip(LEVELS,v))) for k,v in p.interval.items()]
    prof=coords(ref.x,EPOCHS-2017.5)[2]
    best=coords(xx,EPOCHS-2017.5)[2]
    pred=[]
    for i,ep in enumerate(EPOCHS[1:],1):
        ep=f'{ep:.2f}'
        pred.append(dict(**ident,epoch=ep,profile_ms=prof[i]-prof[0],MAP_ms=best[i]-best[0],
                   **{u+'_'+k:v for u in ('outer','obs') for k,v in zip(LEVELS,p.interval[u+'_'+ep])}))
    names=['P_yr','M_Mj','a1_AU','e','omega_star_deg','M0_deg','node_deg','i_deg','K_ms',
           'parallax_mas','Mstar','outer_2026.99','outer_2027.50','outer_2028.00']
    co=np.cov(np.stack([p.vals[n] for n in names]),aweights=p.w,ddof=0)
    # A thin, deterministic systematic resample for external propagation.
    # All numerical quantiles, covariances and diagnostics use the full weights.
    n=4096
    ii=np.searchsorted(np.cumsum(p.w),(np.arange(n)+.5)/n)
    samples={k:v[ii] for k,v in p.vals.items()}
    samples.update(phase138=p.phi[ii],block=p.block[ii])
    return NS(ident=ident,interval=interval,mx=dict(**ident,**mm),pred=pred,
          covariance=[dict(**ident,coordinate=k,**dict(zip(names,v))) for k,v in zip(names,co)],
          stat=dict(**ident,seed=seed,formal_HARPS=p.formal,**p.stat),samples=samples,
          runs=[dict(**ident,**u) for u in p.runs],
          coverage=[dict(**ident,**u) for u in p.coverage])

def save_post(out,posts):
    for name,k in [('conditional_intervals','interval'),('predictive_rv','pred'),
                   ('posterior_covariance','covariance'),('replicates','runs')]:
        table(out/(name+'.csv'),[x for p in posts for x in getattr(p,k)])
    table(out/'importance_diagnostics.csv',[p.stat for p in posts])
    table(out/'B40_angular_support.csv',[r for p in posts for r in p.coverage])
    table(out/'joint_MAP.csv',[p.mx for p in posts])
    cols=list(dict.fromkeys(k for p in posts for k in p.samples))
    with (out/'orbital_draws.csv').open('w',encoding='utf8',newline='') as h:
        w=csv.writer(h,lineterminator='\n')
        w.writerow(['sample','branch',*cols])
        for p in posts:
            for i in range(len(p.samples['P_yr'])):
                w.writerow([p.ident['sample'],p.ident['branch'],
                           *(format(p.samples[k][i],'.13g') if k in p.samples else '' for k in cols)])

def held(a,rv,fit):
    # Diagnostic using no ground epochs from the missing set in the refit.
    train=scenario(a,rv,'hold')
    allz=scenario(a,rv,'joint')
    check(list(train.labels)==list(allz.labels),'held instrument order')
    fitfull=residual(model(allz,fit.noise),fit.x,detail=True)
    miss=allz.t>=2460000
    check(miss.sum()==67,'historical exclusion window')
    f=model(allz,fit.noise)
    v=allz.y-f.X@fit.cr-fitfull.v
    j=fit.noise[1:][allz.ix]
    stat=[]
    for s in np.unique(allz.s[miss]):
        k=miss&(allz.s==s)
        w,_=whiten(allz.e[k],j[k],allz.red[k],np.unique(allz.g[k],return_inverse=True)[1])
        stat.append(dict(series=s,n=k.sum(),chi2_plugin=np.sum((w@v[k])**2),mean_ms=v[k].mean()))
    return stat

def run_science(d,out):
    rv=read_rv(d,out)
    a=iad(d/'gaia_dr4_epoch_astrometry_toi1408.csv',TARGET)
    audit=curvature(d,out,a)
    tc=tres(d,rv,out)
    ao=contrast(d)
    stars,colour=sed_grid(d)
    pm=motion(d)
    allfits={}
    prof=[]
    rivals=[]
    restarts=[]
    design={}
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        fs={key:pool.submit(profiles,a,rv,key) for key in CASES}
        for key in CASES:
            z=scenario(a,rv,key)
            fits,tr,cu,records,design[key]=fs[key].result()
            restarts.extend(records)
            allfits[key]=fits
            ref=fits['short']
            prof.extend(summary(z,q,key,tag,ref,design[key]) for tag,q in fits.items())
            rivals.extend(rival_rows(key,z,ref,tr,cu))
            if key=='split':
                tbase=tr
        groups={(q['sample'],q['branch']):[] for q in prof}
        for r in restarts:
            groups[r['sample'],r['branch']].append(r)
        for q in prof:
            trials=groups[q['sample'],q['branch']]
            best=max(trials,key=lambda t:t['ll'])
            check(best['winner'] and sum(t['winner'] for t in trials)==1 and
                  q['ll']==best['ll'],'profile selection')
            q.update(refits=len(trials),winning_start=best['start'],origin=best['origin'])
        b73=allfits['split']['B7.3'].ll
        b40=allfits['ground']['B40'].ll
        check(b73>=-1293.884 and b73-design['split'].ll>=-34.18,'split B7.3')
        check(b40-design['ground'].ll>=-15.98 and
              b40-allfits['ground']['short'].ll>=-15.98,'ground B40')
        table(out/'profile_restarts.csv',restarts)
        table(out/'orbit_profiles.csv',prof)
        table(out/'trend_rivals.csv',rivals)
        # Preserve the frozen holdout, simulation design and short-window
        # proposals. The reported profile differences use the actual refits.
        hold=held(a,rv,design['hold'])
        table(out/'late_holdout.csv',hold)
        print('Reconciled velocities, positive control, TRES and orbital profiles complete.',flush=True)
        z=scenario(a,rv,'split')
        obs=pool.submit(blinded,z,74080)
        hp=pool.submit(predictive_holdout,a,rv,design['hold'])
        bins=[pool.submit(binary_task,a,rv,stars,ao,k,allfits[k]['short']) for k in
              ('joint','split','split_ground','FF_split')]
        post=[pool.submit(posterior_task,scenario(a,rv,key),
                          allfits[key]['short' if branch=='tight' else branch],idx,
                          design[key] if branch in ('short','tight') else None)
              for idx,(key,branch) in enumerate(CHAINS)]
        tests=[pool.submit(trial_task,z,design['split'],tbase,stars,k,i)
             for i in range(30) for k in ['short','long','stellar','trend','quiet']]
        target=obs.result()
        by_epoch,check_hold=hp.result()
        table(out/'holdout_posterior.csv',by_epoch)
        table(out/'blind_target.csv',[target])
        binary=[v for fut in bins for v in fut.result()]
        table(out/'luminous_profiles.csv',binary)
        print('Binary profiles and matched target search complete.',flush=True)
        posts=[]
        for i,j in enumerate(post):
            p=j.result()
            posts.append(p)
            quad,cubic=[r for r in rivals if r['sample']==p.ident['sample']]
            for row in p.pred:
                row.update(reference_yr=EPOCHS[0],
                           fixed_clock_quadratic_ms=drift_ms(quad,row['epoch']),
                           fixed_clock_cubic_ms=drift_ms(cubic,row['epoch']))
            print(p.ident['sample'],p.ident['branch'],'ESS',round(p.stat['row_ESS']),round(p.stat['block_ESS']),flush=True)
        save_post(out,posts)
        trials=[]
        for j,t in enumerate(tests):
            trials.append(t.result())
            if (j+1)%30==0:
                print(j+1,'blind trials',flush=True)
    totals=rates(trials)
    table(out/'blind_injections.csv',trials)
    table(out/'blind_rates.csv',totals)
    return NS(a=a,rv=rv,control=audit,tres=tc,pm=pm,sed=colour,ao=ao,binary=binary,
              profiles=prof,fits=allfits,posts=posts,trials=trials,tar=target,rivals=rivals,
              hold=hold,holdstats=check_hold,rates=totals,
              design={k:dict(**physical(q.x),ll=q.ll) for k,q in design.items()})


def predictive_holdout(a,rv,ref):
    # A retrospective replication only. No velocities from 246xxxx enter training.
    z=scenario(a,rv,'hold')
    p=posterior(z,ref,(5.5,9.),710001,blocks=180,draws=36)
    rng=np.random.default_rng(744022)
    idx=np.searchsorted(np.cumsum(p.w),(np.arange(8192)+.5)/8192)
    zz=scenario(a,rv,'joint')
    take=zz.t>=2460000
    check(not set(zz.g[take]).intersection(zz.g[~take]),'holdout night leakage')
    t=zz.t[take]
    labels=zz.s[take]
    ph=p.phi[idx]
    x=p.x[:,idx]
    co=p.co[idx]
    vel=coords(x[:,:,None],zz.yr[take])[2]+co[:,:-6]@zz.offsets[take].T
    for j,time in enumerate(t):
        design=inner(time,p.hyp[idx].T,(np.sin(ph),np.cos(ph)))
        vel[:,j]+=(co[:,-6:]*design).sum(1)
    sig=np.stack([p.vals['j_'+s][idx] for s in labels],axis=1)
    group=np.unique(zz.g[take],return_inverse=True)[1]
    obs=vel+np.hypot(zz.e[take],sig*np.sqrt(.55))*rng.normal(size=sig.shape)
    obs+=np.sqrt(.45)*sig*rng.normal(size=(len(idx),1+group.max()))[:,group]
    lo,med,hi=np.percentile(obs,[2.5,50.,97.5],axis=0)
    y=zz.y[take]
    r=y-obs.mean(axis=0)
    V=np.cov(obs.T)
    return [dict(BJD=t[i],series=s,RV=y[i],lo95=lo[i],prediction=med[i],hi95=hi[i],
           covered=bool(lo[i]<=y[i]<=hi[i])) for i,s in enumerate(labels)],dict(
           n=len(y),covered=int(np.sum((y>=lo)&(y<=hi))),mahalanobis2=r@np.linalg.solve(V,r),
           ESS=p.stat['row_ESS'],block_ESS=p.stat['block_ESS'])

def orbital_check(z,fit):
    """Compare the analytic velocity to a finite difference of line-of-sight position."""
    x=fit.x
    p,b=np.exp(x[:2])
    e,w,m,o,c=x[2:]
    def radial(t):
        E=eccentric(m+TAU*t/p,e)
        return b*np.sqrt(1-c*c)*((np.cos(E)-e)*np.sin(w)+np.sqrt(1-e*e)*np.sin(E)*np.cos(w))
    h=1e-5
    dv=AUYR*(radial(z.yr+h)-radial(z.yr-h))/(2*h)
    check(max(abs(dv-fit.v))<1e-5,'velocity derivative')
    sky,vel=signal(z,x)
    flip=x.copy()
    flip[[3,5]]+=PI
    sky2,vel2=signal(z,flip)
    check(max(abs(sky-sky2))<1e-10 and max(abs(vel+vel2))<1e-8,'node reflection')
    f=model(z,fit.noise)
    jac=residual(f,x,jac=True)[1]
    dif=np.eye(7)*1.e-6
    numerical=np.column_stack([(residual(f,x+q)-residual(f,x-q))/(2.e-6) for q in dif])
    check(np.max(abs(numerical-jac))<.0001,'Kepler Jacobian')
    check(abs(batched(f,x[None,:])[0][0]-fit.lm)<1.e-6,'vectorized likelihood')
    return dict(max_RV_difference_ms=max(abs(dv-fit.v)),max_J_difference=np.max(abs(numerical-jac)),
           mirrored_node_max_sky_error_AU=max(abs(sky-sky2)),mirrored_node_max_RV_sum_ms=max(abs(vel+vel2)))


# Independent uniform perturbations around twelve sector centres. More samples
# near the observed ridge, but a strictly positive floor throughout the turn.
SECTOR_WIDTH=TAU/12
SECTOR_MASS=np.array([4,20,30,12,8,6,3,3,3,3,4,4],float)/100

def sector(omega):
    return np.minimum(11,np.floor((omega%TAU)/SECTOR_WIDTH).astype(int))

def omega_density(omega):
    return SECTOR_MASS[sector(omega)]/SECTOR_WIDTH

def wide_chart(f,bank,ref):
    # Follow the full circle in both directions from the period ridge. The
    # interpolation seam is periodic. M0 and node use a single unwrapped chart.
    lp,center,_,_=bank
    wp=np.deg2rad(np.arange(0.,360.,5.))
    box=bounds()
    box[:,5]=ref.x[5]+np.array([-PI/2,PI/2])
    C=np.empty((len(lp),len(wp),5,5))
    X=np.empty((len(lp),len(wp),7))
    D=np.empty((len(lp),len(wp),4))
    for j,u in enumerate(center):
        arc=(wp-u[3]+PI)%TAU-PI
        for direction in [-1,1]:
            x=u.copy()
            x[1]-=.5*np.log1p(-x[6]**2)
            ids=np.flatnonzero((arc<0) if direction==-1 else (arc>=0))
            for k in ids[np.argsort(abs(arc[ids]))]:
                q=local(f,x,box,fix=np.exp(lp[j]),omega=wp[k],limit=65)
                x=q.x.copy()
                x[4]=ref.x[4]+(x[4]-ref.x[4]+PI)%TAU-PI
                J=residual(f,x,jac=True)[1][:,[1,2,4,5,6]]
                J[:,-1]+=J[:,0]*x[6]/(1-x[6]**2)
                V=np.linalg.inv(J.T@J+np.diag([1.,1.,.1,.1,.35]))
                C[j,k]=V
                X[j,k]=x
                X[j,k,1]+=.5*np.log1p(-x[6]**2)
                def dev(h):
                    y=X[j,k].copy()
                    y[[1,2,4,5,6]]+=V[:,-1]/V[-1,-1]*h
                    if abs(y[6])>.99995 or not 0<y[2]<.93:
                        return np.zeros(len(J))
                    y[1]-=.5*np.log1p(-y[6]**2)
                    return residual(f,y)
                h=.01
                D[j,k]=-.5*np.linalg.pinv(J[:,:4])@(dev(h)+dev(-h)-2*dev(0))/h**2
                if max(abs(D[j,k]))>15:
                    D[j,k]=0.
    check(np.isclose(SECTOR_MASS.sum(),1.) and np.all(SECTOR_MASS>0),'omega mixture')
    return lp,wp,X,C,D

def wide_parameters(bank,logp,omega):
    lp,wp,center,C,bend=bank
    u=(logp-lp[0])*(len(lp)-1)/(lp[-1]-lp[0])
    v=(omega%TAU)*len(wp)/TAU
    i,j=np.minimum(u.astype(int),len(lp)-2),np.minimum(v.astype(int),len(wp)-1)
    k=(j+1)%len(wp)
    a,b=(u-i)[:,None],(v-j)[:,None]
    def bilinear(x):
        s,t=(a,b) if x.ndim==3 else (a[:,:,None],b[:,:,None])
        return (1-s)*((1-t)*x[i,j]+t*x[i,k])+s*((1-t)*x[i+1,j]+t*x[i+1,k])
    q=bilinear(center)
    q[:,0]=logp
    q[:,3]=omega%TAU
    L=np.linalg.cholesky(bilinear(C))
    return q,L,bilinear(bend)

def wide_draw(bank,rng,n):
    lp=bank[0]
    logp=rng.uniform(lp[0],lp[-1],n)
    sectors=rng.choice(12,size=n,p=SECTOR_MASS)
    delta_omega=rng.uniform(-.5,.5,n)*SECTOR_WIDTH
    omega=((sectors+.5)*SECTOR_WIDTH+delta_omega)%TAU
    q,L,bend=wide_parameters(bank,logp,omega)
    y=rng.normal(size=(n,5))/np.sqrt(rng.chisquare(9,size=(n,1))/9)
    dev=(L@y[:,:,None])[:,:,0]
    q[:,[1,2,4,5,6]]+=dev
    q[:,[1,2,4,5]]+=bend*dev[:,4:5]**2
    lw=np.log(L.diagonal(axis1=1,axis2=2)).sum(1)+7*np.log1p((y*y).sum(1)/9)
    # log P is uniform. Both triangular shifts have determinant one. Divide
    # out the nonuniform angular density evaluated at the perturbed angle.
    lw-=np.log(omega_density(q[:,3]))
    ok=(abs(q[:,6])<.99995)&(q[:,2]>.00001)&(q[:,2]<.93)
    q[:,1]-=.5*np.log1p(-np.minimum(.999999,q[:,6]**2))
    ok&=(q[:,1]>np.log(.002))&(q[:,1]<np.log(6.))
    return q,lw,ok

def probe_density(bank,ref):
    """Normalized log proposal in the seven orbit coordinates at the R2 point."""
    x=np.r_[np.log([49.,1.16861528]),.36505121,
            np.deg2rad([150.,318.70687306,45.69971452]),np.cos(np.deg2rad(50.54177792))]
    lp=bank[0]
    check(lp[0]<x[0]<lp[-1] and np.all(abs(x[4:6]-ref.x[4:6])<[PI,PI/2]),
          'R2 point outside angular chart')
    q,L,bend=wide_parameters(bank,x[:1],x[3:4])
    x[1]+=.5*np.log1p(-x[6]**2)
    dev=(x-q[0])[[1,2,4,5,6]]
    dev[:4]-=bend[0]*dev[4]**2
    y=np.linalg.solve(L[0],dev)
    logpdf=(np.log(omega_density(x[3]))-np.log(lp[-1]-lp[0])+math.lgamma(7)
            -math.lgamma(4.5)-2.5*np.log(9*PI)-np.log(np.diag(L[0])).sum()
            -7*np.log1p((y@y)/9))
    check(np.isfinite(logpdf) and np.exp(logpdf)>0,'R2 point has zero proposal density')
    return logpdf

def angular_audit(attempts,x,w,block,blocks):
    """Require proposals and physical, in-chart draws in every sector and stream."""
    check(np.all((x[3]>=0)&(x[3]<TAU)),'canonical omega')
    density=omega_density(np.deg2rad(np.r_[150.,np.arange(0.,360.,.25)]))
    check(np.all(np.isfinite(density)&(density>0)),'angular coverage')
    idx=sector(x[3])
    result=[]
    for k in range(12):
        use=idx==k
        nr=np.bincount(block[use]//blocks,minlength=len(attempts))
        check(np.all(attempts[:,k]>=nr) and np.all(nr>0),'empty B40 angular sector')
        result.append(dict(omega_lo_deg=30*k,omega_hi_deg=30*(k+1),
                     proposal_per_rad=omega_density((k+.5)*SECTOR_WIDTH),
                     attempted=attempts[:,k].sum(),valid=nr.sum(),min_valid_per_rep=nr.min(),
                     posterior_weight=w[use].sum(),nonzero_weights=np.count_nonzero(w[use])))
    return result


FIGS=['fig1_toi1408_d_astrometry_and_rv_orbit.png',
      'fig2_toi1408_d_bayesian_posteriors_and_sensitivity.png',
      'fig3_toi1408_d_luminous_binary_veto_and_ao.png',
      'fig4_toi1408_d_empirical_null_controls_and_injection_recovery.png']
INK='#ECEAE4'
SAND='#DEC296'
BLUE='#75B4E2'
STONE='#AFB2BA'
BG='#111318'
RULE='#3B414A'

def render(s,out,figdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Ellipse
    from matplotlib.ticker import MaxNLocator
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.3,
         'axes.labelsize':10.5,'axes.titlesize':12.,'axes.titleweight':'medium',
         'axes.titlelocation':'left','axes.titlepad':11,'axes.edgecolor':RULE,
         'axes.spines.right':False,'axes.spines.top':False,'axes.labelcolor':STONE,
         'figure.facecolor':BG,'axes.facecolor':BG,'text.color':INK,
         'xtick.color':STONE,'ytick.color':STONE,'xtick.labelsize':9.2,'ytick.labelsize':9.2,
         'axes.formatter.useoffset':False,'xtick.major.size':3,'ytick.major.size':3,
         'axes.labelpad':6,'lines.linewidth':1.65,'legend.frameon':False,
         'legend.fontsize':9.2,'savefig.facecolor':BG,'figure.dpi':250,
         'path.simplify':False,'text.usetex':False})
    def page(i,title,subtitle):
        fig=plt.figure(figsize=(14.4,9.6))
        fig.text(.059,.951,'TOI-1408 d    /    '+str(i).zfill(2),fontsize=10,color=SAND,
                 fontfamily='DejaVu Sans Mono',weight='bold')
        fig.text(.95,.951,'GAIA DR4     +     RADIAL VELOCITIES',ha='right',fontsize=9.6,
                 color=STONE,fontfamily='DejaVu Sans Mono')
        fig.text(.058,.894,title,fontsize=23,family='DejaVu Serif')
        fig.text(.059,.85,subtitle,fontsize=11,color=STONE)
        return fig
    def ax(fig,x,y,w,h,title,xlabel,ylabel):
        a=fig.add_axes([x,y,w,h])
        a.set_title(title)
        a.set(xlabel=xlabel,ylabel=ylabel)
        a.margins(.065,.10)
        return a
    def key(color,label,marker='',ls='-',ms=6):
        return Line2D([],[],color=color,marker=marker,linestyle=ls,markersize=ms,label=label,
                      markerfacecolor=BG if label in ('Median','Ring = weak interval or fit','40 yr, early pair removed','Same, no RVS') else color)
    def end(fig,i,handles):
        fig.legend(handles=handles,ncols=len(handles),loc='lower center',bbox_to_anchor=(.5,.018),
                   handlelength=2.1,columnspacing=1.8)
        fig.canvas.draw()
        renderer=fig.canvas.get_renderer()
        visible=list(fig.texts)+[t for leg in fig.legends for t in leg.get_texts()]
        for aa in fig.axes:
            visible.extend([aa._left_title,aa.title,aa.xaxis.label,aa.yaxis.label,*aa.texts])
            for axis,limits in [(aa.xaxis,aa.get_xlim()),(aa.yaxis,aa.get_ylim())]:
                visible.extend(tick.label1 for tick in axis.get_major_ticks()
                             if min(limits)<=tick.get_loc()<=max(limits))
        for txt in visible:
            if txt.get_visible() and txt.get_text():
                check(not any(chr(k) in txt.get_text() for k in (8211,8212)),'figure dash')
                box=txt.get_window_extent(renderer)
                if box.width>0 and box.height>0:
                    check(min(box.x0,box.y0,fig.bbox.x1-box.x1,fig.bbox.y1-box.y1)>20,
                          f'figure {i} near margin {txt.get_text()} {box}')
        fig.savefig(figdir/FIGS[i-1],dpi=250,metadata={'Software':'TOI-1408 d v3 | Matplotlib Agg'})
        plt.close(fig)
    def cross(a):
        a.axhline(0,color=RULE,lw=.8,zorder=-2)
    def interval(p,name):
        return np.array([next(r for r in p.interval if r['quantity']==name)[k] for k in LEVELS])
    def pick(label,branch):
        return next(p for p in s.posts if (p.ident['sample'],p.ident['branch'])==(label,branch))
    z=scenario(s.a,s.rv,'joint')
    ref=s.fits['joint']['short']
    a=s.a
    f=model(z,ref.noise)
    fig=page(1,'A curved sky track and a fall in the stellar radial velocity',
        'One short-period fit with a shared TRES zero point. The observations span only part of the orbit.')
    A=ax(fig,.083,.548,.226,.219,'a   Stellar reflex motion','East, Δα* (mas)','North, Δδ (mas)')
    B=ax(fig,.385,.548,.296,.219,'b   Along-scan displacement','Julian year','AL (mas)')
    C=ax(fig,.754,.548,.203,.219,'c   Whitened residuals','Residual / noise','Count')
    D=ax(fig,.083,.148,.255,.265,'d   Gaia RVS  ·  34 epochs','Julian year','Outer RV (m/s)')
    R=ax(fig,.423,.148,.534,.265,'e   Ground velocities  ·  520 measurements','Julian year','Outer RV (m/s)')
    lo,hi=a.yr.min(),a.yr.max()
    angle=ref.par
    for t,col,style in [(np.linspace(hi,lo+np.exp(ref.x[0]),450),STONE,'--'),
                        (np.linspace(lo,hi,700),SAND,'-')]:
        u,v,_=coords(ref.x,t)
        A.plot(u*angle,v*angle,color=col,ls=style,lw=2.2)
    ea,no,_=coords(ref.x,a.yr)
    A.scatter(angle*ea,angle*no,s=8,c=INK,zorder=3)
    A.scatter(0,0,s=55,c=BLUE,marker='+')
    A.invert_xaxis()
    A.set_aspect('equal',adjustable='datalim')
    A.yaxis.set_major_locator(MaxNLocator(5))
    al=[]
    signal_al=ref.a*ref.par
    for j in np.unique(a.g):
        k=a.g==j
        indep=a.e[k]**2+.80*ref.noise[0]**2
        wt=1/indep
        y=np.average((signal_al+ref.ra)[k],weights=wt)
        u=np.average(signal_al[k],weights=wt)
        err=np.sqrt(1/wt.sum()+.20*ref.noise[0]**2)
        al.append(dict(index=j,year=a.t[k].mean()+2017.5,n=k.sum(),al_mas=y,se_mas=err,model_mas=u))
    table(out/'al_transit_gls.csv',al)
    t,y,err,pred=[np.array([r[k] for r in al]) for k in ('year','al_mas','se_mas','model_mas')]
    B.errorbar(t,y,yerr=err,fmt='o',ms=2.9,c=INK,ecolor=STONE,elinewidth=.8,alpha=.84)
    B.scatter(t,pred,c=SAND,marker='_',s=48,linewidths=1.55)
    cross(B)
    v=ref.rv[:-6]
    lim=math.ceil(max(np.max(abs(ref.al)),np.max(abs(v))))+.5
    edges=np.linspace(-lim,lim,int(lim*6)+1)
    for data,c in [(ref.al,SAND),(v,BLUE)]:
        check(np.histogram(data,bins=edges)[0].sum()==len(data),'residual support')
        C.hist(data,bins=edges,color=c,histtype='step',lw=1.4)
        C.plot(data,np.full_like(data,-3 if c==SAND else -7),'|',color=c,ms=3,alpha=.5)
    C.set_xlim(-lim-.2,lim+.2)
    C.set_ylim(bottom=-11)
    C.set_xticks(np.arange(-int(lim),lim+.01,2))
    t=z.yr+2017.5
    y=z.y-f.X@ref.cr
    err=np.hypot(z.e,ref.noise[1:][z.ix])
    check(sum(z.s!='RVS')==520,'figure ground')
    for axis,mask in [(D,z.s=='RVS'),(R,z.s!='RVS')]:
        cross(axis)
        tt=np.linspace(t[mask].min(),t[mask].max(),700)
        axis.plot(tt,coords(ref.x,tt-2017.5)[2],color=SAND,lw=1.65,zorder=5)
        for recent in (False,True):
            k=mask&((z.t>=2460000)==recent)
            if np.any(k):
                col=BLUE if recent or axis is D else INK
                axis.errorbar(t[k],y[k],err[k],fmt='D' if recent else 'o',ms=2.8 if axis is D else 2.4,
                    mew=0,elinewidth=.65,alpha=.88 if axis is D or recent else .53,color=col)
        axis.margins(x=.055,y=.08)
        mn,mx=axis.get_ylim()
        check(mn<min(y[mask]-err[mask]) and mx>max(y[mask]+err[mask]),'RV limits')
    table(out/'rv_outer_series.csv',[dict(series=z.s[j],BJD=z.t[j],outer_ms=y[j],sigma=err[j],
           fit=ref.v[j],residual=ref.rr[j],whitened=v[j]) for j in range(len(y))])
    end(fig,1,[key(SAND,'Fit over observed arc / AL residuals'),key(STONE,'Extrapolation',ls='--'),
        key(INK,'Transit or ground RV','o',''),key(BLUE,'RVS / RV residuals','o',''),key(BLUE,'67 restored RVs','D','')])

    fig=page(2,'Different orbits fit the same five years of astrometry',
        'Conditional samples with a free early TRES offset. Separate period windows carry no relative probability here.')
    A=ax(fig,.082,.55,.39,.218,'a   Mass and period by node family','Orbital period (yr)','Companion mass (Jupiter masses)')
    B=ax(fig,.566,.55,.39,.218,'b   Both node families','Ascending node (deg)','Inclination (deg)')
    C=ax(fig,.082,.15,.39,.255,'c   The inner node remains unknown','Directed angle (deg)','Cumulative fraction')
    D=ax(fig,.566,.15,.39,.255,'d   Mid-2027 RV and fixed-clock trends','Change since 2024.45 (m/s)','Window (yr) or trend')
    modes=[pick('split',k) for k in ['short','A10','A15','A25','A40','B40']]
    A.axhline(80,c=STONE,ls=':',lw=1.2)
    A.set_xlim(0,55)
    ceiling=max([80]+[max(p.samples['M_Mj']) for p in modes])
    A.set_ylim(0,ceiling*1.12)
    B.set_xlim(-4,364)
    B.set_ylim(-4,184)
    B.set_yticks([0,45,90,135,180])
    B.set_xticks([0,60,120,180,240,300,360])
    B.axhline(82.4,color=STONE,ls=':',lw=1.)
    B.text(4,86,'b',color=STONE,fontsize=9.)
    for j,p in enumerate(modes):
        col=BLUE if j==5 else SAND
        for panel,u,v in [(A,'P_yr','M_Mj'),(B,'node_deg','i_deg')]:
            panel.scatter(p.samples[u],p.samples[v],color=col,s=2,alpha=.12,lw=0)
            panel.plot(interval(p,u)[2],interval(p,v)[2],marker='o',mfc=BG,mec=INK,ms=6,mew=1.3,ls='',zorder=4)
            panel.plot(p.mx[u],p.mx[v],marker='x',color=col,ms=7,mew=1.65,ls='',zorder=5)
        y=5-j
        q=interval(p,'obs_2027.50')
        D.plot(q[[0,4]],[y,y],color=col,lw=1.0)
        D.plot(q[[1,3]],[y,y],color=col,lw=4,solid_capstyle='round')
        D.scatter(q[2],y,c=BG,s=33,edgecolors=INK,zorder=3)
        D.scatter(p.pred[1]['MAP_ms'],y,color=col,s=50,marker='x',zorder=4)
    for k,shape,size in [('drop','s',13),('drop_ground','D',6.5)]:
        q=s.fits[k]['B40']
        A.plot(40,physical(q.x)['M_Mj'],marker=shape,ms=size,mfc='none',mec=INK,ls='',zorder=6)
    p=modes[0]
    for v,col,sty in [('i_mut',SAND,'-'),('min_angle',STONE,'--')]:
        C.plot(np.sort(p.samples[v]),np.arange(1,4097)/4096,color=col,ls=sty,lw=2.1)
    C.text(.46,.22,'3D angle, uniform inner node',color=SAND,transform=C.transAxes,fontsize=9.5)
    C.text(.12,.77,'|i(d) − i(b)| only',color=STONE,transform=C.transAxes,fontsize=9.5)
    C.set_xticks(np.arange(0,181,30))
    C.set_xlim(-3,183)
    C.set_ylim(-.04,1.05)
    for y,k in [(-1,'quadratic'),(-2,'cubic')]:
        value=modes[0].pred[1]['fixed_clock_'+k+'_ms']
        D.scatter(value,y,marker='^',s=42,color=STONE)
        D.annotate(f'{value:+.0f}',(value,y),xytext=(7,0),textcoords='offset points',
                   va='center',color=INK,fontsize=9.)
    D.set_yticks(range(-2,6),['Cubic','Quadratic','B 32-50','A 32-50','A 20-32',
                               'A 12-20','A 9-12','A 5.5-9'])
    D.axvline(0,color=RULE,zorder=-1)
    D.set_ylim(-2.6,5.6)
    end(fig,2,[key(SAND,'Node A'),key(BLUE,'Node B'),key(INK,'Median','o',''),
        key(INK,'Joint MAP','x',''),key(INK,'40 yr, early pair removed','s',''),
        key(INK,'Same, no RVS','D',''),key(STONE,'80 Jupiter masses / inner b',ls=':')])


    fig=page(3,'The 2022 Keck image leaves room for close companions',
        'Keck-2 / NIRC2 Kcont on 2022-09-08 UT. The first calibrated contrast sample is at 60 mas.')
    A=ax(fig,.083,.549,.395,.22,'a   Contrast at projected separation','Separation on the image (mas)','Magnitude difference')
    B=ax(fig,.575,.549,.38,.22,'b   Separation at the imaging epoch','Separation on the image (mas)','Period window (yr)')
    C=ax(fig,.083,.152,.395,.249,'c   Stellar alternatives with a split TRES offset','Secondary mass (solar masses)','Log likelihood loss (symlog)')
    D=ax(fig,.575,.152,.38,.249,'d   Proper motions with overlapping epochs','East (mas/yr)','North (mas/yr)')
    rr,dk,rms=s.ao
    sel=(rr<=.60)
    A.axvspan(0,60,color=RULE,alpha=.52)
    A.fill_between(rr[sel]*1000,(dk-rms)[sel],(dk+rms)[sel],color=STONE,alpha=.16)
    A.plot(rr[sel]*1000,dk[sel],color=INK,lw=1.5,marker='.',ms=5)
    A.text(30,4.7,'Blind',rotation=90,color=INK,ha='center',va='center')
    A.set_xlim(0,600)
    A.set_ylim(9.4,-.75)
    for j,p in enumerate(modes):
        col=BLUE if j==5 else SAND
        q=interval(p,'rho_AO_mas')
        B.plot(q[[0,4]],[5-j]*2,color=col,lw=1.4)
        B.plot(q[[1,3]],[5-j]*2,color=col,lw=5,solid_capstyle='round')
        B.scatter(q[2],5-j,c=BG,s=33,edgecolors=INK,zorder=3)
    B.axvspan(0,60,color=RULE,alpha=.45,zorder=-2)
    B.axvline(60,color=STONE,lw=1.,ls=':')
    B.set_xlim(0,max(72.,max(interval(p,'rho_AO_mas')[-1] for p in modes)*1.1))
    B.set_yticks(range(6),['B 32-50','A 32-50','A 20-32','A 12-20','A 9-12','A 5.5-9'])
    B.set_ylim(-.6,5.6)
    for domain,mk,col in [('4-10 AU','s',INK),('extended','o',BLUE)]:
        subset=[r for r in s.binary if r['domain']==domain and r['sample']=='split']
        for r in subset:
            if r['kind']=='dwarf':
                check(r['AO_mas']<600,'AO display limit')
                A.scatter(r['AO_mas'],r['delta_K'],marker=mk,s=43,facecolor='none',edgecolors=col,lw=1.3)
            C.scatter(r['star_Msun'],-r['delta_ll'],marker=mk if r['kind']=='dwarf' else 'X',
                      s=46,edgecolors=col,facecolors='none',lw=1.4)
    C.set_yscale('symlog',linthresh=10)
    C.set_yticks([0,5,10,30,100,300],labels=['0','5','10','30','100','300'])
    C.set_ylim(-1,500)
    C.set_xticks([.08,.30,.50,.60,.80,1.,1.2])
    cross(C)
    pm=s.pm
    for name,color,marker in [('DR3',INK,'o'),('DR4',SAND,'D')]:
        xy,V=pm[name]['pm'],pm[name]['cov']
        lam,U=np.linalg.eigh(V)
        angle=np.rad2deg(np.arctan2(*U[::-1,1]))
        D.scatter(*xy,c=color,s=19,marker=marker)
        for k,r in enumerate([2.30,5.991]):
            w,h=2*np.sqrt(lam[::-1]*r)
            D.add_patch(Ellipse(xy,w,h,angle=angle,ec=color,fc='none',lw=1.2,alpha=1-.45*k))
    D.set_xlim(11.637,11.91)
    D.set_ylim(28.677,28.873)
    D.set_aspect('equal',adjustable='box')
    D.text(11.695,28.83,'DR4 NSS',color=SAND,va='center',fontsize=9)
    D.text(11.786,28.72,'DR3',color=INK,va='center',fontsize=9)
    D.set_xticks([11.65,11.72,11.79,11.86])
    D.set_yticks([28.7,28.75,28.8,28.85])
    end(fig,3,[key(INK,'Contrast ± RMS'),key(INK,'4-10 AU','s',''),key(BLUE,'2.5-160 yr','o',''),
        key(INK,'Dark remnant','X',''),key(SAND,'Node A'),key(BLUE,'Node B'),key(STONE,'68% and 95% ellipses',ls=':')])

    fig=page(4,'Blind tests recover short orbits more often than long ones',
        'Every simulated system uses 700 AL samples, 520 ground velocities, 34 RVS epochs and the same orbital search.')
    A=ax(fig,.083,.55,.389,.215,'a   Curvature alone','AL gain in χ² (log scale)','Cumulative fraction')
    B=ax(fig,.577,.55,.378,.215,'b   Period aliases in the blind search','Injected period (yr, log scale)','Recovered period (yr, log scale)')
    C=ax(fig,.083,.15,.389,.249,'c   Mass recovery under a dark fit','Injected mass (Jupiter masses, log scale)','Inferred mass (log scale)')
    D=ax(fig,.577,.15,.378,.249,'d   Orbit versus the better independent trend','ΔBIC, orbit minus trend (symlog)','')
    for file,col in [('block_null',STONE),('empirical_null_controls',BLUE)]:
        v=np.sort([float(r['gain']) for r in rows(out/(file+'.csv'))])
        A.step(v,np.arange(1,len(v)+1)/len(v),where='post',color=col,
               marker='o' if len(v)<40 else '',ms=3,lw=1.55)
    A.set_xscale('log')
    A.axvline(s.control['delta_chi2'],color=SAND,ls='--',lw=1.6)
    A.text(s.control['delta_chi2']*.74,.36,'TOI-1408',color=SAND,ha='right',rotation=90)
    A.text(.04,.77,'500 block flips',color=STONE,transform=A.transAxes)
    A.text(.04,.65,'16 field stars',color=BLUE,transform=A.transAxes)
    A.set_xlim(left=A.get_xlim()[0],right=900)
    A.set_ylim(-.04,1.08)
    names=['short','long','stellar','trend','quiet']
    rng=np.random.default_rng(814028)
    colors=[SAND,BLUE,INK,STONE,STONE]
    marks=['o','s','^','D','v']
    for panel,k in [(B,'P_yr'),(C,'M_Mj')]:
        L=[r for r in s.trials if 'true_'+k in r]
        ends=np.array([v for r in L for v in (r['true_'+k],r[k])])
        lo,hi=ends.min()/1.22,ends.max()*1.25
        panel.set_xscale('log')
        panel.set_yscale('log')
        panel.plot([lo,hi],[lo,hi],c=RULE,ls='--',zorder=-1)
        panel.set_xlim(lo,hi)
        panel.set_ylim(lo,hi)
        tick=[v for v in [2,3,5,7,10,15,20,30,40,60,80,150,300,600,1000,2000,5000] if lo<v<hi]
        if len(tick)>8:
            tick=tick[::2]
        panel.set_xticks(tick,labels=[str(v) for v in tick])
        panel.set_yticks(tick,labels=[str(v) for v in tick])
        panel.minorticks_off()
        for r in L:
            col=colors[names.index(r['kind'])]
            ok=r['recovered']
            panel.scatter(r['true_'+k],r[k],marker=marks[names.index(r['kind'])] if ok else 'x',
                     s=26 if ok else 35,c=col,lw=1.25,alpha=.84)
            if r['stop']<=0 or not r['ci_ok']:
                panel.scatter(r['true_'+k],r[k],marker='o',facecolors='none',edgecolors=INK,s=80,lw=.8)
    for j,k in enumerate(names):
        rr=[r for r in s.trials if r['kind']==k]
        y=4-j+rng.uniform(-.24,.24,len(rr))
        for r,v in zip(rr,y):
            D.scatter(r['delta_BIC'],v,marker='x' if 'recovered' in r and not r['recovered'] else marks[j],
                      c=colors[j],s=22,alpha=.85,lw=1.)
    D.set_xscale('symlog',linthresh=10)
    D.axvspan(-6,6,color=RULE,alpha=.72,zorder=-1)
    D.set_yticks(range(5),['Quiet','Trend','Stellar','Long','Short'])
    D.set_ylim(-.55,4.55)
    D.axvline(s.tar['delta_BIC'],color=SAND,ls='--',lw=1.2)
    D.margins(x=.065)
    end(fig,4,[key(SAND,'Short','o',''),key(BLUE,'Long','s',''),key(INK,'Stellar','^',''),
        key(STONE,'Miss or alias','x',''),key(INK,'Ring = weak interval or fit','o',''),
        key(SAND,'TOI-1408',ls='--'),key(RULE,'|ΔBIC| < 6')])


def validate(root):
    for f in root.rglob('*'):
        check(f.name!='__pycache__' and f.suffix!='.pyc','bytecode')
        if f.is_file() and f.suffix not in ('.png','.fits'):
            text=f.read_text('utf8')
            check(not any(chr(i) in text for i in [8211,8212]),'punctuation '+f.name)
            if f.suffix=='.json':
                load(f)
    code=ast.parse(Path(__file__).read_text('utf8'))
    modules=[]
    for node in ast.walk(code):
        if isinstance(node,ast.Call) and getattr(node.func,'attr','') in ('filterwarnings','simplefilter'):
            check(not any(isinstance(v,ast.Constant) and v.value=='ignore'
                          for v in node.args+[k.value for k in node.keywords]),'ignored warnings')
        if isinstance(node,ast.Import):
            modules.extend(alias.name.split('.')[0] for alias in node.names)
        if isinstance(node,ast.ImportFrom):
            modules.append(node.module.split('.')[0])
    check(not set(modules).intersection({'requests','urllib','urllib3','http','httpx','aiohttp',
             'socket','ftplib','astroquery','smtplib','webbrowser','ssl'}),'network imports')
    return sorted(set(modules))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle-dir',type=Path,required=True)
    root=parser.parse_args().bundle_dir.resolve()
    d=root/'data'
    out=root/'tables'
    figs=root/'figures'
    imports=validate(root)
    out.mkdir(exist_ok=True)
    figs.mkdir(exist_ok=True)
    inputs=[dict(path=j.relative_to(root).as_posix(),sha256=sha(j),bytes=j.stat().st_size)
            for j in sorted(d.rglob('*')) if j.is_file()]
    manifest=root/'inputs_manifest.json'
    if manifest.exists():
        check(load(manifest)['inputs']==inputs,'input SHA mismatch')
    dump(manifest,dict(inputs=inputs))
    gs=load(d/'toi1408_multirelease_gaia.json')
    fields=gs['missing_value_provenance']['fields']
    src=rows(d/'archive/source_dr4.csv')[0]
    check(len(fields)==8 and all(src[k]=='' and gs['DR4_GS'][k] is None for k in fields),'TAP nulls')
    check(sha(d/'korth2024_toi1408_rvs.mrt')==
          '2d00cd620eeaf23ca055099d91714e868aae3494dc36122da3a5a38df57ad210','MRT hash')
    packages='numpy scipy astropy pyerfa astropy-iers-data matplotlib Pillow PyYAML packaging fonttools contourpy cycler kiwisolver pyparsing python-dateutil six'
    versions={k:md.version(k) for k in packages.split()}
    dump(root/'environment_manifest.json',dict(python=platform.python_version(),system=platform.system(),
         machine=platform.machine(),dependencies=versions,workers=WORKERS,required_environment={
         'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1','PYTHONHASHSEED':'0'},
         flags=['-B','-W','error::RuntimeWarning']))
    (root/'requirements_pinned.txt').write_text(''.join(f'{k}=={v}\n' for k,v in sorted(versions.items())),
                                                encoding='utf8',newline='\n')
    s=run_science(d,out)
    orb=orbital_check(scenario(s.a,s.rv,'joint'),s.fits['joint']['short'])
    render(s,out,figs)
    report=dict(object='TOI-1408 d',source_id=TARGET,version=3,
                verifier_sha256=sha(Path(__file__)),ignored_warning_filters=0,
                inputs=len(inputs),offline_import_roots=imports,network_imports=0,
                restored=67,ground_rows=520,ground_series=11,RVS=34,FFOREST_used=18,FFOREST_raw=19,
                AL=s.control,TRES=s.tres,SED=s.sed,proper_motion=s.pm,orbital_checks=orb,
                matched_target=s.tar,blind_counts=s.rates,blind_trials=len(s.trials),
                late_holdout=s.holdstats,holdout_plugin=sum(r['chi2_plugin'] for r in s.hold),
                conditional_importance=[p.stat for p in s.posts],
                predictive=[r for p in s.posts for r in p.pred],
                selected_profiles=[q for q in s.profiles if q['branch'] in ('short','A25','B7.3','B10','B40')],
                profile_checks=dict(cells=len(s.profiles),refits=sum(q['refits'] for q in s.profiles),
                  fixed_cells=sum(q['branch']!='short' for q in s.profiles),
                  all_winners_verified=True,reference_R2_short=s.design,
                  delta_ll='Relative to the reproduced R2 short reference',
                  delta_ll_vs_best_short='Relative to the highest refitted v3 short likelihood'),
                B40_angular_support=[r for p in s.posts for r in p.coverage],
                rival_comparisons=s.rivals,
                limits=['Conditional families only','Unknown inner node','No global mass or orbital identification',
                        'Ground-only and calibration sensitivity','Retrospective holdout'],
                products={f.relative_to(root).as_posix():sha(f) for j in (out,figs) for f in sorted(j.glob('*')) if f.is_file()})
    dump(root/'verification_summary.json',report)
    validate(root)
    print('Offline reduction complete. All JSON files parsed strictly.',flush=True)

if __name__=='__main__':
    main()

