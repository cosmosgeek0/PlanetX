#!/usr/bin/env python3
"""Reconstructed calculations; NOT an image search, detection pipeline, or spacecraft ephemeris.
Run from any directory. All numerical input files are included; no network access.
"""
from pathlib import Path
from datetime import datetime, timedelta
import csv, json, math, platform
import numpy as np
import scipy
from scipy.optimize import brentq
import swisseph as swe
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT/'data', ROOT/'results'
OUT.mkdir(exist_ok=True)
K=206264.80624709636
AU=149597870700.
RE=6371000.
H=6.62607015e-34
C=299792458.
KB=1.380649e-23
GAUSS=0.01720209895
EPS=np.deg2rad(23.4392911)
FLAGS=swe.FLG_MOSEPH|swe.FLG_HELCTR|swe.FLG_TRUEPOS|swe.FLG_J2000|swe.FLG_XYZ|swe.FLG_EQUATORIAL|swe.FLG_NONUT

def read(name):
    with (DATA/name).open() as f: return list(csv.DictReader(f))

def jd(s):
    d=datetime.fromisoformat(s)
    return swe.julday(d.year,d.month,d.day,d.hour+d.minute/60+(d.second+d.microsecond/1e6)/3600)

def earth(j):
    # Analytical Moshier geocentric approximation to observer, in heliocentric J2000 equatorial AU.
    # calc_ut handles Delta T. No actual spacecraft state, aberration, light-time or topocenter.
    return np.array(swe.calc_ut(float(j),swe.EARTH,FLAGS)[0][:3])

def basis(ra,dec):
    a,d=np.deg2rad([ra,dec]); u=np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    e=np.array([-np.sin(a),np.cos(a),0.]); n=np.cross(u,e)
    return u,e,n

def norm(v): return np.linalg.norm(v,axis=-1)
def ray(E,u,r):
    q=E@u; rho=-q+np.sqrt(q*q+np.asarray(r)**2-E@E)
    return E+np.asarray(rho)[...,None]*u

def ecl(x):
    x=np.asarray(x); y=x[...,1]*np.cos(EPS)+x[...,2]*np.sin(EPS); z=-x[...,1]*np.sin(EPS)+x[...,2]*np.cos(EPS)
    return np.rad2deg(np.arctan2(y,x[...,0]))%360,np.rad2deg(np.arcsin(np.clip(z/norm(x),-1,1)))

def angle(u,v): return np.arctan2(norm(np.cross(u,v)),np.sum(u*v,axis=-1))*K

def sex(s,ra=False):
    v=s.lstrip('+-').split(':'); x=float(v[0])+float(v[1])/60+float(v[2])/3600
    return x*(15 if ra else (-1 if s.startswith('-') else 1))

def bnu(w,T):
    nu=C/(np.asarray(w)*1e-6)
    return 2*H*nu**3/C**2/np.expm1(H*nu/(KB*T))

def flux(w,T,r,R=1.3): return np.pi*(R*RE/(r*AU))**2*bnu(w,T)*1e29  # mJy


def bandpass():
    rows=read('iras_response.csv'); resp={}
    for band in [60,100]:
        resp[band]=np.array([[float(x['wavelength_um']),float(x['relative_response'])] for x in rows if int(x['band_um'])==band]).T
    trap=np.trapezoid if hasattr(np, 'trapezoid') else np.trapz
    def corr(b,t):
        lam,R=resp[b]; return trap(bnu(lam,t)*R/lam**2,lam)/(bnu(b,t)*trap((lam/b)*R/lam**2,lam))
    def ratio(t,correct=True):
        return float(bnu(100,t)/bnu(60,t)*(corr(100,t)/corr(60,t) if correct else 1))
    cut=brentq(lambda t:ratio(t)-3,10,100)
    mono=brentq(lambda t:ratio(t,False)-3,10,100)
    assert abs(cut-37.1477)<.01
    assert abs(corr(60,40)-.93)<.01 and abs(corr(100,40)-.98)<.01
    assert ratio(30)>3 and ratio(50)<3
    # Plot model, not observed fluxes.
    t=np.linspace(20,75,250)
    fig,ax=plt.subplots(figsize=(7.5,4.3)); ax.plot(t,[ratio(x) for x in t],label='IRAS bandpass model'); ax.plot(t,[ratio(x,False) for x in t],'--',label='Monochromatic model'); ax.axhline(3,linestyle=':',color='0.4',label='Published ratio limit');ax.axvline(cut,linestyle=':',color='0.4');ax.set(xlabel='Blackbody temperature (K)',ylabel='Catalogued 100/60 µm flux ratio',ylim=(0,14),title='Cold-spectrum selection effect');ax.legend();fig.tight_layout();fig.savefig(OUT/'iras_color_selection.png',dpi=160);plt.close(fig)
    return {'bandpass_cut_K':cut,'monochromatic_cut_K':mono,'ratio_30K':ratio(30),'ratio_50K':ratio(50),'candidate_nominal_K':brentq(lambda t:ratio(t)-.52/.24,10,100),'validation_K':{str(t):[corr(60,t),corr(100,t)] for t in [40,50]},'poster_thresholds_K':{f'{a}/{b}':brentq(lambda t:bnu(a,t)/bnu(b,t)-threshold,10,150) for a,b,threshold in [(90,65,3),(100,60,3),(140,90,1),(160,90,1)]}}


def directions():
    u0,*_=basis(35.74075,-48.5125);u1,*_=basis(35.18379,-49.2135)
    r=np.arange(200,801,2);d0=datetime(1983,6,26);d1=datetime(1983,9,1)
    dates=[d0+timedelta(days=i,hours=12) for i in range((d1-d0).days+1)]
    l0=np.concatenate([ecl(ray(earth(jd(x.isoformat())),u0,r))[0] for x in dates])
    E1=earth(jd('2006-12-26T15:59:18.072'))
    l1=ecl(ray(E1,u1,r))[0]
    lo,hi=float(l1.min()-l0.max()),float(l1.max()-l0.min())
    assert hi<0
    # Round-trip synthetic positive-direction control, with a 500 AU prograde displacement.
    def eu(l,b):
        l,b=np.deg2rad([l,b]);v=np.array([np.cos(l)*np.cos(b),np.sin(l)*np.cos(b),np.sin(b)])
        return np.array([v[0],v[1]*np.cos(EPS)-v[2]*np.sin(EPS),v[1]*np.sin(EPS)+v[2]*np.cos(EPS)])
    E0=earth(jd('1983-06-26T12:00:00'));a0=500*eu(6,-57);a1=500*eu(6.7,-57);o0=a0-E0;o1=a1-E1
    rec0=ecl(ray(E0,o0/norm(o0),500))[0];rec1=ecl(ray(E1,o1/norm(o1),500))[0]
    assert abs(rec1-rec0-.7)<1e-9
    other=[]
    for x in read('sedgwick_pairs.csv'):
        a=basis(sex(x['iras_ra_hms'],True),sex(x['iras_dec_dms']))[0];b=basis(sex(x['akari_ra_hms'],True),sex(x['akari_dec_dms']))[0]
        other.append({'id':x['id'],'assumed_J2000_ecliptic_lat_deg':[float(ecl(a)[1]),float(ecl(b)[1])],'separation_arcmin':float(angle(a,b)/60)})
    return {'Phan_IRAS_lambda_range_deg':[float(l0.min()),float(l0.max())],'Phan_AKARI_lambda_range_deg':[float(l1.min()),float(l1.max())],'Phan_delta_lambda_range_deg':[lo,hi],'synthetic_control_delta_deg':float(rec1-rec0),'Chen_catalog_ecliptic_lat_deg':[float(ecl(basis(a,d)[0])[1]) for a,d in [(42.676,-15.021),(45.297,-16.711)]],'Sedgwick_same_frame_assumed_J2000':other}


def chen():
    u,e,n=basis(42.676,-15.021);t0=jd('2007-07-28T12:32:21.522');t1=jd('2007-01-25T11:02:07.311');t2=jd('2007-07-28T14:11:48.346');E0,E1,E2=map(earth,[t0,t1,t2]);dt=abs(t1-t0);delta=E0-E1
    out=[]
    for r in [200,300,400,500,800]:
        x=K*np.array([delta@e,delta@n])/r
        m=float(norm(x));drift=K*GAUSS*np.sqrt(2/(r-1))*dt/(r-2)
        intra=K*norm((E2-E0)-((E2-E0)@u)*u)/r
        out.append({'distance_AU':r,'Jan_minus_July_east_north_arcsec':x.tolist(),'magnitude_arcsec':m,'approx_bound_drift_arcsec':drift,'inside_30arcmin_square_possible':bool(m-drift<=900*np.sqrt(2)),'July_pair_reflex_arcsec':float(intra)})
    # Check sign and 200 AU footprint exclusion; does not test real scan mask.
    assert out[0]['Jan_minus_July_east_north_arcsec'][0]<0 and not out[0]['inside_30arcmin_square_possible']
    a=basis(42.676,-15.021)[0];b=basis(45.297,-16.711)[0];span=abs(jd('2007-07-28T12:00:00')-jd('2006-07-30T12:00:00'));base=norm(earth(jd('2007-07-28T12:00:00'))-earth(jd('2006-07-30T12:00:00')))
    return {'pairs':out,'July_interval_minutes':(t2-t0)*1440,'July_flux_ratio':1.62/.61,'Chen_separation_deg':float(angle(a,b)/3600),'Chen_approx_bound_200_AU_deg':float(K*(GAUSS*np.sqrt(2/200)*span+base)/199/3600)}


def links():
    rows=read('4c41_centroids.csv');s=15*np.cos(np.deg2rad(41.509))
    def arr(inst):
        q=[x for x in rows if x['instrument']==inst]
        return np.array([int(x['source_id']) for x in q]),np.array([[s*float(x['ra_seconds_after_06h50m']),float(x['dec_arcsec_after_41deg'])] for x in q])
    ip,p=arr('PACS');is_,q=arr('SPIRE');u,e,n=basis(102.716,41.509)
    de=earth(jd('2010-10-12T12:00:00'))-earth(jd('2010-09-21T12:00:00'));v=-K*np.array([de@e,de@n]);rr=np.arange(200,801);track=v[None,:]/rr[:,None]
    def match(shift):
        residual=norm((p[:,None,None,:]+shift-q[None,:,None,:])-track[None,None,:,:]);best=residual.argmin(axis=2);rmin=residual.min(axis=2);idx=np.argwhere(rmin<=5)
        return [(int(ip[i]),int(is_[j]),int(rr[best[i,j]]),float(rmin[i,j])) for i,j in idx]
    actual=match([0,0]);shifts=[[60,0],[-60,0],[0,60],[0,-60]];null=[len(match(x)) for x in shifts]
    mambo=read('4c41_mambo.csv');m=np.array([[s*float(x['ra_seconds_after_06h50m']),1800+float(x['dec_arcsec_after_41deg30min'])] for x in mambo]);endpoints={}
    for i,j,_,_ in actual:
        endpoints[('PACS',i)]=p[np.flatnonzero(ip==i)[0]];endpoints[('SPIRE',j)]=q[np.flatnonzero(is_==j)[0]]
    names=list(endpoints);pts=np.array(list(endpoints.values()));ds=norm(pts[:,None,:]-m[None,:,:]);nearest=ds.min(axis=1);indices=ds.argmin(axis=1)
    mm=[{'instrument':a,'id':b,'mambo_id':int(mambo[i]['source_id']),'separation_arcsec':float(d)} for (a,b),i,d in zip(names,indices,nearest)]
    mm_null=[int((norm(pts[:,None,:]+x-m[None,:,:]).min(axis=1)<=5).sum()) for x in shifts]
    assert len(actual)==5 and int((nearest<=5).sum())==5
    fig,ax=plt.subplots(figsize=(7,4.3)); labels=['Original','+60″ E','−60″ E','+60″ N','−60″ N'];ax.bar(labels,[len(actual)]+null);ax.set(ylabel='Apparent two-epoch links (≤5″)',title='4C+41.17: shifted-coordinate controls');ax.set_ylim(0,max([len(actual)]+null)+1);fig.tight_layout();fig.savefig(OUT/'shifted_controls.png',dpi=160);plt.close(fig)
    return {'pair_count':int(len(ip)*len(is_)),'approximate_reflex_arcsec_AU':v.tolist(),'tight_pairs_PACS_SPIRE_AU_residual_arcsec':actual,'shifted_counts_5arcsec':null,'MAMBO_nearest':mm,'MAMBO_within_5arcsec':int((nearest<=5).sum()),'MAMBO_shifted_counts':mm_null}


def m17():
    rows=[x for x in read('m17swex_visits.csv') if x['use']=='1'];t=np.array([float(x['mjd']) for x in rows]);noise=np.array([float(x['rms850_mjy_per_beam']) for x in rows]);w=noise**-2;E=np.array([earth(x+2400000.5) for x in t]);u,e,n=basis(274.625,-16.8566667);dt=t-t[0];result=[]
    for r in [200,400,800]:
        U=ray(E[0],u,r)/r;V=np.cross(U,[0,0,1]);V/=norm(V);W=np.cross(U,V);omega=GAUSS/r**1.5
        counts=[];rms=[];response=[]
        for phi in np.linspace(0,2*np.pi,32,endpoint=False):
            xyz=r*(np.cos(omega*dt)[:,None]*U+np.sin(omega*dt)[:,None]*(np.cos(phi)*V+np.sin(phi)*W))-E
            p=K*np.column_stack((xyz@e,xyz@n))/(xyz@u)[:,None];keep=norm(p)<=900;counts.append(int(keep.sum()));rms.append(float(1/np.sqrt(w[keep].sum())))
            # Evaluate at visit centroids, as in original feasibility model. Not a continuous maximum.
            d2=np.sum((p[:,None,:]-p[None,:,:])**2,axis=2);response.append(float(np.max(np.sum((w*keep)[:,None]*np.exp(-4*np.log(2)*d2/14.6**2),axis=0)/w.sum())))
        result.append({'distance_AU':r,'visits_min_median_max':[min(counts),float(np.median(counts)),max(counts)],'aligned_rms_range_mJy':[min(rms),max(rms)],'static_coadd_peak_response_range':[min(response),max(response)],'blackbody_850mJy_T30_40_50':[float(flux(850,T,r)) for T in [30,40,50]]})
    stationary=float(1/np.sqrt(w.sum()));assert len(rows)==23 and abs(stationary-2.069)<.01
    return {'n_visits':len(rows),'static_control_rms_mJy':stationary,'results':result,'note':'Tangent basis phase convention can change the sampled direction extrema slightly relative to A085.'}


def gaston():
    rows=read('gaston_runs.csv');sigma=np.array([[float(x['rms260GHz_mjy_per_beam']),float(x['rms150GHz_mjy_per_beam'])] for x in rows]);rms=1/np.sqrt(np.sum(1/sigma**2,axis=0));data=[]
    for r in [200,400,800]:
        for T in [30,40,50]:
            f=flux(C/np.array([260e9,150e9])*1e6,T,r);single=norm(f/sigma);data.append({'r_AU':r,'T_K':T,'flux_mJy':f.tolist(),'ideal_joint_SNR':float(norm(f/rms)),'8th_highest_single_run_SNR':float(np.sort(single)[-8])})
    assert abs(data[0]['ideal_joint_SNR']-10.334)<.03 and all(x['8th_highest_single_run_SNR']<5 for x in data)
    return {'inverse_variance_rms_mJy':rms.tolist(),'results':data,'S174_measured_peak_ratio':19.9/40.6,'S174_measured_spectral_index':float(np.log(19.9/40.6)/np.log(260/150))}


def rowan():
    rows=read('rowan_scan_counts.csv');a=[x for x in rows if x['trial_position']==x['pass']];b=[x for x in rows if x['trial_position']!=x['pass']];return {'diagonal':[sum(int(x['strict_gt_2p5']) for x in a),sum(int(x['reported_entries']) for x in a)],'off_diagonal':[sum(int(x['strict_gt_2p5']) for x in b),sum(int(x['reported_entries']) for x in b)],'warning':'Selection-conditioned counts; not independent significance.'}

if __name__=='__main__':
    report={'status':'reconstructed calculations on published numerical inputs; no new detections','versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'swisseph':swe.version},'bandpass':bandpass(),'direction':directions(),'chen':chen(),'crossmatch':links(),'m17swex':m17(),'gaston':gaston(),'rowan':rowan()}
    (OUT/'reproduction.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
