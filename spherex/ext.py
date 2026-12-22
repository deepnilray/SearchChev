import requests,csv,io,json,sys,os,time,warnings,numpy as np,re
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
warnings.filterwarnings("ignore")
import logging;logging.disable(50)
S=requests.Session();S.mount("https://",requests.adapters.HTTPAdapter(pool_maxsize=50))
SR=(6.15/206264.806)**2; CAL={}
def get(u,**k):
    for a in range(4):
        try:
            r=S.get(u,timeout=120,**k)
            if r.status_code==200: return r
        except Exception: pass
        time.sleep(2*(a+1))
    raise IOError(u)
class RF(io.RawIOBase):
    B=49152
    def __init__(s,u): s.u=u;s.p=0;s.c={};s.n=70000000
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else s.p+o if w==1 else s.n+o;return s.p
    def _f(s,i,j):
        for a in range(6):
            try:
                q=S.get(s.u,headers={"Range":f"bytes={i*s.B}-{j*s.B-1}"},timeout=60)
                if q.status_code==206:
                    s.n=int(q.headers["Content-Range"].split("/")[1])
                    for k in range(i,j): s.c[k]=q.content[(k-i)*s.B:(k-i+1)*s.B]
                    return
            except Exception: pass
            time.sleep(1+a)
        raise IOError("s3 read")
    def read(s,n=-1):
        if n is None or n<0: n=s.n-s.p
        i,j=s.p//s.B,(s.p+n-1)//s.B+1;m=[k for k in range(i,j) if k not in s.c]
        if n<=0: return b""
        if m: s._f(m[0],m[-1]+1)
        d=b"".join(s.c[k] for k in range(i,j));o=s.p-i*s.B;r=d[o:o+n];s.p+=len(r);return r
    def readinto(s,b): r=s.read(len(b));b[:len(r)]=r;return len(r)
def images(ra,dec):
    L=[]
    for c in("spherex_dr1","spherex_qr3"):
        t=get("https://irsa.ipac.caltech.edu/SIA",params=dict(COLLECTION=c,POS=f"circle {ra} {dec} 0.002",RESPONSEFORMAT="CSV")).text
        for d in csv.DictReader(t.splitlines()): L.append((d["access_url"],float(d["t_min"]),int(d["energy_bandpassname"][-1]),d["obs_id"]))
    seen={}
    for x in L: seen.setdefault((x[3],x[2]),x)
    return list(seen.values())
def calib(det,url,ra,dec):
    if det in CAL: return
    fn=f"cache/cal{det}.npz"
    if not os.path.exists(fn):
        h=fits.open(io.BytesIO(get(url+f"?center={ra},{dec}deg&size=0.02deg").content))
        e=h["EPSF"].data;w=h["WCS-WAVE"].data[0]
        np.savez(fn,xc=e["XCENTER"],yc=e["YCENTER"],p=np.array(e["EPSF"]).reshape(-1,33,33).astype(float),X=w["X"].astype(float),Y=w["Y"].astype(float),V=np.array(w["VALUES"]).reshape(len(w["Y"]),len(w["X"]),2))
    CAL[det]=dict(np.load(fn))
def gaia(ra,dec):
    q=f"select ra,dec,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag from gaia_dr3_source where contains(point('ICRS',ra,dec),circle('ICRS',{ra},{dec},0.0139))=1 and phot_g_mean_mag<20.5"
    for a in range(3):
        r=S.get("https://irsa.ipac.caltech.edu/TAP/sync",params=dict(QUERY=q,FORMAT="csv"),timeout=120)
        if r.ok and r.text.startswith("ra,"): return [[float(v) if v not in("","null") else 0. for v in l.split(",")] for l in r.text.splitlines()[1:]]
        time.sleep(3)
    raise IOError("gaia")
def move(ra,dec,pr,pd,dt): return ra+pr*dt/3.6e6/np.cos(np.radians(dec)),dec+pd*dt/3.6e6
def psf(C,X,Y,dx,dy):
    k=np.argmin((C["xc"]-X)**2+(C["yc"]-Y)**2);p=C["p"][k]
    v=map_coordinates(p,[dy*5+16,dx*5+16],order=1,cval=0.); return v/(p.sum()/25)
def one(t,nb,x):
    url,mjd,det,oid=x;yr=2000+(mjd-51544.5)/365.25
    ra,dec=move(t["ra"],t["dec"],t["pmra"],t["pmdec"],yr-2000)
    k="https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/"+url.split("/data/spherex/")[1]
    F=RF(k);h=fits.open(F,lazy_load_hdus=True);H=h[1].header
    N=H["NAXIS1"];M=H["NAXIS2"];w=WCS(H);fx,fy=[float(v) for v in w.all_world2pix(ra,dec,0)]
    if not(6<fx<N-7 and 6<fy<M-7): return None
    cx,cy=int(round(fx))-6,int(round(fy))-6;sl=(slice(cy,cy+13),slice(cx,cx+13))
    im,fl,va,zo=[np.array(h[e_].section[sl]) for e_ in("IMAGE","FLAGS","VARIANCE","ZODI")]
    im=im.astype(float)-zo;fl=fl.astype(np.int64);va=va.astype(float);ny,nx=im.shape;x0,y0=fx-cx,fy-cy
    C=CAL[det];ox=cx;oy=cy;X=x0+1+ox;Y=y0+1+oy
    lam,bw=[map_coordinates(C["V"][:,:,i],[[np.interp(Y,C["Y"],range(len(C["Y"])))],[np.interp(X,C["X"],range(len(C["X"])))]],order=1)[0] for i in(0,1)]
    yy,xx=np.mgrid[:ny,:nx]
    use=np.zeros((ny,nx));cols=[psf(C,X,Y,xx-x0,yy-y0),np.ones((ny,nx))]
    for n in nb:
        a,d=move(n[0],n[1],n[2],n[3],yr-2016);q=w.all_world2pix(a,d,0);xn,yn=float(q[0])-cx,float(q[1])-cy
        if np.hypot(xn-x0,yn-y0)<0.35 or not(-2<xn<nx+1 and -2<yn<ny+1): continue
        cols.append(psf(C,X,Y,xx-xn,yy-yn))
    BAD=sum(1<<i for i in(0,1,2,6,9,10,11,14,15,19))
    ok=(np.hypot(xx-x0,yy-y0)<5.2)&np.isfinite(im)&np.isfinite(va)&(va>0)&((fl&BAD)==0)
    core=np.hypot(xx-x0,yy-y0)<1.6
    if (core&~ok).sum()>1 or ok.sum()<25: return None
    # background-dominated uniform weights + source variance floor
    s2=va[ok];A=np.array([c[ok] for c in cols]).T;keep=[0,1]+[j for j in range(2,A.shape[1]) if A[:,j].max()>0.02];A=A[:,keep]
    W=1/np.sqrt(s2);co,*_=np.linalg.lstsq(A*W[:,None],im[ok]*W,rcond=None);cov=np.linalg.pinv((A*W[:,None]).T@(A*W[:,None]))
    chi=(((A@co-im[ok])*W)**2).sum()/max(1,ok.sum()-len(co))
    f=SR*1e12  # MJy/sr*sr -> uJy
    return [lam,bw,co[0]*f,np.sqrt(cov[0,0]*max(1,chi))*f,mjd,det,chi,A.shape[1]-2]
def run(t):
    fn="cache/"+re.sub(r"\W+","_",t["name"])+".npy"
    if os.path.exists(fn): return np.load(fn)
    im=images(t["ra"],t["dec"]);nb=gaia(t["ra"],t["dec"])
    for d in range(1,7):
        for x in im:
            if x[2]==d: calib(d,x[0],t["ra"],t["dec"]);break
    err=[]
    def g(x):
        try: return one(t,nb,x)
        except Exception as e: err.append(repr(e)[:90]);return None
    with ThreadPoolExecutor(40) as ex: R=[r for r in ex.map(g,im) if r]
    R=np.array(sorted(R));np.save(fn,R)
    print(t["name"],"images",len(im),"good",len(R),"err",len(err),err[:1],"medSN %.1f"%np.median(R[:,2]/R[:,3]),"nb",int(R[:,7].max()),flush=True);return R
if __name__=="__main__":
    T=json.load(open("targets.json"));T0=time.time()
    sel=sys.argv[1:]
    for t in T:
        if sel and not any(s in t["name"] for s in sel): continue
        if time.time()-T0>5000: print("PAUSE");break
        try: run(t)
        except Exception as e: print("FAIL",t["name"],repr(e)[:150],flush=True)
