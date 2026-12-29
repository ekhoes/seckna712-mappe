# il rilievo: da TINITALY (10 m) ai triangoli "quantized-mesh" di Cesium. Fuori dall'Italia: Copernicus DEM a 90 m
import numpy as np,json,struct,math,gzip,re,os,glob,concurrent.futures as cf
import rasterio; from rasterio.warp import reproject,Resampling,transform_bounds; from rasterio.transform import from_origin
from pymartini import Martini
from comune import *
G=256
geo=np.array(json.load(open(QUI+'/geoide.json')))      # geoide EGM96: ogni 0,25 gradi, da 5,75 E 35 N
def geoid(a,o):
    u=np.clip((np.asarray(o)-5.75)/.25,0,geo.shape[1]-1.001);v=np.clip((np.asarray(a)-35)/.25,0,geo.shape[0]-1.001);i=u.astype(int);j=v.astype(int);f=u-i;g=v-j
    return (geo[j,i]*(1-f)+geo[j,i+1]*f)*(1-g)+(geo[j+1,i]*(1-f)+geo[j+1,i+1]*f)*g
def lat(y,z): return np.degrees(np.arctan(np.sinh(np.pi*(1-2*np.asarray(y,float)/2**z))))
BND=[]
def fonti(b):
    """scarica le quote che servono a un rettangolo (gradi)"""
    os.makedirs('dem',exist_ok=True); os.makedirs('cop',exist_ok=True)
    from pyproj import Transformer; t=Transformer.from_crs(32632,4326,always_xy=True)
    N=open(QUI+'/tinitaly.txt').read().split()
    V=[]
    for l in N:
        n=int(l[1:4])*10000;e=int(l[4:6])*10000+(1000000 if l[0]=='e' else 0); c=[t.transform(e+i*50000,n+j*50000) for i in(0,1) for j in(0,1)]
        if min(p[0] for p in c)-.05<b[2] and max(p[0] for p in c)+.05>b[0] and min(p[1] for p in c)-.05<b[3] and max(p[1] for p in c)+.05>b[1]: V.append(l)
    C=[f'Copernicus_DSM_COG_30_N{a:02d}_00_E{o:03d}_00_DEM' for a in range(math.floor(b[1]),math.ceil(b[3])) for o in range(math.floor(b[0]),math.ceil(b[2]))]
    J=[(f'https://tinitaly.pi.ingv.it/data_1.1/{l}_s10/{l}_s10.zip',f'dem/{l}.zip') for l in V]+[(f'https://copernicus-dem-90m.s3.amazonaws.com/{c}/{c}.tif',f'cop/{c}.tif') for c in C]
    with cf.ThreadPoolExecutor(5) as ex: list(ex.map(lambda j:os.path.exists(j[1]) or prendi(*j),J))
    print('quote:',len(V),'TINITALY,',len(glob.glob('cop/*.tif')),'Copernicus',flush=True)
def bounds():
    for f in sorted(glob.glob('dem/*.zip')): l=os.path.basename(f)[:-4]; BND.append(f"zip://{f}!{l}_s10/{l}_s10.tif")
    BND.extend(sorted(glob.glob('cop/*.tif')))                # per ultime: riempiono solo i vuoti
    for i,t in enumerate(BND):
        with rasterio.open(t) as d: BND[i]=(t,transform_bounds(d.crs,3857,*d.bounds))
def warp(x0,y0,n,sp,rs):
    """vertici in (x0+i*sp, y0-j*sp)"""
    if not BND: bounds()
    o=np.full((n,n) if np.isscalar(n) else n,-9999,'f4'); T=from_origin(x0-sp/2,y0+sp/2,sp,sp)
    x1=x0+o.shape[1]*sp; y1=y0-o.shape[0]*sp
    for t,b in BND:
        if b[0]>x1 or b[2]<x0 or b[1]>y0 or b[3]<y1: continue
        if o.min()>-900: break
        with rasterio.open(t) as d:
            a=np.full_like(o,-9999); reproject(rasterio.band(d,1),a,dst_transform=T,dst_crs=3857,src_nodata=d.nodata,resampling=rs if t[0]=='z' else Resampling.bilinear,dst_nodata=-9999); o=np.where((o<-900)&(a>-900),a,o)
    return np.where(o<-900,0,o)
RW=[(min(p[1],p[3]),min(p[2],p[4]),max(p[1],p[3]),max(p[2],p[4])) for p in PISTE]
def campo(w,s,e,n): d=.012; return any(r[0]-d<e and r[2]+d>w and r[1]-d<n and r[3]+d>s for r in RW)
A=6378137.;E2=0.00669437999014
def ecef(la,lo,h):
    la=np.radians(la);lo=np.radians(lo);N=A/np.sqrt(1-E2*np.sin(la)**2)
    return np.stack([(N+h)*np.cos(la)*np.cos(lo),(N+h)*np.cos(la)*np.sin(lo),(N*(1-E2)+h)*np.sin(la)],-1)
def zz(a): d=np.diff(a,prepend=0).astype('i4'); return ((d<<1)^(d>>31)).astype('<u2').tobytes()
def octe(n):
    n=n/np.abs(n).sum(-1,keepdims=True); x,y=n[:,0].copy(),n[:,1].copy(); s=lambda v:np.where(v>=0,1,-1); m=n[:,2]<0
    X=np.where(m,(1-np.abs(y))*s(x),x);Y=np.where(m,(1-np.abs(x))*s(y),y)
    return np.round((np.stack([X,Y],-1)*.5+.5)*255).astype('u1')
lo_=lo
MT=Martini(G+1)
ERR={14:1.5,13:3,12:9,11:16,10:30}
def tile(z,x,y,H):
    """H: (G+3)^2 quote ortometriche con un bordo"""
    w,e=lo_(x,z),lo_(x+1,z);n,s=float(lat(y,z)),float(lat(y+1,z))
    h=H[1:-1,1:-1].astype('f4'); er=ERR.get(z,16*2**(10-z)) if z<10 or z in ERR else .7
    if z==14 and campo(w,s,e,n): er=.05
    g_=np.arange(G+1)-G/2; c_=2*R/2**z/G*math.cos(math.radians((n+s)/2)); cu=-((g_[None]*c_)**2+(g_[:,None]*c_)**2)/(2*6371000)   # la Terra e' curva: senza questo i pezzi grandi sarebbero lastre piatte
    v,t=MT.create_tile(np.ascontiguousarray((h+cu).astype('f4'))).get_mesh(er); v=v.reshape(-1,2).astype(int);t=t.reshape(-1,3).astype(int)
    ci,ri=v[:,0],v[:,1]
    lo=w+(e-w)*ci/G; la=lat(y+ri/G,z); hh=h[ri,ci]+geoid(la,lo)
    # normali dal rilievo pieno
    sp=2*R/2**z/G*np.cos(np.radians(la)); gx=(H[ri+1,ci+2]-H[ri+1,ci])/(2*sp);gy=(H[ri,ci+1]-H[ri+2,ci+1])/(2*sp)
    L=np.radians(lo);F=np.radians(la);E_=np.stack([-np.sin(L),np.cos(L),0*L],-1);N_=np.stack([-np.sin(F)*np.cos(L),-np.sin(F)*np.sin(L),np.cos(F)],-1);U=np.stack([np.cos(F)*np.cos(L),np.cos(F)*np.sin(L),np.sin(F)],-1)
    nn=U-gx[:,None]*E_-gy[:,None]*N_; nn/=np.linalg.norm(nn,axis=1,keepdims=True)
    # ordine antiorario visto dall'alto
    a,b,c=t[:,0],t[:,1],t[:,2]; ar=(ci[b]-ci[a])*(-(ri[c]-ri[a]))-(ci[c]-ci[a])*(-(ri[b]-ri[a])); t[ar<0]=t[ar<0][:,[0,2,1]]
    # vertici nell'ordine di prima comparsa
    f=t.ravel();_,i=np.unique(f,return_index=True);o=f[np.sort(i)];m=np.empty(len(v),int);m[o]=np.arange(len(o));t=m[t]
    ci,ri,lo,la,hh,nn=ci[o],ri[o],lo[o],la[o],hh[o],nn[o]
    P=ecef(la,lo,hh);C=(P.min(0)+P.max(0))/2;r=np.linalg.norm(P-C,axis=1).max(); mn,mx=float(hh.min()),float(hh.max())
    # punto d'occlusione dell'orizzonte
    ab=np.array([A,A,A*math.sqrt(1-E2)]);q=P/ab;D=C/ab;D/=np.linalg.norm(D);mg2=np.maximum((q**2).sum(1),1);mg=np.sqrt(mg2);cs=np.clip(q@D/mg,-1,1);sn=np.sqrt(1-cs**2);sb=np.sqrt(mg2-1)/mg;cb=1/mg
    den=cs*cb-sn*sb;occ=D*(1/np.where(den>1e-6,den,1e-6)).max() if z>5 else D*1e3
    U_=np.round((lo-w)/(e-w)*32767).astype(int);V_=np.round((la-s)/(n-s)*32767).clip(0,32767).astype(int);Q=np.round((hh-mn)/max(mx-mn,1e-6)*32767).astype(int)
    V_[ri==0]=32767;V_[ri==G]=0
    b=struct.pack('<3d2f4d3d',*C,mn,mx,*C,r,*occ)+struct.pack('<I',len(U_))+zz(U_)+zz(V_)+zz(Q)
    big=len(U_)>65536; k=4 if big else 2
    b+=b'\0'*(-len(b)%k)
    f=t.ravel();hi=np.maximum.accumulate(np.concatenate([[-1],f]))[:-1]+1
    dt='<u4' if big else '<u2'; b+=struct.pack('<I',len(t))+(hi-f).astype(dt).tobytes()
    for I in(np.where(ci==0)[0][np.argsort(ri[ci==0])],np.where(ri==G)[0][np.argsort(ci[ri==G])],np.where(ci==G)[0][np.argsort(-ri[ci==G])],np.where(ri==0)[0][np.argsort(-ci[ri==0])]): b+=struct.pack('<I',len(I))+I.astype(dt).tobytes()
    N8=octe(nn).tobytes(); b+=struct.pack('<BI',1,len(N8))+N8
    return gzip.compress(b,9),len(t)
def blocco(a):
    """riquadro madre zt e, sotto di lui, i riquadri voluti: a volte solo una parte"""
    x,y,zt,vuole=a; zs=sorted({t[0] for t in vuole}); zm=max(zs); n=2**(zm-zt)*G; sp=2*R/2**zm/G; o=[]
    pad=2**(zm-min(zs)); H=warp(x*2*R/2**zt-R-pad*sp,R-y*2*R/2**zt+pad*sp,n+1+2*pad,sp,Resampling.cubic if zm>=13 else Resampling.average)
    for z,X,Y in vuole:
        k=2**(zm-z); h=H[pad%k::k,pad%k::k]; p=pad//k; i=(X-(x<<(z-zt)))*G+p-1;j=(Y-(y<<(z-zt)))*G+p-1
        o.append((z,X,Y,tile(z,X,Y,h[j:j+G+3,i:i+G+3])[0]))
    return o
def blocchi(T,zt):
    D={}
    for z,x,y in T: D.setdefault((x>>(z-zt),y>>(z-zt)),[]).append((z,x,y))
    return [(*k,zt,v) for k,v in D.items()]
