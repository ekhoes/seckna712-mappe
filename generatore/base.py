# la mappa leggera di tutta l'Italia: rilievo fino al livello 12, foto fino al 13. Fuori dai confini: Copernicus DEM e foto Sentinel-2 (ESA WorldCover)
import sys,os,time,glob,numpy as np,multiprocessing as mp,concurrent.futures as cf,rasterio
from rasterio.warp import reproject,Resampling; from rasterio.transform import from_origin; from PIL import Image
from comune import *; from pacco import *; import foto,rilievo
IT=unary_union(list(FE.values())); t0=time.time()
X0,X1=tx(BB[0],8)<<3,(tx(BB[2],8)+1)<<3; Y0,Y1=ty(BB[3],8)<<3,(ty(BB[1],8)+1)<<3          # in riquadri di livello 11, multipli di 8
def fuori(a):
    """Sentinel-2 su un quadro di livello 8, alla risoluzione del livello 11"""
    x,y=a; o=np.zeros((2048,2048,4),'f4'); s=2*R/2**11/256; T=from_origin(x*2*R/2**8-R,R-y*2*R/2**8,s,s); b=quadro(8,x,y).bounds; c=np.zeros((2048,2048),'f4')
    if IT.contains(quadro(8,x,y)): return a,None
    for la_ in range(math.floor(b[1]),math.ceil(b[3])):
        for lo_ in range(math.floor(b[0]),math.ceil(b[2])):
            u=f'/vsicurl/https://esa-worldcover-s2.s3.amazonaws.com/rgbnir/2021/N{la_:02d}/ESA_WorldCover_10m_2021_v200_N{la_:02d}E{lo_:03d}_S2RGBNIR.tif'
            for k in range(3):
                try:
                    with rasterio.open(u,overview_level=2) as d:
                        m=np.full((4,2048,2048),0,'f4'); reproject(d.read([1,2,3,4]).astype('f4'),m,src_transform=d.transform,src_crs=d.crs,src_nodata=0,dst_transform=T,dst_crs=3857,dst_nodata=0,resampling=Resampling.bilinear)
                    k_=(o[...,0]==0)&(m[0]>0); o[k_]=np.moveaxis(m,0,-1)[k_]; break
                except rasterio.errors.RasterioIOError as e:
                    if '404' in str(e) or 'does not exist' in str(e) or 'not recognized' in str(e): break
                    time.sleep(2)
    neve=np.False_; vuo=o[...,0]==0                           # buchi sui ghiacciai (nuvole perenni): li riempie la neve attorno
    if not vuo.all() and b[1]>43:             # non sulle coste africane, chiare come la neve
        from scipy.ndimage import gaussian_filter as gf
        w=gf((~vuo).astype('f4'),40,truncate=5)+1e-6; m=np.stack([gf(o[...,k],40,truncate=5)/w for k in range(4)],-1); neve=(m[...,0]>2300)&(w>1e-4); n=vuo&neve; o[n]=np.maximum(m[n],[6000,6200,6400,5000])
    ac=(o[...,1]-o[...,3])/np.maximum(o[...,1]+o[...,3],1)>.1; ac&=(o[...,3]<1500)&~neve  # la neve in ombra non e' acqua
    v=(o[...,0]>0)&~ac
    f=np.clip(o[...,:3]/1e4,0,1); f=np.clip(f*[1.0,1.0,1.12]*3.1,0,1)**(1/1.9)*235; r=np.tile(foto.MARE,(2048,2048,1)).astype('f4'); r[v]=f[v]
    # l'acqua dolce resta scura, il mare ha il suo colore
    return a,np.clip(r,0,255).astype('u1')
BA={}
def basso(t):
    X,Y=t; z,F,ox,oy,s=(BA[k] for k in('z','F','ox','oy','s')); G=rilievo.G; q=2*R/2**z/G
    i=np.round((X*2*R/2**z-R+np.arange(-1,G+2)*q-ox)/s).astype(int); j=np.round((oy-(R-Y*2*R/2**z-np.arange(-1,G+2)*q))/s).astype(int)
    oi=(i>=0)&(i<F.shape[1]);oj=(j>=0)&(j<F.shape[0]); H=F[j.clip(0,F.shape[0]-1)][:,i.clip(0,F.shape[1]-1)]*(oj[:,None]&oi[None])
    return chiave(RIL,z,X,2**z-1-Y),rilievo.tile(z,X,Y,H.astype('f4'))[0]
def main():
    os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif',GDAL_HTTP_MAX_RETRY='4'); os.makedirs('uscita',exist_ok=True)
    rilievo.fonti(BB); rilievo.bounds(); P=[]
    # ---- rilievo
    q12=quadri(IT.buffer(.06),12); G=rilievo.G; W=np.zeros(((Y1-Y0)*G+1,(X1-X0)*G+1),'f4'); s=2*R/2**11/G; ox=X0*2*R/2**11-R; oy=R-Y0*2*R/2**11
    with mp.get_context('fork').Pool(4) as p:
        for o in p.imap_unordered(rilievo.blocco,rilievo.blocchi([(12,x,y) for x,y in q12],10)): P+=[(chiave(RIL,z,x,2**z-1-y),d) for z,x,y,d in o]
        print('rilievo 12',len(P),sum(len(d) for _,d in P),round(time.time()-t0),flush=True)
        J=[(i,j) for j in range(0,Y1-Y0,4) for i in range(0,X1-X0,4)]
        for (i,j),w in zip(J,p.starmap(rilievo.warp,[(ox+i*G*s,oy-j*G*s,4*G+1,s,Resampling.average) for i,j in J],chunksize=1)): W[j*G:j*G+4*G+1,i*G:i*G+4*G+1]=w
    from scipy.ndimage import uniform_filter
    for z in range(11,-1,-1):
        k=2**(11-z); BA.update(z=z,F=uniform_filter(W,k) if 1<k<=64 else (BA['F'] if k>64 else W),ox=ox,oy=oy,s=s); n0=len(P)
        J=[(X,Y) for X in range(X0>>(11-z),((X1-1)>>(11-z))+1) for Y in range(Y0>>(11-z),((Y1-1)>>(11-z))+1)]
        if len(J)>20:
            with mp.get_context('fork').Pool(4) as p: P+=p.map(basso,J,chunksize=8)
        else: P+=[basso(t) for t in J]
        print('rilievo',z,len(P)-n0,sum(len(d) for _,d in P[n0:]),round(time.time()-t0),flush=True)
    nr=sum(len(d) for _,d in P); print('rilievo in tutto',nr,flush=True); BA.clear(); del W
    # ---- foto
    M=np.empty(((Y1-Y0)*256,(X1-X0)*256,3),'u1')
    with cf.ThreadPoolExecutor(6) as ex:
        for (x,y),m in ex.map(fuori,[(x,y) for x in range(X0>>3,X1>>3) for y in range(Y0>>3,Y1>>3)]):
            M[((y<<3)-Y0)*256:((y<<3)-Y0)*256+2048,((x<<3)-X0)*256:((x<<3)-X0)*256+2048]=foto.MARE if m is None else m
    print('fuori dai confini',round(time.time()-t0),flush=True)
    q13=quadri(IT.buffer(.05),13); q12=sorted({(x>>1,y>>1) for x,y in q13}); T=[(2*x+i,2*y+j) for x,y in q12 for i in(0,1) for j in(0,1)]; D={}
    def un(t):
        a=foto.agea(13,*t,(2023,2022,2024)); x,y=t; i,j=x*64-X0*256,y*64-Y0*256; sotto=foto.su(M[j:j+64,i:i+64],4)
        if a is None: return t,sotto,False
        al=a[...,3:].astype('f4')/255; return t,a[...,:3]*al+sotto*(1-al),True
    N=[]
    with cf.ThreadPoolExecutor(20) as ex:
        for i in range(0,len(T),2000):
            for (x,y),a,vero in ex.map(un,T[i:i+2000]):
                if vero: P.append((chiave(FOT,13,x,2**13-1-y),foto.web(a,68)))
                D[(x,y)]=foto.meta(a).astype('u1'); N.append(((x,y),foto.meta(foto.meta(a)).astype('u1')))
            pc=int(100*min(len(T),i+2000)/len(T)); print(f'foto {pc}%',round(time.time()-t0),flush=True)
    for (x,y),a in N: i,j=x*64-X0*256,y*64-Y0*256; M[j:j+64,i:i+64]=a
    for x,y in q12:
        m=np.empty((256,256,3),'u1')
        for i in(0,1):
            for j in(0,1): m[j*128:j*128+128,i*128:i*128+128]=D[(2*x+i,2*y+j)]
        P.append((chiave(FOT,12,x,2**12-1-y),foto.web(m,68)))
    Image.fromarray(M[::16,::16]).save('uscita/anteprima.jpg')
    for z in range(11,7,-1):
        if z<11: h,w=M.shape[:2]; M=np.concatenate([foto.meta(M[i:i+4096]) .astype('u1') for i in range(0,h,4096)])
        for i in range(M.shape[1]//256):
            for j in range(M.shape[0]//256): P.append((chiave(FOT,z,(X0>>(11-z))+i,2**z-1-(Y0>>(11-z))-j),foto.web(M[j*256:j*256+256,i*256:i*256+256],70)))
    C={((X0>>3)+i,(Y0>>3)+j):M[j*256:j*256+256,i*256:i*256+256].astype('f4') for i in range(M.shape[1]//256) for j in range(M.shape[0]//256)}
    for z in range(7,-1,-1):
        E={}
        for (x,y),v in C.items(): t=E.setdefault((x>>1,y>>1),np.tile(foto.MARE,(512,512,1))); t[(y&1)*256:(y&1)*256+256,(x&1)*256:(x&1)*256+256]=v
        C={k:foto.meta(v) for k,v in E.items()}; P+=[(chiave(FOT,z,x,2**z-1-y),foto.web(v,80)) for (x,y),v in C.items()]
    P.append((chiave(TXT,0,0,E_INFO),f'Italia|{versione('Italia')}|1|1|base'.encode()))
    print('uscita/Italia.mappa',scrivi('uscita/Italia.mappa',P),round(time.time()-t0),flush=True)
if __name__=='__main__': main()
