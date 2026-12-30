# le foto aeree AGEA: scaricate a piena grandezza, ricomposte ai livelli piu' larghi e compresse in WebP
import io,functools,numpy as np,time,concurrent.futures as cf
from PIL import Image
from comune import *
MARE=np.array([30,58,78],'f4'); st=[0,0]; t0=time.time()
def agea(z,x,y,anni):
    """RGBA 256x256 con i vuoti trasparenti, oppure None"""
    o=None
    for a in anni:
        c=prendi(f'https://geoportale.agea.gov.it/image/rest/services/AgEA/Ortofoto_AgEA_{a}/ImageServer/tile/{z}/{y}/{x}'); st[0]+=1; st[1]+=len(c)
        if st[0]%5000==0: print('foto',st,round(time.time()-t0),flush=True)
        if not c: continue
        m=np.array(Image.open(io.BytesIO(c)).convert('RGBA'))
        if m[...,3].max()<128: continue
        if o is None: o=m
        else: k=(o[...,3]<128)&(m[...,3]>=128); o[k]=m[k]
        if o[...,3].min()>=128: break
    return o
@functools.lru_cache(400)
def _sedici(x,y,anni): return agea(16,x,y,anni)
def diciassette(x,y,anni):
    """(foto, vera). In Basilicata e nel sud-est della Campania AGEA non ha il livello 17: si ingrandisce il 16, ma il 17 poi non si scrive"""
    m=agea(17,x,y,anni)
    if m is not None: return m,True
    m=_sedici(x>>1,y>>1,tuple(anni))
    if m is None: return None,False
    i,j=(x&1)*128,(y&1)*128; return np.array(Image.fromarray(m[j:j+128,i:i+128]).resize((256,256),Image.BICUBIC)),False
def web(a,q): b=io.BytesIO(); Image.fromarray(np.clip(a+.5,0,255).astype('u1')).save(b,'WEBP',quality=q,method=4); return b.getvalue()
def meta(a): h,w=a.shape[:2]; return a.reshape(h//2,2,w//2,2,-1).mean((1,3)).astype('f4')
def su(a,k): return np.asarray(Image.fromarray(np.clip(a,0,255).astype('u1')).resize((a.shape[1]*k,a.shape[0]*k),Image.BICUBIC)).astype('f4')
Q={14:62,15:58,16:54,17:48,18:52}
def madre(a):
    """un riquadro 14 con tutti i suoi figli 15, 16, 17. d17: {(x,y): (RGBA o None, vera)}. Rende i pezzi e la foto grande"""
    x,y,d17,base=a; big=None; have=set(); veri=set()
    for (X,Y),(m,vera) in d17.items():
        if m is None: continue
        if big is None: big=su(base,8) if base is not None else np.tile(MARE,(2048,2048,1))
        i,j=X-x*8,Y-y*8; al=m[...,3:].astype('f4')/255; s=np.s_[j*256:j*256+256,i*256:i*256+256]; big[s]=m[...,:3]*al+big[s]*(1-al); have.add((X,Y)); veri.update([(X,Y)] if vera else [])
    if big is None: return [],None
    o=[(17,X,Y,web(big[(Y-y*8)*256:(Y-y*8+1)*256,(X-x*8)*256:(X-x*8+1)*256],Q[17])) for X,Y in sorted(veri)]; L=big
    for z in(16,15,14):
        L=meta(L); s=2**(z-14); r=2**(17-z)
        for i in range(s):
            for j in range(s):
                if any((X-x*8)//r==i and (Y-y*8)//r==j for X,Y in have): o.append((z,x*s+i,y*s+j,web(L[j*256:j*256+256,i*256:i*256+256],Q[z])))
    return o,np.clip(meta(big),0,255).astype('u1')          # quella di livello 16 serve ai tetti
def alti(p,zone):
    """riquadri 18 attorno alle piste"""
    from shapely.geometry import LineString
    T=set()
    for pic,a,b,c,d in PISTE:
        g=LineString([(a,b),(c,d)]).buffer((400 if pic else 1000)/83000)
        if g.intersects(p): T.update(t for t in quadri(g,17,15) if (t[0]>>7,t[1]>>7) in zone)
    return sorted((2*x+i,2*y+j) for x,y in T for i in(0,1) for j in(0,1))
