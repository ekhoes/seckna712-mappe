# python costruisci.py <regione> <parte>   scrive uscita/<Regione>-<parte>.mappa (foto e rilievo) e uscita/<Regione>-<parte>.case (edifici da unire)
import sys,os,time,json,pickle,multiprocessing as mp,concurrent.futures as cf,numpy as np
from comune import *; from pacco import *; import foto,rilievo,edifici
def nomefile(r): return ''.join(c for c in r if c.isalpha() or c=='-').replace('à','a')
def _case(k): return edifici.fai(k)
def main(reg,k,prova=False):
    os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif,.zip',GDAL_HTTP_MAX_RETRY='4')
    t0=time.time(); G=parti(reg); zone=set(G[k-1]); p=FE[reg].buffer(ORLO); anni=ANNI.get(reg,(2022,2023,2024))
    if prova: zone={sorted(zone)[int(sys.argv[4]) if len(sys.argv)>4 else 0]}
    dentro=lambda T,z:[t for t in T if (t[0]>>(z-10),t[1]>>(z-10)) in zone]
    q=unary_union([quadro(10,*t) for t in zone]).intersection(p); print(reg,k,'di',len(G),round(km2(q)),'km2',flush=True)
    dir='lavoro'; os.makedirs('uscita',exist_ok=True)
    b=unary_union([quadro(10,*t) for t in zone]).buffer(.03).bounds; rilievo.fonti(b); rilievo.bounds()
    T17=dentro(quadri(q,17),17); T14=dentro(quadri(q,14),14); T13=sorted({(x>>1,y>>1) for x,y in T14}); T18=foto.alti(q,{(x,y) for x,y in zone})
    print('riquadri: 17 =',len(T17),' 18 =',len(T18),' 14 =',len(T14),flush=True)
    per={}
    for x,y in T17: per.setdefault((x>>3,y>>3),[]).append((x,y))
    pezzi=[]; f16={}; fatto=[0]; tot=len(T17)+len(T18)
    with cf.ThreadPoolExecutor(24) as ex, mp.get_context('fork').Pool(4) as pool:
        base=dict(zip(T13,ex.map(lambda t:foto.agea(13,*t,anni),T13)))
        # oltre confine le foto AGEA finiscono: sotto ci vanno quelle dal satellite, come nella mappa di base
        import base as italia
        S8=dict(ex.map(italia.fuori,sorted({(x>>2,y>>2) for x,y in zone})))
        def fondo(x,y):
            f=S8[x>>6,y>>6]; i,j=(x&63)*32,(y&63)*32; f=np.tile(foto.MARE,(256,256,1)) if f is None else foto.su(f[j:j+32,i:i+32],8); m=base.get((x>>1,y>>1))
            if m is None: return f
            m=np.asarray(m).astype('f4'); i,j=(x&1)*128,(y&1)*128; m=foto.su(m[j:j+128,i:i+128],2); al=m[...,3:]/255; return m[...,:3]*al+f*(1-al)
        K=sorted(per); attesa=[]; ult=-1
        for i in range(0,len(K),24):          # a gruppi, cosi' la memoria resta bassa
            g=K[i:i+24]; L=[(k_,t) for k_ in g for t in per[k_]]; R=list(ex.map(lambda a:foto.diciassette(*a[1],anni),L)); D={k_:{} for k_ in g}
            for (k_,t),m in zip(L,R): D[k_][t]=m
            attesa.append((g,pool.map_async(foto.madre,[(*k_,D[k_],fondo(*k_)) for k_ in g],chunksize=1))); fatto[0]+=len(L)
            while attesa and (len(attesa)>3 or i+24>=len(K)):
                g_,r=attesa.pop(0)
                for k_,(o,b16) in zip(g_,r.get()):
                    pezzi+=[(chiave(FOT,z,x,2**z-1-y),d) for z,x,y,d in o]
                    if b16 is not None: f16[k_]=b16
            pc_=int(100*fatto[0]/tot)
            if pc_//5!=ult: ult=pc_//5; print(f'foto {pc_}%  {"▓"*(pc_//5)}{"░"*(20-pc_//5)}  {round(time.time()-t0)} s',flush=True)
        for i in range(0,len(T18),4000):
            L=T18[i:i+4000]
            for (x,y),m in zip(L,ex.map(lambda t:foto.agea(18,*t,anni),L)):
                if m is not None and m[...,3].min()>=128: pezzi.append((chiave(FOT,18,x,2**18-1-y),foto.web(m[...,:3].astype('f4'),foto.Q[18])))
        nf=sum(len(d) for _,d in pezzi); print('foto',len(pezzi),nf,round(time.time()-t0),'s',flush=True)
        J=rilievo.blocchi([(14,x,y) for x,y in T14]+[(13,x,y) for x,y in T13],11)
        for o in pool.imap_unordered(rilievo.blocco,J): pezzi+=[(chiave(RIL,z,x,2**z-1-y),d) for z,x,y,d in o]
        print('rilievo',sum(len(d) for _,d in pezzi)-nf,round(time.time()-t0),'s',flush=True)
    n=f'uscita/{nomefile(reg)}-{k}.mappa'; print(n,scrivi(n,pezzi),flush=True); del pezzi
    T=edifici.scarica(FE[reg].intersection(unary_union([quadro(10,*t) for t in zone])).bounds)
    def tetto(x,y):                           # la foto di livello 16 di un punto
        m=f16.get((x>>2,y>>2)); return None if m is None else m[(y&3)*256:(y&3)*256+256,(x&3)*256:(x&3)*256+256]
    K,n=edifici.prepara(T,FE[reg],zone,tetto); C=[]
    if K:
        with mp.get_context('fork').Pool(4) as pool:
            for key,i,g,_ in pool.imap_unordered(_case,K,chunksize=1):
                if i: C.append((key,i,g))
    pickle.dump(C,open(f'uscita/{nomefile(reg)}-{k}.case','wb')); print('edifici',n,sum(len(c[2]) for c in C),round(time.time()-t0),'s',flush=True)
if __name__=='__main__': main(sys.argv[1],int(sys.argv[2]),len(sys.argv)>3)
