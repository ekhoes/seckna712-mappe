# gli edifici: contorni di Overture Maps, altezze stimate dove mancano, tetti colorati dalla foto
import requests,re,io,time,threading,pyarrow.parquet as pq,pyarrow as pa,pyarrow.compute as pc,concurrent.futures as cf
import numpy as np,shapely,mapbox_earcut as ec,json,struct,gzip,math
from collections import defaultdict
from comune import *; from rilievo import lat,geoid,ecef,warp,Resampling
lon=lo
OV="https://overturemaps-us-west-2.s3.amazonaws.com/"; L_=threading.local()
class F(io.RawIOBase):
    def __init__(s,u,n): s.u=u;s.n=n;s.p=0
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else s.p+o if w==1 else s.n+o; return s.p
    def read(s,k=-1):
        if k is None or k<0: k=s.n-s.p
        if k==0: return b''
        if not hasattr(L_,'s'): L_.s=requests.Session()
        for i in range(6):
            try:
                r=L_.s.get(s.u,headers={'Range':f'bytes={s.p}-{s.p+k-1}'},timeout=90)
                if r.status_code==206: break
            except Exception: pass
            time.sleep(2**i)
        else: raise IOError('Overture non risponde')
        s.p+=len(r.content); return r.content
    def readinto(s,b): d=s.read(len(b)); b[:len(d)]=d; return len(d)
def scarica(b):
    """edifici in un rettangolo di gradi, come tabella"""
    W,S,E,N=b; v=sorted(re.findall('<Prefix>release/([^</]*)/</Prefix>',requests.get(OV,params={'list-type':2,'delimiter':'/','prefix':'release/'}).text))[-1]
    P=f'release/{v}/theme=buildings/type=building/'; ks=[];tok=None; print('Overture',v,flush=True)
    while True:
        t=requests.get(OV,params={'list-type':2,'prefix':P,**({'continuation-token':tok} if tok else {})}).text
        ks+=re.findall(r'<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>',t); m=re.search('<NextContinuationToken>([^<]*)',t)
        if not m: break
        tok=m[1]
    def foot(k):
        f=pq.ParquetFile(F(OV+k[0],int(k[1]))); n=[f.schema.column(i).path for i in range(len(f.schema))]; a,b,c,d=[n.index('bbox.'+q) for q in('xmin','ymin','xmax','ymax')]; o=[]
        for g in range(f.num_row_groups):
            r=f.metadata.row_group(g); s=lambda i:r.column(i).statistics
            if s(a).min<E and s(c).max>W and s(b).min<N and s(d).max>S: o.append((k,g))
        return o
    def rd(x):
        k,g=x; t=pq.ParquetFile(F(OV+k[0],int(k[1]))).read_row_group(g,columns=['geometry','bbox','height','num_floors','min_height','is_underground'])
        bb=t['bbox'].combine_chunks(); x=pc.struct_field(bb,'xmin'); y=pc.struct_field(bb,'ymin')
        return t.filter(pc.and_(pc.and_(pc.greater(x,W),pc.less(x,E)),pc.and_(pc.greater(y,S),pc.less(y,N)))).drop(['bbox'])
    with cf.ThreadPoolExecutor(24) as ex: G=[x for y in ex.map(foot,ks) for x in y]
    with cf.ThreadPoolExecutor(6) as ex: T=pa.concat_tables(list(ex.map(rd,G)))
    print('edifici nel rettangolo',len(T),flush=True); return T
def prepara(T,reg,zone,foto_):
    """edifici della regione, raccolti in riquadri 14 (o 12 i piu' grandi)"""
    global GG,H,AR,GRP,foto
    foto=foto_; Z=14
    g=shapely.from_wkb(T['geometry'].to_numpy(zero_copy_only=False)); c=shapely.centroid(g); CX=shapely.get_x(c);CY=shapely.get_y(c)
    X=np.floor((CX+180)/360*2**Z).astype(int);Y=np.floor((1-np.arcsinh(np.tan(np.radians(CY)))/np.pi)/2*2**Z).astype(int)
    m=np.array([(a>>4,b>>4) in zone for a,b in zip(X.tolist(),Y.tolist())]); shapely.prepare(reg); m&=shapely.contains_xy(reg,CX,CY)
    T=T.filter(pa.array(m)); GG=g[m];CX=CX[m];CY=CY[m];X=X[m];Y=Y[m]; ident=np.floor(CX*1e6).astype(int)%1000003*7+np.floor(CY*1e6).astype(int)%1000003
    sot=T['is_underground'].to_numpy(zero_copy_only=False); mh=T['min_height'].to_numpy().astype(float)
    AR=shapely.area(GG)*np.cos(np.radians(CY))*111320*110900
    h=T['height'].to_numpy().astype(float);n=T['num_floors'].to_numpy().astype(float); n=np.where(n>60,np.nan,n)
    i=np.floor(CX/.003).astype(int);j=np.floor(CY/.00225).astype(int);key=i*1000000+j; u,inv=np.unique(key,return_inverse=True); fr=(np.bincount(inv,AR)/(250*250))[inv]
    d=np.where(fr>.33,np.where(AR>150,17,9),np.where(fr>.2,np.where(AR>200,12,7),np.where(AR>800,8,5.5))).astype(float)
    r=np.random.default_rng(3).uniform(.88,1.15,len(d)); H=np.where(np.isfinite(h),np.fmax(h,n*2.9),np.where(np.isfinite(n),n*3.3,d*r)).clip(2.5,220)
    ok=(AR>12)&(sot!=True)&~(np.nan_to_num(mh)>3); GRP=defaultdict(list); big=(AR>900)|(H>22)
    for q in np.where(ok)[0]: GRP[(12,int(X[q])>>2,int(Y[q])>>2) if big[q] else (14,int(X[q]),int(Y[q]))].append(q)
    return sorted(GRP,key=lambda k:-len(GRP[k])),int(ok.sum())
LIN=lambda c:(np.asarray(c,float)/255)**2.2
MURI=np.array([[222,196,158],[214,176,132],[231,216,190],[205,160,125],[226,205,175],[238,232,220],[200,186,168],[219,188,150]],float)
def fai(key):
    z,tx,ty=key; Q=GRP[key]
    n0,s0,w0,e0=float(lat(ty,z)),float(lat(ty+1,z)),lon(tx,z),lon(tx+1,z)
    ng=512 if z==12 else 192; sp=2*R/2**z/ng; mx=tx*2*R/2**z-R-8*sp; my=R-ty*2*R/2**z+8*sp; D=warp(mx,my,ng+17,sp,Resampling.bilinear)
    la0,lo0=(n0+s0)/2,(w0+e0)/2; C=ecef(np.array([la0]),np.array([lo0]),np.array([48.]))[0]
    a,b=math.radians(la0),math.radians(lo0); E=np.array([-math.sin(b),math.cos(b),0]);N=np.array([-math.sin(a)*math.cos(b),-math.sin(a)*math.sin(b),math.cos(a)]);U=np.array([math.cos(a)*math.cos(b),math.cos(a)*math.sin(b),math.sin(a)])
    V=[];NO=[];CO=[];I=[];nv=0
    def add(p,n,c,t):
        nonlocal nv; V.append(p);NO.append(np.broadcast_to(n,p.shape));CO.append(np.broadcast_to(c,p.shape));I.append(np.asarray(t)+nv);nv+=len(p)
    for q in Q:
        g=GG[q]; r=H[q]; rng=np.random.default_rng(int(q))
        g=shapely.simplify(g,5e-6 if AR[q]<900 else 1e-5)
        for P in (g.geoms if g.geom_type=='MultiPolygon' else [g]):
            if P.is_empty or P.geom_type!='Polygon' or P.area==0: continue
            P=shapely.geometry.polygon.orient(P); rings=[np.array(P.exterior.coords)[:-1,:2]]+[np.array(h.coords)[:-1,:2] for h in P.interiors if shapely.Polygon(h).area*8.2e9>25]
            ll=np.concatenate(rings)
            u=((ll[:,0]/180*R)-mx)/sp; v=(my-(np.arcsinh(np.tan(np.radians(ll[:,1])))/np.pi*R))/sp; i=u.astype(int).clip(0,ng+15);j=v.astype(int).clip(0,ng+15);f=u-i;gg=v-j
            zz=(D[j,i]*(1-f)+D[j,i+1]*f)*(1-gg)+(D[j+1,i]*(1-f)+D[j+1,i+1]*f)*gg; gd=geoid(ll[:,1],ll[:,0]); base=float((zz+gd).min())-2.5; top=float((zz+gd).mean())+r
            # colore del tetto dalla foto
            col=[]
            for px,py in(P.representative_point().coords[0],tuple((np.array(P.representative_point().coords[0])*2+ll[0])/3),tuple((np.array(P.representative_point().coords[0])*2+ll[len(rings[0])//2])/3)):
                fx=(px+180)/360*2**16;fy=(1-math.asinh(math.tan(math.radians(py)))/math.pi)/2*2**16; im=foto(int(fx),int(fy))
                if im is not None: col.append(im[int(fy%1*256),int(fx%1*256)])
            tet=np.median(col,0).astype(float) if col else np.array([176,140,118.]); tet=np.clip(tet*1.08,45,245)
            mur=(MURI[rng.integers(len(MURI))]*.75+tet*.25)*rng.uniform(.9,1.04) if AR[q]<4000 else tet*.4+np.array([200,200,198])*.6
            loc=lambda lo,la,h:(lambda d:np.stack([d@E,d@N,d@U],-1))(ecef(np.asarray(la),np.asarray(lo),np.asarray(h,float))-C)
            hb=loc(ll[:,0],ll[:,1],np.full(len(ll),base)); ht=loc(ll[:,0],ll[:,1],np.full(len(ll),top)); o=0
            for rg in rings:
                m=len(rg); A=hb[o:o+m];B=ht[o:o+m]; k=(np.arange(m)+1)%m; e=A[k]-A; ln=np.hypot(e[:,0],e[:,1]); nn=np.stack([e[:,1],-e[:,0],0*ln],-1)/np.maximum(ln,1e-6)[:,None]
                p=np.stack([A,A[k],B[k],B],1).reshape(-1,3); t=(np.arange(m)[:,None]*4+np.array([0,1,2,0,2,3])).ravel(); add(p,np.repeat(nn,4,0),LIN(mur),t); o+=m
            # tetto: a due falde sulle case piccole a quattro lati, piano sulle altre
            if len(ll)==4 and AR[q]<350 and r<13:
                L1=np.linalg.norm(ht[1]-ht[0]);L2=np.linalg.norm(ht[2]-ht[1]); W=ht if L1>=L2 else np.roll(ht,-1,0); al=min(L1,L2)*.2
                c1=(W[3]+W[0])/2+[0,0,al];c2=(W[1]+W[2])/2+[0,0,al]
                for p,t in((np.array([W[0],W[1],c2,c1]),[0,1,2,0,2,3]),(np.array([W[2],W[3],c1,c2]),[0,1,2,0,2,3]),(np.array([W[3],W[0],c1]),[0,1,2]),(np.array([W[1],W[2],c2]),[0,1,2])):
                    n=np.cross(p[1]-p[0],p[2]-p[0]); n/=max(np.linalg.norm(n),1e-9); add(p,n,LIN(tet if len(p)==4 else mur),t)
            else:
                t=ec.triangulate_float64(ht[:,:2],np.cumsum([len(x) for x in rings]).astype('u4')).reshape(-1,3).astype(int)
                if len(t):
                    s=ht[:,:2]; cr=(s[t[:,1],0]-s[t[:,0],0])*(s[t[:,2],1]-s[t[:,0],1])-(s[t[:,2],0]-s[t[:,0],0])*(s[t[:,1],1]-s[t[:,0],1]); t[cr<0]=t[cr<0][:,[0,2,1]]; add(ht,np.array([0,0,1.]),LIN(tet),t.ravel())
    if not V: return key,None,b'',0
    V=np.concatenate(V);NO=np.concatenate(NO);CO=np.concatenate(CO);I=np.concatenate(I)
    lo,hi=V.min(0),V.max(0); sc=np.maximum(hi-lo,.01)/65535
    # glTF ha Y in alto: (est, alto, -nord)
    q=np.zeros((len(V),4),'<u2'); q[:,0]=np.round((V[:,0]-lo[0])/sc[0]); q[:,1]=np.round((V[:,2]-lo[2])/sc[2]); q[:,2]=np.round((hi[1]-V[:,1])/sc[1])
    nq=np.zeros((len(V),4),'i1'); nq[:,0]=np.round(NO[:,0]*127);nq[:,1]=np.round(NO[:,2]*127);nq[:,2]=np.round(-NO[:,1]*127)
    cq=np.full((len(V),4),255,'u1'); cq[:,:3]=np.round(CO*255).clip(0,255)
    it='<u4' if len(V)>65535 else '<u2'; ib=I.astype(it).tobytes(); ib+=b'\0'*(-len(ib)%4); B=q.tobytes()+nq.tobytes()+cq.tobytes()+ib; n=len(V)
    # la scala sta nel nodo e le normali vanno corrette con l'inversa: le si pre-moltiplica
    S=[sc[0]*65535,sc[2]*65535,sc[1]*65535]; n3=np.stack([NO[:,0]*S[0],NO[:,2]*S[1],-NO[:,1]*S[2]],-1); n3/=np.linalg.norm(n3,axis=1,keepdims=True); nq[:,:3]=np.round(n3*127); B=q.tobytes()+nq.tobytes()+cq.tobytes()+ib
    J=dict(asset=dict(version='2.0',copyright='© OpenStreetMap contributors, Overture Maps Foundation, Microsoft'),extensionsUsed=['KHR_mesh_quantization'],extensionsRequired=['KHR_mesh_quantization'],scene=0,scenes=[dict(nodes=[0])],
      nodes=[dict(mesh=0,translation=[float(lo[0]),float(lo[2]),float(-hi[1])],scale=[float(v) for v in S])],
      materials=[dict(pbrMetallicRoughness=dict(baseColorFactor=[1,1,1,1],metallicFactor=0,roughnessFactor=.9))],
      meshes=[dict(primitives=[dict(attributes=dict(POSITION=0,NORMAL=1,COLOR_0=2),indices=3,material=0)])],
      accessors=[dict(bufferView=0,componentType=5123,normalized=True,count=n,type='VEC3',min=(q[:,:3].min(0)/65535).tolist() and [int(v) for v in q[:,:3].min(0)],max=[int(v) for v in q[:,:3].max(0)]),dict(bufferView=1,componentType=5120,normalized=True,count=n,type='VEC3'),dict(bufferView=2,componentType=5121,normalized=True,count=n,type='VEC4'),dict(bufferView=3,componentType=5125 if it=='<u4' else 5123,count=len(I),type='SCALAR')],
      bufferViews=[dict(buffer=0,byteOffset=0,byteLength=8*n,byteStride=8,target=34962),dict(buffer=0,byteOffset=8*n,byteLength=4*n,byteStride=4,target=34962),dict(buffer=0,byteOffset=12*n,byteLength=4*n,byteStride=4,target=34962),dict(buffer=0,byteOffset=16*n,byteLength=len(ib),target=34963)],buffers=[dict(byteLength=len(B))])
    j=json.dumps(J,separators=(',',':')).encode(); j+=b' '*(-len(j)%4); g=struct.pack('<4sII',b'glTF',2,28+len(j)+len(B))+struct.pack('<I4s',len(j),b'JSON')+j+struct.pack('<I4s',len(B),b'BIN\0')+B
    g=gzip.compress(g,9)
    T=[*E,0,*N,0,*U,0,*C,1]; box=[*((lo+hi)/2),(hi[0]-lo[0])/2,0,0,0,(hi[1]-lo[1])/2,0,0,0,(hi[2]-lo[2])/2]
    return key,(T,float(lo[2])+48,float(hi[2])+48),g,len(Q)

def tileset(R):
    """R: [((z,x,y),(trasformazione,h0,h1))]"""
    g=dict(R)
    def reg(z,x,y,h): d=math.radians; m=1e-5; return dict(region=[d(lon(x,z))-m,d(float(lat(y+1,z)))-m,d(lon(x+1,z))+m,d(float(lat(y,z)))+m,h[0]-60,h[1]+60])
    def nodo(z,x,y):
        ch=[]
        if z<14:
            for X in range(x<<2,(x+1)<<2):
                for Y in range(y<<2,(y+1)<<2):
                    c=nodo(z+2,X,Y)
                    if c: ch.append(c)
        q=g.get((z,x,y))
        if not ch and not q: return None
        hs=[c['h'] for c in ch]+([(q[1],q[2])] if q else []); h=(min(a for a,_ in hs),max(b for _,b in hs))
        n=dict(boundingVolume=reg(z,x,y,h),geometricError={10:300,12:70,14:0}[z],refine='ADD',h=h)
        if q: n['content']=dict(uri=f'{z}/{x}/{2**z-1-y}.glb'); n['transform']=list(q[0])
        if ch: n['children']=ch
        return n
    def pulisci(n):                          # la trasformazione di un padre vale anche per i figli: il contenuto dei padri va in un figlio a parte
        n.pop('h')
        for c in n.get('children',[]): pulisci(c)
        if 'transform' in n and n.get('children'):
            n['children'].insert(0,dict(boundingVolume=n['boundingVolume'],geometricError=0,refine='ADD',content=n.pop('content'),transform=n.pop('transform')))
        return n
    K=sorted({(x>>(z-10),y>>(z-10)) for z,x,y in g}); ch=[pulisci(nodo(10,*k)) for k in K]
    b=[c['boundingVolume']['region'] for c in ch]; r=[float(f(v)) for f,v in zip((min,min,max,max,min,max),zip(*b))]
    return dict(asset=dict(version='1.1',copyright=FONTI),geometricError=3000,root=dict(boundingVolume=dict(region=r),geometricError=2000,refine='ADD',children=ch)),r
