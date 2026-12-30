# misure e riquadri in comune fra tutti i programmi
import json,math,os,time,threading,requests,sys
from shapely.geometry import shape,box; from shapely.prepared import prep; from shapely.ops import unary_union
QUI=os.path.dirname(os.path.abspath(__file__)); R=6378137*math.pi
FE={f['properties']['reg_name'].split('/')[0]:shape(f['geometry']).buffer(0) for f in json.load(open(QUI+'/regioni.json'))['features']}
BB=(6.0,35.2,19.2,47.4)                      # la mappa di base
ANNI={'Lazio':(2023,2022,2024)}              # quale volo guardare per primo
ORLO=.02
VERSIONI={'Campania':3,'Italia':3}            # Italia 3: foto fino al livello 14. Campania 3: dove AGEA non ha il livello 17 si usa il 16
def versione(r): return VERSIONI.get(r,2)
FONTI='Foto: AGEA 2022-2024, CC BY 4.0. Rilievo: TINITALY 1.1, INGV, CC BY 4.0. Edifici: OpenStreetMap contributors, Overture Maps Foundation, Microsoft, ODbL.'
def tx(l,z): return int((l+180)/360*2**z)
def ty(a,z): return int((1-math.asinh(math.tan(math.radians(a)))/math.pi)/2*2**z)
def lo(x,z): return x/2**z*360-180
def la(y,z): return math.degrees(math.atan(math.sinh(math.pi*(1-2*y/2**z))))
def quadro(z,x,y): return box(lo(x,z),la(y+1,z),lo(x+1,z),la(y,z))
def quadri(p,z,zb=10):
    """tutti i riquadri z che toccano p, scendendo dai grandi"""
    P=prep(p); a,b,c,d=p.bounds; zb=min(z,zb); q=[(x,y) for x in range(tx(a,zb),tx(c,zb)+1) for y in range(ty(d,zb),ty(b,zb)+1)]
    q=[t for t in q if P.intersects(quadro(zb,*t))]
    for k in range(zb+1,z+1):
        o=[]
        for x,y in q:
            dentro=P.contains(quadro(k-1,x,y))
            for t in((2*x,2*y),(2*x+1,2*y),(2*x,2*y+1),(2*x+1,2*y+1)):
                if dentro or P.intersects(quadro(k,*t)): o.append(t)
        q=o
    return q
def km2(g):
    b=g.bounds; return g.area*111.32*110.9*math.cos(math.radians((b[1]+b[3])/2)) if not g.is_empty else 0
def parti(nome,tetto=3000):
    """divide una regione in gruppi di riquadri di livello 10, ciascuno un file da meno di un gigabyte circa"""
    p=FE[nome].buffer(ORLO); q=quadri(p,10); q.sort(key=lambda t:(t[0]//2,-t[1] if t[0]//2%2 else t[1],t[0]))
    a=[km2(p.intersection(quadro(10,*t))) for t in q]; n=max(1,math.ceil(sum(a)/tetto)); s=sum(a)/n; G=[[] for _ in range(n)]; k=0
    for t,v in zip(q,a): G[min(n-1,int((k+v/2)/s))].append(t); k+=v
    return [g for g in G if g]
_L=threading.local()
def prendi(u,file=None,volte=7):
    """b'' se non esiste"""
    if not hasattr(_L,'s'): _L.s=requests.Session()
    for k in range(volte):
        try:
            r=_L.s.get(u,timeout=60 if file is None else 600)
            if r.status_code in(403,404): return b''
            if r.status_code==200:
                if file is None: return r.content
                open(file+'.p','wb').write(r.content); os.rename(file+'.p',file); return b'1'
        except Exception as e: pass
        time.sleep(min(30,2**k))
    raise IOError('non risponde: '+u)
PISTE=json.load(open(QUI+'/piste.json'))      # [campo piccolo, lon1, lat1, lon2, lat2]
