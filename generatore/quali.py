# dice a GitHub quanti lavori fare per le regioni chieste. python quali.py "centro" [rifai]. Le regioni gia' pubblicate con questa versione si saltano
import sys,os,json; from comune import *
GRUPPI={'centro':['Toscana','Umbria','Marche','Lazio','Abruzzo'],'nord':["Valle d'Aosta",'Piemonte','Liguria','Lombardia','Trentino-Alto Adige','Veneto','Friuli-Venezia Giulia','Emilia-Romagna'],
    'sud':['Molise','Campania','Puglia','Basilicata','Calabria'],'isole':['Sicilia','Sardegna'],'tutte':['Italia']+list(FE)}
NOMI={x.lower():x for x in ['Italia',*FE]}; r=[]
for x in sys.argv[1].split(','):
    x=' '.join(x.lower().split())
    if not x: continue
    g=GRUPPI.get(x.removesuffix(' italia')) or ([NOMI[x]] if x in NOMI else sys.exit(f'Regione sconosciuta: {x}. Scegli tra: Italia, '+', '.join(FE)+'; oppure: '+', '.join(GRUPPI)))
    r+=[y for y in g if y not in r]
assert all(y in FE or y=='Italia' for g in GRUPPI.values() for y in g)
fatte=set()
e=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','elenco.txt')
if os.path.exists(e) and 'rifai' not in sys.argv[2:]:
    for l in open(e,encoding='utf8'):
        c=l.strip().split('|')
        if c[0]=='regione' and int(c[2])>=versione(c[1]): fatte.add(c[1])
salta=[x for x in r if x in fatte]; r=[x for x in r if x not in fatte]
if salta: print('Gia\' pubblicate, le salto: '+', '.join(salta),file=sys.stderr)
if not r: sys.exit('Tutte le regioni chieste sono gia\' pubblicate.')
print('regioni='+json.dumps(r,ensure_ascii=False)); print('lavori='+json.dumps([dict(regione=x,parte=k,parti=(1 if x=='Italia' else len(parti(x)))) for x in r for k in range(1,(1 if x=='Italia' else len(parti(x)))+1)],ensure_ascii=False))
