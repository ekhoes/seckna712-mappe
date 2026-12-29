# dice a GitHub quanti lavori fare per le regioni chieste
import sys,json; from comune import *
r=[x.strip() for x in sys.argv[1].split(',') if x.strip()]; r=list(FE) if r==['tutte'] else r
for x in r:
    if x!='Italia' and x not in FE: sys.exit(f'Regione sconosciuta: {x}. Scegli tra: Italia, '+', '.join(FE))
print('regioni='+json.dumps(r,ensure_ascii=False)); print('lavori='+json.dumps([dict(regione=x,parte=k,parti=(1 if x=='Italia' else len(parti(x)))) for x in r for k in range(1,(1 if x=='Italia' else len(parti(x)))+1)],ensure_ascii=False))
