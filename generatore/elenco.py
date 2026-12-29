# python elenco.py <scheda.txt ...>: mette le schede nell'elenco che il gioco legge
import sys,os
f='elenco.txt'; V={}
def leggi(t):
    k=None
    for r in t.splitlines():
        if r.startswith('regione|'): k=r.split('|')[1]; V[k]=[]
        if k and r.strip(): V[k].append(r)
if os.path.exists(f): leggi(open(f).read())
for s in sys.argv[1:]: leggi(open(s).read())
open(f,'w').write('SECKNA-MAPPE 1\n'+''.join('\n'.join(V[k])+'\n' for k in sorted(V,key=lambda k:(k!='Italia',k))))
