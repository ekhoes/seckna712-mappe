# python unisci.py <regione> <cartella coi pezzi> <parti>: aggiunge a ogni parte la sua etichetta, unisce gli edifici e scrive la scheda per l'elenco
import sys,os,json,gzip,pickle,hashlib,glob,shutil
from comune import *; from pacco import *; from costruisci import nomefile
def scheda(nome,files):
    r=[f'regione|{nome}|{versione(nome)}|'+ANCHE]
    for f in files:
        h=hashlib.sha256()
        with open(f,'rb') as d:
            for b in iter(lambda:d.read(1<<22),b''): h.update(b)
        b=os.path.basename(f); r.append(f'file|{b}|{os.path.getsize(f)}|{h.hexdigest()}|https://github.com/ekhoes/seckna712-mappe/releases/download/{TAG}/{b}')
    open(f'pronti/{nomefile(nome)}.txt','w').write('\n'.join(r)+'\n'); print('\n'.join(r))
if __name__=='__main__':
    reg,dove=sys.argv[1],sys.argv[2]; n=nomefile(reg); TAG=f'{n}-{versione(reg)}'; os.makedirs('pronti',exist_ok=True); ANCHE='dettaglio'
    if reg=='Italia':
        ANCHE='base'; F=[shutil.move(f,'pronti/'+os.path.basename(f)) for f in sorted(glob.glob(dove+'/**/Italia-*.mappa',recursive=True))]; assert len(F)==2; scheda(reg,F); sys.exit()
    np_=len(parti(reg)); tot=np_+1; F=[]
    for k in range(1,np_+1):
        f=glob.glob(f'{dove}/**/{n}-{k}.mappa',recursive=True)[0]; o=f'pronti/{n}-{k}.mappa'
        def it():
            yield from leggi(f)
            yield chiave(TXT,0,0,E_INFO),f'{reg}|{versione(reg)}|{k}|{tot}|dettaglio'.encode()
        print(o,scrivi(o,it())); os.remove(f); F.append(o)
    C=[c for k in range(1,np_+1) for c in pickle.load(open(glob.glob(f'{dove}/**/{n}-{k}.case',recursive=True)[0],'rb'))]
    from edifici import tileset
    ts,b=tileset([(k,i) for k,i,_ in C]); o=f'pronti/{n}-edifici.mappa'
    def it():
        yield chiave(TXT,0,0,E_CASE),gzip.compress(json.dumps(ts,separators=(',',':')).encode(),9)
        yield chiave(TXT,0,0,E_INFO),(f'{reg}|{versione(reg)}|{tot}|{tot}|dettaglio|'+'|'.join('%.8f'%v for v in b)).encode()
        for (z,x,y),_,g in C: yield chiave(CAS,z,x,2**z-1-y),g
    print(o,scrivi(o,it())); F.append(o); scheda(reg,F)
