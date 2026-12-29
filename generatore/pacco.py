# mette insieme i pezzi in un file .mappa, che il gioco legge
import struct
RIL,FOT,CAS,TXT=1,2,3,15; E_CASE,E_INFO=2,5
def chiave(t,z,x,y): return t<<56|z<<48|x<<24|y      # y conta da sud
def scrivi(nome,pezzi):
    """pezzi: iteratore di (chiave, bytes)"""
    ind=[];p=20
    with open(nome,'wb') as f:
        f.write(b'\0'*20)
        for k,b in pezzi: f.write(b); ind.append((k,p,len(b))); p+=len(b)
        ind.sort(); assert len({i[0] for i in ind})==len(ind)
        f.write(b''.join(struct.pack('<QqI',*i) for i in ind)); f.seek(0); f.write(b'MAPPA1  '+struct.pack('<qI',p,len(ind)))
    return p+20*len(ind),len(ind)
def leggi(nome):
    f=open(nome,'rb'); h=f.read(20); assert h[:8]==b'MAPPA1  '; p,n=struct.unpack('<qI',h[8:]); f.seek(p); b=f.read(); I=[struct.unpack_from('<QqI',b,i*20) for i in range(n)]
    for k,o,l in I: f.seek(o); yield k,f.read(l)
