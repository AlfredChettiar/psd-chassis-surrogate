"""Independent IGES re-reader: parses fixed-column sections, rebuilds 128/126/110
entities from the P section and evaluates them (catches pointer/format errors)."""
import sys, numpy as np
from frame_generator import basis
def read(path):
    lines=open(path,encoding='ascii',newline='').read().split('\r\n')[:-1]
    assert all(len(l)==80 for l in lines)
    sec={k:[l for l in lines if l[72]==k] for k in 'SGDPT'}
    T=sec['T'][0]
    assert int(T[1:8])==len(sec['S']) and int(T[9:16])==len(sec['G']) and int(T[17:24])==len(sec['D']) and int(T[25:32])==len(sec['P'])
    for k in 'SGDP':
        assert [int(l[73:80]) for l in sec[k]]==list(range(1,len(sec[k])+1)), k
    ents=[]
    D=sec['D']
    for i in range(0,len(D),2):
        f1=[D[i][j:j+8] for j in range(0,72,8)]; f2=[D[i+1][j:j+8] for j in range(0,72,8)]
        et,pp,lvl=int(f1[0]),int(f1[1]),int(f1[4]); nl=int(f2[3]); lab=f2[7].strip()
        assert int(f2[0])==et
        pl=sec['P'][pp-1:pp-1+nl]
        assert all(int(l[64:72])==i+1 for l in pl), 'DE back-pointer'
        txt=''.join(l[:64] for l in pl).strip()
        assert txt.endswith(';')
        toks=txt[:-1].split(',')
        assert int(toks[0])==et
        ents.append((et,lvl,lab,[float(t) for t in toks[1:]]))
    return ents
def surf(p):
    K1,K2,M1,M2=map(int,p[:4]); q=9
    nu,nv=K1+1,K2+1
    ku=p[q:q+K1+M1+2]; q+=K1+M1+2
    kv=p[q:q+K2+M2+2]; q+=K2+M2+2
    W=np.array(p[q:q+nu*nv]).reshape(nv,nu).T; q+=nu*nv
    P=np.array(p[q:q+3*nu*nv]).reshape(nv,nu,3).transpose(1,0,2); q+=3*nu*nv
    assert len(p)-q==4
    def ev(u,v):
        Nu,Nv=basis(ku,M1,u),basis(kv,M2,v)
        return np.einsum('i,j,ij,ijk->k',Nu,Nv,W,P)/(Nu@W@Nv)
    return ev
if __name__=='__main__':
    for f in sys.argv[1:]:
        ents=read(f); pts=[]
        for et,lvl,lab,p in ents:
            if et==128:
                ev=surf(p); pts+= [ev(u,v) for u in (0,.3,.7) for v in (0,.5,1)]
        pts=np.array(pts) if pts else np.zeros((1,3))
        print(f"{f:22s} entities={len(ents):3d} types={sorted(set(e[0] for e in ents))} levels={sorted(set(e[1] for e in ents))} bbox X[{pts[:,0].min():.0f},{pts[:,0].max():.0f}] Y[{pts[:,1].min():.0f},{pts[:,1].max():.0f}] Z[{pts[:,2].min():.0f},{pts[:,2].max():.0f}]")
