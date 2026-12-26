# independent consistency check of all chunk files 0..10000 and combination
import sys, math
RUN='/root/w/pg3/run'; Ds=[2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100]; CH=10**10
def mr(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d,s=n-1,0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in(1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
errs=[]
def chk(c,m):
    if not c: errs.append(m)
npi=0; C=0; G=E=L=0; T={}; maxh=0; maxp=0; last=None; l2=None
best={D:0 for D in Ds}; bst={D:None for D in Ds}; cur={D:0 for D in Ds}; cst={D:None for D in Ds}; bad={D:0 for D in Ds}; recs={D:[] for D in Ds}
snap={}; U=0; Uat=None; Lo=0; Loat=None; first13=None
def trip(a,b,c):
    global G,E,L,maxh,maxp
    x,y=b-a,c-b
    if y>x: G+=1
    elif y<x: L+=1
    else:
        E+=1; T[x]=T.get(x,0)+1
        if x>maxh: maxh,maxp=x,a
def close(D,ln,s):
    if ln>best[D]:
        recs[D].append((s,ln,best[D])); best[D]=ln; bst[D]=s
for k in range(10001):
    ct=open('%s/c%06d.txt'%(RUN,k)).read().split('\n'); tt=open('%s/t%06d.txt'%(RUN,k)).read().split('\n')
    chk(ct[-2:]==['E',''] and tt[-2:]==['E',''], 'trunc %d'%k)
    K=ct[0].split(); _,kk,a,b,cnt,f1,l1=[K[0]]+list(map(int,K[1:]))
    S=[];H={};F={};R={D:[] for D in Ds}; NR={}
    for l in ct[1:-2]:
        t=l.split()
        if t[0]=='S': chk(int(t[1])==len(S),'Sidx %d'%k); S.append((int(t[2]),int(t[3])))
        elif t[0]=='H': chk(int(t[1]) not in H,'dupH'); H[int(t[1])]=int(t[2])
        elif t[0]=='F': F[int(t[1])]=list(map(int,t[2:]))
        elif t[0]=='R': R[int(t[1])].append((int(t[2]),int(t[3])))
        else: chk(False,'line %d'%k)
    tk=list(map(int,tt[0].split()[1:])); g,e,le,mh,mp=map(int,tt[1].split()[1:])
    th={int(l.split()[1]):int(l.split()[2]) for l in tt[2:-2]}
    chk(kk==k and a==k*CH and b==a+CH and len(S)==1000 and len(F)==16,'hdr %d'%k)
    chk(tk[:4]==[k,a,b,cnt] and tk[4]==f1 and tk[7]==l1,'t/c hdr %d'%k)
    f2,p2=tk[5],tk[6]
    chk(sum(x for x,_ in S)==cnt,'Scnt %d'%k)
    chk(sum(H.values())==cnt-1,'Hcnt %d'%k)
    chk(sum(h*v for h,v in H.items())==l1-f1,'Hspan %d'%k)
    chk(sum(h*h*v for h,v in H.items())==sum(y for _,y in S),'Hsq %d'%k)
    chk(g+e+le==cnt-2,'GEL %d'%k); chk(sum(th.values())==e,'Tsum %d'%k)
    chk(mh==max(th) and th.keys()<=H.keys() and all(th[h]<=H[h] for h in th) and all(h==2 or h%6==0 for h in th) and (2 in th)==(k==0),'T %d'%k)
    for p in (f1,f2,p2,l1): chk(mr(p) and a<=p<b,'prime %d %d'%(k,p))
    chk(not any(mr(x) for x in range(f1+2 if f1>2 else 3,f2,1)),'f2 %d'%k)
    chk(not any(mr(x) for x in range(p2+1,l1)),'l2 %d'%k)
    # no primes missing between adjacent chunks / at the two ends of the chunk
    chk(not any(mr(x) for x in range(max(a,0),f1)),'head %d'%k)
    chk(not any(mr(x) for x in range(l1+1,b)),'tail %d'%k)
    for D in Ds:
        seen,pre,suf,sufst,bd,nr=F[D]
        chk(bd==sum(v for h,v in H.items() if h<=D),'bad %d %d'%(k,D))
        chk(nr==len(R[D]) and seen==(1 if bd else 0) and a<=sufst<=l1 and suf>=1,'F %d %d'%(k,D))
        ls=[x for _,x in R[D]]; chk(ls==sorted(set(ls)),'Rmono %d %d'%(k,D))
    # ---- combine
    if k==10000: trip(l2,last,f1); trip(last,f1,f2); break
    g0=None
    if last is not None:
        g0=f1-last; trip(l2,last,f1); trip(last,f1,f2)
    G+=g; E+=e; L+=le
    for h,v in th.items(): T[h]=T.get(h,0)+v
    if mh>maxh: maxh,maxp=mh,mp
    sub=CH//1000; firstblk=True
    for s,(sc,s2) in enumerate(S):
        chk(sc>0,'emptysub %d'%k)
        Np=npi-1; C+=s2+(g0*g0 if (s==0 and g0) else 0); npi+=sc; N=npi-1
        xs=a+(s+1)*sub
        if xs>10**13:
            n0=Np+1; u=C/(n0*math.log(n0)**2); lv=C/(N*math.log(N)**2)
            if first13 is None:
                first13=(Np,N,xs)
            if u>U: U,Uat=u,(n0,N,xs)
            if lv>Lo: Lo,Loat=lv,(N,xs)
        if xs==10**13: snap['C13']=(N,C,C/(N*math.log(N)**2))
    for D in Ds:
        seen,pre,suf,sufst,bd,nr=F[D]; bad[D]+=bd
        joined = g0 is not None and g0>D
        if g0 is not None and g0<=D: bad[D]+=1
        if joined:
            if not seen: cur[D]+=suf; continue
            close(D,cur[D]+pre,cst[D])
        else:
            if cur[D]: close(D,cur[D],cst[D])
            if not seen: cur[D],cst[D]=suf,f1; continue
            close(D,pre,f1)
        for s0,ln in R[D]: close(D,ln,s0)
        cur[D],cst[D]=suf,sufst
    last=l1; l2=p2
    if b in (10**10,10**11,10**12,10**13,10**14):
        snap[b]=dict(pi=npi,C=C,R={D:max(best[D],cur[D]) for D in Ds},cur=dict(cur),best=dict(best),bad=dict(bad))
        if b<10**14: snap[b]['gel_note']='n with p_n<x: see gel'
print('errors',len(errs),errs[:20])
print('GEL',G,E,L,'sum',G+E+L,'maxtie',maxh,maxp,'T390',T.get(390))
for x in sorted(k for k in snap if k!='C13'):
    s=snap[x]; print('X',x,'pi',s['pi'],'C',s['C']); print(' R',' '.join('%d:%d'%(D,s['R'][D]) for D in Ds)); print(' B',' '.join('%d:%d'%(D,s['bad'][D]) for D in Ds))
x=snap[10**14]
for D in Ds: print('RD',D,x['R'][D],'start',bst[D] if x['best'][D]>=x['cur'][D] else cst[D],'cur',x['cur'][D])
print('C13',snap['C13'],'first block',first13); print('U',repr(U),Uat); print('Lo',repr(Lo),Loat)
import pickle; pickle.dump((recs,snap[10**13]['R'],snap[10**14]['R']),open('recs.pkl','wb'))
