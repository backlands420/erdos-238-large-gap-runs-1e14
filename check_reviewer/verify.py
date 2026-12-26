import math, pickle, re
exec(open('mycombine.py').read().split("errs=[]")[0].replace("RUN='/root/w/pg3/run'; ",""))
recs,R13,R14=pickle.load(open('recs.pkl','rb'))
def primes_from(s):
    n=s
    while True:
        if mr(n): yield n
        n+=1
def prevp(n):
    n-=1
    while not mr(n): n-=1
    return n
starts={}
for l in open('/root/w/pg3/post/c233.txt'):
    t=l.split()
    if t and t[0]=='RD': starts[int(t[2])]=(int(t[4]),int(t[6]))
for D,(r,s) in sorted(starts.items()):
    g=primes_from(s); ps=[next(g) for _ in range(r+1)]
    gaps=[ps[i+1]-ps[i] for i in range(r)]; before=s-prevp(s)
    ok=mr(s) and min(gaps[:-1])>D and gaps[-1]<=D and before<=D and r==R14[D]
    print('BLOCK',D,r,s,'OK' if ok else 'FAIL', (s//CH))
claim={}
for l in open('/root/w/pg3/post/inf14.txt'):
    m=re.match(r'INF D=(\d+)\s+(\d+)/log\((\d+)\) = ([\d.]+)',l); claim[int(m[1])]=(int(m[2]),int(m[3]),float(m[4]))
chunks=set()
for D in Ds:
    c=[(R13[D]/math.log(10**13),R13[D],10**13),(R14[D]/math.log(10**14),R14[D],10**14)]
    for s,ln,pb in recs[D]:
        if s+10**7<10**13 or s>10**14: continue
        g=primes_from(s); ps=[next(g) for _ in range(ln)]
        assert all(ps[i+1]-ps[i]>D for i in range(ln-1))
        q=ps[pb]  # (pb+1)-th prime: first moment R exceeds pb
        if 10**13<q<=10**14: c.append((pb/math.log(q),pb,q)); 
    v=min(c); cl=claim[D]
    print('INF',D,v[1],v[2],'%.12f'%v[0],'OK' if (v[1],v[2])==cl[:2] and abs(v[0]-cl[2])<1e-9 else 'DIFF %s'%(cl,), 'chunk',v[2]//CH,'inrecomputed',str(v[2]//CH) in open('chunks.txt').read().split())
