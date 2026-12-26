import sys,collections
def agg(fn,m):
    out=[];S=collections.defaultdict(lambda:[0,0])
    for l in open(fn):
        x=l.split()
        if x[0]=='S': i=int(x[1])//m; S[i][0]+=int(x[2]); S[i][1]+=int(x[3])
        else: out.append(l)
    return out,dict(S)
bad=0
for k in map(int,sys.argv[1:]):
    a=agg(f'o1/c{k:06d}.txt',1); b=agg(f'n1/c{k:06d}.txt',10)
    if a!=b:
        bad+=1; print('c differ',k,a[1]!=b[1],[ (p,q) for p,q in zip(a[0],b[0]) if p!=q][:4],len(a[0]),len(b[0]))
    if open(f'o2/t{k:06d}.txt').read()!=open(f'n1/t{k:06d}.txt').read(): bad+=1; print('t differ',k)
print('bad',bad)
