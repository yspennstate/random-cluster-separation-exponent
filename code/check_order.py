"""Test of the ordering of the two open probabilities at z=0 in the proof of the rooted separation inequality."""
import os,random
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'check.py'),encoding='utf-8').read()
exec(src[:src.rindex('main()')])
random.seed(7); worst=9.; n0=0
for _ in range(900):
    q,k,n,W,F,ed,w=pick(); i=n-1
    B=[random.choice([0,random.uniform(0,3)]) for _ in range(n)]
    inc=[a for a,(x,y) in enumerate(ed) if i in (x,y)]
    if not inc: continue
    a=random.choice(inc); x,y=ed[a]; j=x if y==i else y; wf=w[a]
    N,U,Pp,Pm,*_r=sums(n,ed,w,q,W,F,B,k,i)
    e0=[f for b,f in enumerate(ed) if b!=a]; w0=[f for b,f in enumerate(w) if b!=a]
    e1=[(j if p==i else p, j if s==i else s) for p,s in e0]; B1=B[:n-1]; B1[j]+=B[i]
    s1=sums(n-1,e1,w0,q,W,F,B1,k,j); n0+=1
    worst=min(worst,wf*s1[2]/Pp-wf*s1[0]/N)
print('cases',n0,'min of nu_+(f open)-nu_N(f open):',worst)
