"""Exact enumeration checks on small random multigraphs (floating point)."""
import itertools, math, random, sys
random.seed(20261230)
def comps(n,edges,mask):
    p=list(range(n))
    def f(x):
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    for b,(u,v) in enumerate(edges):
        if mask>>b&1:
            a,c=f(u),f(v)
            if a!=c: p[a]=c
    return [f(x) for x in range(n)]
def wt(w,mask):
    r=1.0
    for b,x in enumerate(w):
        if mask>>b&1: r*=x
    return r
def configs(n,edges,w):
    for m in range(1<<len(edges)): yield comps(n,edges,m), wt(w,m)
def rnd(n,ne):
    edges=[tuple(random.sample(range(n),2)) for _ in range(ne)]
    return edges,[math.exp(random.uniform(-2.5,2.5)) for _ in edges]
def witnesses(c,F): return [T for T in F if len({c[x] for x in T})==len(T)]
def sums(n,edges,w,q,W,F,B,k,root):
    """N,U,P+,P- of Section 4; root=None or a vertex outside or inside W"""
    r=q-1;e=(2-q)/(2*k-q);u=k*e;cc=(k-q)*e
    N=U=Pp=Pm=0.0
    for c,x in configs(n,edges,w):
        roots=set(c); b={R:sum(B[v] for v in range(n) if c[v]==R) for R in roots}
        term={c[v] for v in W}; free=roots-term
        cr=None if root is None else c[root]
        def fr(sig):
            z=1.0
            for K in free: z*= math.exp(sig*b[K]) if K==cr else math.exp(sig*b[K])+r
            return z
        bS=sum(b[K] for K in term)
        # wired sums, wired cluster has weight one
        Pp+=x*fr(1)*math.exp(bS)
        if cr not in term: Pm+=x*fr(-r)
        wit=witnesses(c,F)
        if wit:
            tf=q**len(term)
            if cr not in term: N+=x*tf*fr(cc)
            best=0.0
            for T in wit:
                sel=[c[v] for v in T]
                z=1.0
                for K in term-set(sel):
                    z*= math.exp(u*b[K])/k if K==cr else (math.exp(u*b[K])+k-1)/k
                s=sum(math.exp(u*b[K]) for K in sel if (cr not in sel) or K==cr)/k
                best=max(best,z*s)
            U+=x*tf*fr(u)*best
    return N,U,Pp,Pm,e,cc,u,r
def pick(kmax=3):
    q=random.choice([1.02,1.2,1.4,1.5,1.7,1.9,1.98]); k=random.choice(range(2,kmax+1))
    nw=random.randint(k,min(k+1,4)); n=nw+random.randint(1,3); W=list(range(nw))
    allF=list(itertools.combinations(W,k)); F=random.sample(allF,random.randint(1,len(allF)))
    ed,w=rnd(n,random.randint(3,8)); return q,k,n,W,F,ed,w
def main():
    T=int(sys.argv[1]) if len(sys.argv)>1 else 400
    m1=m2=m3=m4=9.;id_err=0.;m5=9.;setmin={}
    for _ in range(T):
        q,k,n,W,F,ed,w=pick(); i=n-1; r=q-1;e=(2-q)/(2*k-q)
        B=[random.choice([0,random.uniform(0,3)]) for _ in range(n)]
        N,U,Pp,Pm,*_x=sums(n,ed,w,q,W,F,B,k,None); m1=min(m1,math.log(U*Pm**e)-math.log(N*Pp**e))
        N,U,Pp,Pm,e,cc,u,r=sums(n,ed,w,q,W,F,B,k,i); m2=min(m2,math.log(U*Pm**e)-math.log(N*Pp**e))
        # split at an edge i-j
        inc=[a for a,(x,y) in enumerate(ed) if i in (x,y)]
        if inc:
            a=random.choice(inc); x,y=ed[a]; j=x if y==i else y; wf=w[a]
            e0=[f for b,f in enumerate(ed) if b!=a]; w0=[f for b,f in enumerate(w) if b!=a]
            z=random.uniform(0,math.log(1+wf)); B0=B[:]; B0[j]+=z
            s0=sums(n,e0,w0,q,W,F,B0,k,i)
            # contraction: identify i with j, i.e. relabel i->j; drop vertex i (index n-1)
            e1=[(j if p==i else p, j if s==i else s) for p,s in e0]; B1=B[:n-1]; B1[j]+=B[i]
            s1=sums(n-1,e1,w0,q,W,F,B1,k,j)
            for idx,sg in ((0,cc),(2,1),(3,-r)):
                v=[N,U,Pp,Pm][idx]; g=s0[idx]+(1+wf-math.exp(sg*z))*s1[idx]; id_err=max(id_err,abs(g/v-1))
            m3=min(m3,(U-(s0[1]+(1+wf-math.exp(u*z))*s1[1]))/U)
        # theorem and corollary
        Z=ZD=ZDV=ZV=ZW=ZWV=0.
        S=[v for v in range(n) if v not in W]; ZS=ZDS=0.
        for c,x in configs(n,ed,w):
            t={c[v] for v in W}; a=x*q**len(set(c)); D=bool(witnesses(c,F)); V=c[i] not in t; VS=all(c[v] not in t for v in S)
            Z+=a; ZD+=a*D; ZDV+=a*(D and V); ZV+=a*V; b=x*q**(len(set(c))-len(t)); ZW+=b; ZWV+=b*V; ZS+=a*VS; ZDS+=a*(D and VS)
        p=ZDV/ZD; mis=ZV/Z; miw=ZWV/ZW
        f=lambda ms: q/(k*(q/ms-r)**e-(k-q))
        m4=min(m4,f(miw)/p-1,f(mis)/f(miw)-1,mis**e/f(mis)-1)
        m5=min(m5,(1-p)-k*e*(1-miw))
        if len(S)>1 and ZS/Z<1-1e-9:
            d=math.log(ZDS/ZD)/math.log(ZS/Z)/e; setmin[len(S)]=min(setmin.get(len(S),9),d)
    print('cases',T); print('unrooted (4.x) min log gap',m1); print('rooted min log gap',m2); print('split identity max rel err',id_err)
    print('U superadditivity min rel gap',m3); print('theorem chain min rel gap',m4); print('linear corollary min gap',m5)
    print('test SETS: min of [log P(V_S|D)/log P(V_S)]/e by |S|',setmin)
    # field lemma and pressure lemma
    g1=g2=9.
    for _ in range(T):
        q=random.choice([1.02,1.2,1.34,1.5,1.7,1.9,1.98]);r=q-1;t=2-q;a=t/q;k=random.choice([2,3,5]);e=t/(2*k-q);u=k*e;c0=(k-q)*e
        n=random.randint(2,5); ed,w=rnd(n,random.randint(1,7)); B=[random.choice([0,random.uniform(0,4)]) for _ in range(n)]
        psi=lambda v:(math.exp(v)+r)/q
        cf=list(configs(n,ed,w)); bs=[(x*q**len(set(c)),[sum(B[v] for v in range(n) if c[v]==R) for R in set(c)],sum(B[v] for v in range(n) if c[v]==c[0])) for c,x in cf]
        Z=sum(x[0] for x in bs)
        Phi=lambda s: math.log(sum(x*math.prod(psi(s*b)*math.exp(-s*b/q) for b in bb) for x,bb,_ in bs)/Z)
        g1=min(g1,Phi(u)-Phi(c0)-e*(Phi(1)-Phi(r)))
        num=sum(x*math.prod(map(psi,bb))*(1-1/psi(b0)) for x,bb,b0 in bs); den=sum(x*math.prod(map(psi,bb)) for x,bb,_ in bs)
        m=num/den; g2=min(g2,((1-m)/(1+r*m))**a-sum(x*math.exp(-a*b0) for x,_,b0 in bs)/Z)
    print('pressure lemma min gap',g1); print('field lemma min gap',g2)
main()
