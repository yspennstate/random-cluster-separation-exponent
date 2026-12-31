import math, random, itertools, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10,'axes.linewidth':.6,'lines.linewidth':1.1,'pdf.fonttype':42})
out=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','fig')
os.makedirs(out,exist_ok=True)
S=['-','--','-.',':']
def fig(w=4.6,h=2.9): return plt.subplots(figsize=(w,h))
def save(f,n): f.tight_layout(); f.savefig(os.path.join(out,n+'.pdf')); plt.close(f)
def e(q,k): return (2-q)/(2*k-q)
def F(m,q,k): return q/(k*(q/m-(q-1))**e(q,k)-(k-q))   # m = miss probability
qs=[1+i/200 for i in range(201)]
f,a=fig()
for k,s in zip((2,3,4),S): a.plot(qs,[e(q,k) for q in qs],'k'+s,label='$k=%d$'%k)
a.plot(qs,[((2-q)/500)**2 for q in qs],color='k',lw=.45,label='$((2-q)/500)^2$')
a.set_xlabel('$q$'); a.set_ylabel('exponent'); a.legend(frameon=False); a.set_xlim(1,2); a.set_ylim(-.01,.36); save(f,'exponent')
# bound against P(V)
f,a=fig(); ms=[i/400 for i in range(1,401)]
for q,s in zip((1.0,1.5,1.9),S):
    a.plot(ms,[F(m,q,2) for m in ms],'k'+s,label='$q=%g$'%q); a.plot(ms,[m**e(q,2) for m in ms],color='k',ls=s,lw=.45)
a.set_xlabel('$P(i\\not\\leftrightarrow W)$'); a.set_ylabel('bound on $P(i\\not\\leftrightarrow W\\,|\\,D)$'); a.legend(frameon=False,loc='lower right'); a.set_xlim(0,1); a.set_ylim(0,1.02); save(f,'bound')
# linear corollary
f,a=fig()
for q,s in zip((1.0,1.5,1.9),S):
    M=[i/400 for i in range(1,400)]; a.plot(M,[(1-F(1-m,q,2))/m for m in M],'k'+s,label='$q=%g$'%q); a.plot([0],[2*e(q,2)],'ko',ms=3.5,clip_on=False)
a.set_xlabel('$m$'); a.set_ylabel('$(1-\\beta_2(m))/m$'); a.legend(frameon=False); a.set_xlim(0,1); a.set_ylim(0,1.02); save(f,'linear')
# contraction weights
q=1.5;k=2;w=1.5;r=q-1;E=e(q,k);u=k*E;c=(k-q)*E
f,a=fig(); zs=[i/300*math.log(1+w) for i in range(301)]
for sg,s,l in ((1,'-','$\\sigma=1$'),(u,'--','$\\sigma=u$'),(c,'-.','$\\sigma=c$'),(-r,':','$\\sigma=-r$')): a.plot(zs,[(1+w-math.exp(sg*z))/w for z in zs],'k'+s,label=l)
a.set_xlabel('$z$'); a.set_ylabel('$w_\\sigma(z)/w$'); a.legend(frameon=False); a.set_xlim(0,zs[-1]); save(f,'weights')
# recursion
def g(h,al,q): return (1+q*h/(2*q+al*h))**2-1
f,a=fig()
for q,s in zip((1.0,1.5,1.9),S):
    x,y=3.,1.;X=[];Y=[]
    for n in range(0,3001):
        if n in (0,1,2,3,5,8,12,20,30,50,80,120,200,300,500,800,1200,2000,3000): X.append(max(n,.7));Y.append(y/x)
        x,y=g(x,1,q),g(y,2,q)
    a.semilogx(X,Y,'k'+s,marker='o',ms=2.5,label='$q=%g$'%q); a.axhline(e(q,2),color='k',lw=.45)
a.set_xlabel('depth $n$'); a.set_ylabel('$y_n/x_n$'); a.legend(frameon=False); save(f,'ratio')
# tree graphs approaching the bound: q=1.5, k=2, wired hit M=1/2
f,a=fig()
def cond(q,M,n):
    r=q-1;L=math.log((1+r*M)/(1-M)); x,y=3.,1.
    for _ in range(n): x,y=g(x,1,q),g(y,2,q)
    m=int(L/math.log(1+x))+1; m=max(m,1)*2
    T=math.exp(L/m)-1; W=T*(q+x)/(x-T); h=(1+W*y/(q+W+2*y))**m-1
    return q/(q+2*h)
for q,s in zip((1.0,1.5,1.9),S):
    N=[1,2,3,5,8,12,20,30,50,80,120,200,400,800]; a.semilogx(N,[cond(q,.8,n) for n in N],'k'+s,marker='o',ms=2.5,label='$q=%g$'%q); a.axhline(F(.2,q,2),color='k',lw=.45)
    print(q,cond(q,.8,800),F(.2,q,2), [round(v,6) for v in (e(q,2),)])
a.set_xlabel('depth $n$'); a.set_ylabel('$P(i\\not\\leftrightarrow W\\,|\\,D)$'); a.legend(frameon=False); save(f,'approach')
# random graphs under the bound
random.seed(5); f,a=fig()
def comps(n,ed,m):
    p=list(range(n))
    def fd(x):
        while p[x]!=x: x=p[x]
        return x
    for b,(s,t) in enumerate(ed):
        if m>>b&1:
            s,t=fd(s),fd(t); p[s]=t if s!=t else p[s]
    return [fd(x) for x in range(n)]
q=1.5; P=[];worst=9
for _ in range(500):
    n=random.randint(3,5); ed=[tuple(random.sample(range(n),2)) for _ in range(random.randint(2,7))]; ww=[math.exp(random.uniform(-2,3)) for _ in ed]
    Z=ZD=ZV=ZDV=0
    for m in range(1<<len(ed)):
        c=comps(n,ed,m); x=q**len(set(c))
        for b,v in enumerate(ww):
            if m>>b&1: x*=v
        D=c[0]!=c[1]; V=c[n-1] not in (c[0],c[1]); Z+=x; ZD+=x*D; ZV+=x*V; ZDV+=x*(D and V)
    P.append((ZV/Z,ZDV/ZD)); worst=min(worst,F(ZV/Z,q,2)-ZDV/ZD)
print('scatter min gap',worst)
a.plot(*zip(*P),'k.',ms=2,mec='none'); a.plot(ms,[F(m,q,2) for m in ms],'k-'); a.plot(ms,ms,color='k',lw=.45)
a.set_xlabel('$P(i\\not\\leftrightarrow W)$'); a.set_ylabel('$P(i\\not\\leftrightarrow W\\,|\\,D)$'); a.set_xlim(0,1); a.set_ylim(0,1.02); save(f,'scatter')
