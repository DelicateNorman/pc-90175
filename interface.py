"""Exact interface-dependent stopping test; finite cylinders only.

F_i iid Bernoulli(1/4); E_i iid Bernoulli(1/3) independent of F.
The radius-one request is F_i xor E_{i-1} xor E_i. Its mark joins
the cells [i-2,i+2]. Use density vectors as row masses (so a
kernel includes the probability of its right interface).
"""
from collections import Counter
from fractions import Fraction as Q
from clusters import bits, wt, zero, vecmul, add

def read(f, e):
    flags = [x ^ a ^ b for x,a,b in zip(f,e,e[1:])]
    out = tuple((e[i] ^ f[i-1] ^ f[i+1]) if active else (e[i] ^ f[i])
                for i,active in enumerate(flags))
    return tuple(flags),out

def catalogs():
    kernels = {}
    contained = {():[1,0,0,1]}
    count = 0
    for n in range(1,9):
        k = {w:zero() for w in bits(n)}
        g = {w:zero() for w in bits(n)}
        # Choose interfaces and requested radii. The cores are then unique.
        for e in bits(n+1):
            for r in bits(n):
                if any(r[:2]+r[-2:]):
                    continue
                f = tuple(a^b^c for a,b,c in zip(e,e[1:],r))
                flags,out = read(f,e)
                assert flags==r
                mass = wt(f,4)*wt(e[1:],3)
                entry = e[-1]+2*e[0]
                g[out][entry] += mass
                crossed = {i+t for i,a in enumerate(r) if a for t in (-2,-1,0,1)}
                if len(crossed)==n-1:
                    k[out][entry] += mass
        kernels.update(k)
        for w in bits(n):
            m=zero()
            for i in range(1,n+1):
                left=kernels[w[:i]]
                right=contained[w[i:]]
                row=vecmul(left[:2],right)+vecmul(left[2:],right)
                m=[a+b for a,b in zip(m,row)]
            assert m==g[w]
            count+=4
        contained.update(g)
    print("interface-dependent renewal entries",count)
    return {w:tuple(Q(t,12**len(w)) for t in v)
            for w,v in kernels.items() if any(v)}

def side_probability(x):
    # Two consecutive centers on this side must not request a mark.
    return sum(Q(wt((a,b),3)*wt((a^b,b^x),4),3**2*4**2)
               for a,b in bits(2))

def by_kernels(K,n,bad=0):
    L = [side_probability(i) for i in (0,1)]
    R = L[:]
    if bad==1:L.reverse()
    if bad==2:R.reverse()
    v=(2*L[0]/3,L[1]/3)
    state={((),()):v}
    for w,m in K.items():
        for a in range(1,min(len(w),3)):
            add(state,((),w[a:]),vecmul(v,m))
    for j in range(n):
        nxt={}
        for (obs,u),v in state.items():
            if u:
                add(nxt,(obs+u[:1],u[1:]),v)
            else:
                for w,m in K.items():
                    if len(w)<=n-j+2:
                        add(nxt,(obs+w[:1],w[1:]),vecmul(v,m))
        state=nxt
    out=Counter()
    for (w,u),v in state.items():
        if len(u)<=2:
            out[w]+=sum(a*b for a,b in zip(v,R))
    return out

def scan(n):
    # Independent forward sum over original bits. Track a run of four
    # inactive centers, i.e. a free cut; emit with one site of delay.
    state={(0,0,0,x,0,False,False,()):2-x for x in (0,1)}
    for j in range(-3,n+5):
        nxt=Counter()
        for (a,b,c,d,r,lft,rgt,w),mass in state.items():
            for f,e in bits(2):
                k=0 if f^d^e else min(4,r+1)
                u=w
                if 1<=j-1<=n:
                    u=w+((c^a^f) if b^c^d else (c^b),)
                l=lft or (k==4 and 0<=j<=2)
                h=rgt or (k==4 and n+2<=j<=n+4)
                nxt[b,f,d,e,k,l,h,u]+=mass*(3-2*f)*(2-e)
        state=nxt
    assert sum(state.values())==3*12**(n+8)
    ans=Counter()
    for (*_,l,h,w),mass in state.items():
        if l and h:ans[w]+=Q(mass,3*12**(n+8))
    return ans

if __name__=='__main__':
    K=catalogs()
    print("no-crossing probabilities",str(side_probability(0)),str(side_probability(1)))
    assert side_probability(0)!=side_probability(1)
    for n in range(1,5):
        ref=scan(n)
        assert by_kernels(K,n)==ref
        assert all(by_kernels(K,n,u)!=ref for u in (1,2))
        print(n,len(ref),"nonzero words; both boundary swaps rejected")
