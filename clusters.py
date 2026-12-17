"""Finite exact tests of contained-word kernels, unread suffixes and outer cuts.

F_i and E_i are independent Bernoulli variables with probabilities 1/4
and 1/3.  F_i=1 activates radius one and marks [i-2,i+2].  When F_i=1
the output can read adjacent cores.  This deliberately uses frequent
overlapping (and arbitrarily long connected) marks.
"""
from itertools import product
from collections import Counter,defaultdict
from fractions import Fraction as Q

D=8
def bits(n):return product((0,1),repeat=n)
def wt(word,z):return (z-1)**word.count(0)

def letter(f,left,right,x,y):
    if not f:return x^y
    return (1-x)^(y & left)^right

def outputs(f,e):
    return tuple(letter(f[i],f[i-1],f[(i+1)%len(f)],e[i],e[i+1]) for i in range(len(f)))
def zero():return [0]*4
def catalog(n):
    # Integer kernel, including right interface probability; denominator 12^n.
    K,G=defaultdict(zero),defaultdict(zero)
    for f in bits(n):
        if any(f[:2]+f[-2:]):continue
        # Cut after site j, numbering sites from zero. Include sites j-1..j+2.
        internal=all(any(f[max(0,j-1):j+3]) for j in range(n-1))
        for e in bits(n+1):
            w=outputs(f,e)
            t=wt(f,4)*wt(e[1:],3)
            k=2*e[0]+e[-1]
            G[w][k]+=t
            if internal:K[w][k]+=t
    return K,G

def vecmul(v,m):
    return (v[0]*m[0]+v[1]*m[2],v[0]*m[1]+v[1]*m[3])
def add(V,key,y):
    x=V.get(key,(0,0))
    V[key]=(x[0]+y[0],x[1]+y[1])
def build():
    K={};G={():[1,0,0,1]}
    count=0
    for n in range(1,D+1):
        k,g=catalog(n)
        for w in bits(n):
            actual=[0]*4
            for j in range(1,n+1):
                m=K.get(w[:j],zero()) if j<n else k.get(w,zero())
                h=G[w[j:]]
                productrow=vecmul(m[:2],h)+vecmul(m[2:],h)
                actual=[a+b for a,b in zip(actual,productrow)]
            assert actual==g[w]
            count+=4
        K.update(k);G.update(g)
    print('renewal entries:',count)
    return {w:tuple(Q(t,12**len(w)) for t in m) for w,m in K.items()}

def transfer(K,n,err):
    # Track all words at once. Require first and last cut within TWO cells
    # outside the word. No larger cluster can occur than n+4 <= D.
    r=Q(9,16)
    if err==1:r=Q(3,4)
    init=(2*r/3,r/3)
    state={((),()):init}
    for w,m in K.items():
        for j in range(1,min(3,len(w))):
            if err==2:continue
            add(state,((),w[j:]),vecmul(init,m))
    for _ in range(n):
        nxt={}
        for (obs,v),x in state.items():
            if v:
                add(nxt,(obs+v[:1],v[1:]),x)
            else:
                for w,m in K.items():
                    add(nxt,(obs+w[:1],w[1:]),vecmul(x,m))
        state=nxt
    ans=Counter()
    for (obs,v),x in state.items():
        if len(v)<=(0 if err==3 else 2):ans[obs]+=sum(x)*r
    return ans

def direct(n):
    # Physical sites 1..n. No marked interval may cross at least one
    # cut among -2,-1,0 and at least one among n,n+1,n+2.
    ans=Counter()
    for z in bits(n+8):
        f=dict(zip(range(-3,n+5),z))
        def open_cut(i):
            return all(not f[j] for j in range(i-1,i+3))
        if not any(open_cut(i) for i in (-2,-1,0)):continue
        if not any(open_cut(i) for i in range(n,n+3)):continue
        for E in bits(n+1):
            obs=tuple(letter(f[j],f[j-1],f[j+1],E[j-1],E[j]) for j in range(1,n+1))
            ans[obs]+=Q(wt(z,4)*wt(E,3),4**(n+8)*3**(n+1))
    return ans

def main():
    K=build()
    rejected=0
    for n in range(1,5):
        expected=direct(n)
        assert transfer(K,n,0)==expected
        for error in range(1,4):
            assert transfer(K,n,error)!=expected
            rejected+=1
        print('length',n,'observed words',len(expected),'restricted mass',sum(expected.values()))
    print('rejected boundary controls:',rejected)
if __name__=='__main__':main()
