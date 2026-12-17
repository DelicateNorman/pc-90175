"""Exact checks of protection and conditional sampling in small Poisson experiments.

Condition on two proposals in each half of a slab. Four anchors
(including the one touching exterior site zero) perform a cyclic two-site update. This finite
conditional law of times and anchors suffices to test the couplings;
it is not used as a replacement dynamics.
"""
from itertools import product
from collections import Counter
from fractions import Fraction as Q

def bits(n):return list(product((0,1),repeat=n))
def update(x,i):
    # permutation 00 -> 11 -> 01 -> 10 -> 00
    a,b=x[i:i+2]
    return x[:i]+(1-a,int(a==b))+x[i+2:]
def run(x,seq):
    for i in seq:
        x=update(x,i)
    return x
def protects(seq,targets):
    anc=set(targets)
    for i in reversed(seq):
        if {i,i+1}&anc:anc.update((i,i+1))
    return 0 not in anc
def coverage():
    tested=0
    missed=0
    for seq in product(range(4),repeat=4):
        for site in range(1,5):
            if not protects(seq,[site]):
                if any(run(x,seq)[site]!=run((1-x[0],)+x[1:],seq)[site] for x in bits(5)):
                    missed+=1
                continue
            for x in bits(5):
                # Arbitrary replacements at the exterior site before each event
                states={x}
                for i in seq:
                    states={update((z,)+y[1:],i) for y in states for z in (0,1)}
                assert len({y[site] for y in states})==1
                tested+=1
    assert missed>0
    print('protected tests',tested,'cases with actual external influence',missed)

def sample():
    # Stage 1: construct common good mass for the right endpoint. Condition
    # on fixed event count; the ordered anchor tuples are equiprobable.
    lists=list(product(range(4),repeat=4))
    M=len(lists)
    data={}
    for x in bits(5):
        data[x]=[run(x,w)[4] if protects(w,[4]) else 2 for w in lists]
    count={x:Counter(arr) for x,arr in data.items()}
    common=[min(d[i] for d in count.values()) for i in range(3)]
    assert common[0] and common[1] and common[2]
    # Synchronize unsafe symbol, reserve common words. Conditional resampling
    # in each fiber, including residual. Compare a second independent period,
    # indexed by the state after each first list, to direct path enumeration.
    assert len({d[2] for d in count.values()})==1
    laws={}
    for x,arr in data.items():
        law=[]
        for y in arr:
            a=count[x][y]
            law.append(Q(common[y],M*a)+Q(a-common[y],M*a))
        assert set(law)=={Q(1,M)}
        laws[x]=law
    # Group equal intermediate states to avoid a four-million-pair expansion.
    test=0
    for x in bits(5):
        dist=Counter()
        for w,mass in zip(lists,laws[x]):
            dist[run(x,w)]+=mass
        after=Counter()
        for y,p in dist.items():
            for w,mass in zip(lists,laws[y]):after[run(y,w)]+=p*mass
        other=Counter({x:Q(1)})
        for _ in range(8):
            nxt=Counter()
            for y,p in other.items():
                for i in range(4):nxt[update(y,i)]+=p/4
            other=nxt
        assert after==other
        test+=1
    print('common multiplicities',common,'out of',M,'two-period laws',test)
if __name__=='__main__':
    coverage()
    sample()
