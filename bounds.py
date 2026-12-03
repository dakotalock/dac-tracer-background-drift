"""Exact chamber endpoint bounds with time-resolved ambient exchange."""
from fractions import Fraction as F


def q(x):
    return F(str(x))


def mix_weights(events):
    events=tuple((q(t),q(r)) for t,r in events)
    if any(not 0<r<=1 for t,r in events) or any(a[0]>=b[0] for a,b in zip(events,events[1:])):
        raise ValueError("need ordered exchange events and positive retentions at most 1")
    R=F(1)
    weighted=[]
    for t,r in reversed(events):
        weighted.append((t,(1-r)*R))
        R*=r
    return R,list(reversed(weighted))


def reference_band(references, drift, ambient):
    refs=[tuple(map(q,row)) for row in references]
    K=q(drift)
    a,b=map(q,ambient)
    if K<0 or a<0 or a>b or any(x>y for _,x,y in refs):
        raise ValueError("invalid drift or band")

    def at(t):
        t=q(t)
        return (max([a]+[l-K*abs(t-s) for s,l,u in refs]),
                min([b]+[u+K*abs(t-s) for s,l,u in refs]))

    if any(at(t)[0]>at(t)[1] for t,l,u in refs):
        raise ValueError("incompatible ambient references")
    return at


def raw_bounds(events,start,end,references,drift,ambient):
    R,w=mix_weights(events)
    band=reference_band(references,drift,ambient)
    c0,c1=map(q,start)
    d0,d1=map(q,end)
    if not 0<=c0<=c1 or not 0<=d0<=d1:
        raise ValueError("invalid chamber observations")
    return (R*c0-d1+sum(v*band(t)[0] for t,v in w),
            R*c1-d0+sum(v*band(t)[1] for t,v in w))


def best_single_reference(events):
    R,w=mix_weights(events)
    if R==1:
        return None
    cumulative=F(0)
    for t,v in w:
        cumulative+=v
        if 2*cumulative>=1-R:
            return t


if __name__=="__main__":
    events=[(1,".9"),(5,"2/3")]
    known=[(0,418,422)]
    for label,refs in [("initial only",known),("extra early",known+[(1,"419.5","420.5")]),
                       ("extra late",known+[(5,"419.5","420.5")])]:
        a,b=raw_bounds(events,("449.5","450.5"),("431.5","432.5"),refs,1,(415,425))
        print(f"{label}: W in [{float(a):.4f}, {float(b):.4f}] ppm-equivalent")
    print("Best time for a single reference, hours:",best_single_reference(events))
