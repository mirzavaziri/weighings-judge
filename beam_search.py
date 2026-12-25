# Beam search over the bordering process of Lemma 4.2 (offline; it produced the witness
# matrices in witnesses.py).  Usage: python3 beam_search.py BEAM_WIDTH K_MAX
import itertools, sys, time
from fractions import Fraction
sys.setrecursionlimit(10000)
def inv_neg(M):
    k=len(M); A=[[Fraction(x) for x in row]+[Fraction(int(i==j)) for j in range(k)] for i,row in enumerate(M)]
    det=Fraction(1)
    for c in range(k):
        r=next((r for r in range(c,k) if A[r][c]!=0),None)
        if r is None: return 0,None
        if r!=c: A[c],A[r]=A[r],A[c]; det=-det
        det*=A[c][c]; piv=A[c][c]; A[c]=[x/piv for x in A[c]]
        for r2 in range(k):
            if r2!=c and A[r2][c]!=0:
                f=A[r2][c]; A[r2]=[x-f*y for x,y in zip(A[r2],A[c])]
    return det,[[-A[i][k+j] for j in range(k)] for i in range(k)]
def border(M,P,a,b,d):
    k=len(M)
    return [M[i]+[a[i]] for i in range(k)]+[list(b)+[d]]
B=int(sys.argv[1]); KMAX=int(sys.argv[2])
beam=[([[-1]],[[1]],1)]
for k in range(1,KMAX):
    vecs=list(itertools.product((-1,0,1),repeat=k))
    cand={}
    for M,P,S in beam:
        As=[];Bs=[]
        for a in vecs:
            p=[sum(P[i][j]*a[j] for j in range(k)) for i in range(k)]
            if min(p)>=0: As.append((a,p,sum(p)))
            q=[sum(a[i]*P[i][j] for i in range(k)) for j in range(k)]
            if min(q)>=0: Bs.append((a,q,sum(q)))
        As.sort(key=lambda t:-t[2]); Bs.sort(key=lambda t:-t[2])
        for b,q,y in Bs:
            for a,p,x in As:
                bp=sum(b[i]*p[i] for i in range(k))
                if bp in (0,-1,-2):
                    S2=S+(x+1)*(y+1)
                    key=S2
                    if len(cand)<20000 or True:
                        M2=border(M,P,list(a),b,-1-bp)
                        P2=[[P[i][j]+p[i]*q[j] for j in range(k)]+[p[i]] for i in range(k)]+[list(q)+[1]]
                        t=tuple(map(tuple,M2))
                        if t not in cand: cand[t]=(M2,P2,S2)
    beam=sorted(cand.values(),key=lambda t:-t[2])[:B]
    print(k+1,beam[0][2],len(cand),flush=True)
    print(' M =',beam[0][0],flush=True)
