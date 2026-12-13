# expected microhet output computed from truth.tsv and the sequences, independently of microhet:
# a repeat counts if FasTAN found it exactly in A and B has at least 2 copies of it (from the truth),
# or else if FasTAN found it exactly in B and A has at least 2 copies
#   python3 expected.py      het table       python3 expected.py -m    matrix (microhet -m)
import re, subprocess, collections, sys
def seqs(f): return [x.split('\n',1)[1].replace('\n','') for x in open(f).read().split('>')[1:]]
truth=[tuple(map(int,l.split())) for l in open('truth.tsv')]
def tan(f):
    s=set()
    for l in subprocess.run(['ONEview',f],capture_output=True,text=True).stdout.splitlines():
        w=l.split()
        if w[0]=='A': cur=(int(w[1]),int(w[5]),int(w[3]))
        elif w[0]=='D': d=int(w[1])
        elif w[0]=='U' and w[1]=='2' and d==0: s.add(cur)
    return s
def toCtg(S):   # scaffold -> list of (gapEnd) to convert to contig coords
    base=[];c=0
    for s in S:
        g=[m.end() for m in re.finditer('N+',s)]; base.append((c,g)); c+=1+len(g)
    return base
def conv(base,sc,p):
    c,g=base[sc]; off=0
    for e in g:
        if p>=e: c+=1; off=e
    return c,p-off
SA,SB=seqs('A.fa'),seqs('B.fa'); bA,bB=toCtg(SA),toCtg(SB)
At,Bt=tan('A-tan.1aln'),tan('B-tan.1aln')
tab=collections.defaultdict(lambda:[0,0]); mat=collections.defaultdict(collections.Counter); nA=nNoB=nB=nNoA=0
for (s,i,n,m,pa,pb) in truth:
    ca,xa=conv(bA,s,pa); cb,xb=conv(bB,s,pb)
    if (ca,xa,xa+2*n) in At:
        nA+=1
        if m < 2: nNoB+=1; continue
    elif (cb,xb,xb+2*m) in Bt:
        nB+=1
        if n < 2: nNoA+=1; continue
    else: continue
    hi,lo=max(n,m),min(n,m)     # binned by the longer of the pair
    tab[hi][1]+=1; mat[hi][lo]+=1
    if n!=m: tab[hi][0]+=1
print('A found',nA,'of',len(truth),'; of these fewer than 2 copies in B',nNoB,
      '; B found where A not',nB,'; of these fewer than 2 copies in A',nNoA, file=sys.stderr)
if len(sys.argv) > 1 and sys.argv[1] == '-m':
    for n in sorted(mat):
        c=mat[n]; lo=min(c); nHet=sum(c.values())-c[n]
        print('\t'.join(['%d'%n,'%d'%nHet]+['%d'%c[m] for m in range(n,lo-1,-1)]))
else:
    print('units\tnHet\tnTotal\tpctHet')
    for n in sorted(tab): h,t=tab[n]; print('%d\t%d\t%d\t%.1f'%(n,h,t,100*h/t))
