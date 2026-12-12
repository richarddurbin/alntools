import random
random.seed(7)
def rnd(n): return ''.join(random.choice('ACGT') for _ in range(n))
def rc(s): return s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
A=[];B=[];truth=[]
for sc in range(3):
    a='';b='';pos=[]
    for i in range(40):
        fl=rnd(900)
        if sc==1 and i==20: fl += 'N'*200   # a gap -> two contigs
        n=random.randint(8,30)
        r=random.random()
        if r<0.55: m=n
        elif r<0.8: m=n+random.choice([-3,-2,-1,1,2,3])
        elif r<0.9: m=n+random.choice([-6,6])
        else: m=n+random.choice([40,80])     # try to break the alignment
        a+=fl+'GG'; b+=fl+'GG'
        pos.append((sc,i,n,m,len(a),len(b)))
        a+='CA'*n+'GG'; b+='CA'*m+'GG'
    tail=rnd(900); a+=tail; b+=tail
    for (s,i,n,m,pa,pb) in pos:
        if sc==2: pb=len(b)-pb-2*m
        truth.append((s,i,n,m,pa,pb))
    if sc==2: b=rc(b)
    A.append(('s%d'%sc,a)); B.append(('s%d'%sc,b))
for fn,S in (('A.fa',A),('B.fa',B)):
    with open(fn,'w') as f:
        for nm,s in S: f.write('>%s\n%s\n'%(nm,s))
with open('truth.tsv','w') as f:
    for t in truth: f.write('\t'.join(map(str,t))+'\n')
