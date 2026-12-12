# makes A-B-shuf.1aln, A-B.1aln with its alignments in a random order, as microhet must not
# rely on the alignments being sorted (e.g. ALNchain output is not):
#   ONEview A-B.1aln > AB.txt && python3 shuffle-aln.py AB.txt > AB-shuf.txt
#   ONEview -b -o A-B-shuf.1aln AB-shuf.txt && rm AB.txt AB-shuf.txt
import random, sys
L=open(sys.argv[1]).read().split('\n')
i=next(k for k,l in enumerate(L) if l.startswith('A '))
head,body=L[:i],L[i:]
blocks=[];cur=None
for l in body:
    if l.startswith('A '): cur=[l]; blocks.append(cur)
    elif l: cur.append(l)
random.seed(3); random.shuffle(blocks)
sys.stdout.write('\n'.join(head+[l for b in blocks for l in b])+'\n')
