import sys
L={}
for l in open('lucy_anchors.txt'):
    x,k=map(int,l.split()); L[x]=k
bad=0;n=0
for f in ('out1.txt','out2.txt'):
    for l in open(f):
        p=l.split()
        if p and p[0]=='ANCHOR':
            x,k=int(p[1]),int(p[2])
            if x in L:
                n+=1
                if L[x]!=k: bad+=1; print("MISMATCH",x,k,L[x])
                else: print("ok",x,k)
print("compared",n,"mismatches",bad)
