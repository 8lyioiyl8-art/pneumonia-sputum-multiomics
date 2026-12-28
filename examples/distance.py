"""Artificial inputs only. The two function bodies are copied verbatim from the S8 matched-set source."""
def tv0(a,b):
 return 1-sum(min(x,b.get(k,0)) for k,x in a.items())

def norm(z):
 tot=sum(z.values())
 return {k:v0/tot for k,v0 in z.items()} if tot>0 else {}

if __name__=='__main__':
    left=norm({'a':3,'b':1})
    right=norm({'a':1,'b':3})
    assert left and right
    assert tv0(left,right)==0.5
    assert tv0(left,left)==0.0
    assert tv0(left,{'c':1.0})==1.0
    print('Synthetic contribution-distance checks passed.')
