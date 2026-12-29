"""Assess a second, ideal outer correction and identify ambiguous first records."""
from dirty import *
def run():
    rows=[]
    tags=[]
    for seq,name in ((order,'original'),(canonical,'protected'),(canonical,'extended')):
        fs=faults(seq)
        hist=Counter()
        suspects=Counter()
        for word,e0 in single.items():
            for tag,obs,e1 in fs:
                if (name!='original' and tag.startswith('M9_')) or (name=='extended' and tag.startswith('M13_')):
                    hist['held_first']+=2
                    continue
                view=word^obs
                r=classify(view,e0^e1,None)
                if r in (0,1,3):
                    hist[['held_first','correct_first','residual','silent_first'][r]]+=1
                    if r==3:suspects[view]+=1
                    continue
                rem=e0^e1^single.get(view,0)
                s=sy(rem)
                assert s
                if s not in single:out='unrecognized'
                elif s.bit_count()==2:out='held_next'
                elif (rem^single[s]) in basis:out='correct_next'
                else:out='silent_next'
                hist[out]+=1
                if out=='silent_next':suspects[view]+=1
        print(name,hist,'suspects',len(suspects),'clean?',suspects[0])
        rows.append(dict(plan=name,n=sum(hist.values()),veto_words=len(suspects),veto_zero=suspects[0],
            **{key:hist[key] for key in ['held_first','correct_first','silent_first','correct_next','held_next','unrecognized','silent_next']}))
        tags.extend(dict(plan=name,word=w,occurrences=n) for w,n in suspects.items())
    write('residual.csv',rows);write('ambiguous.csv',tags)
if __name__=='__main__':run()
