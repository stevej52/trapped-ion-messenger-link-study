"""Cross every one-well input Pauli with every single physical read flip."""
from frames import *
from protect import canonical
def classify(obs,e,pin):
    corr=single.get(obs,0)
    if pin is not None:
        if not corr or ((corr>>(6*pin)) & 63)==0:return 0
    elif obs and (not corr or obs.bit_count()==2):
        return 0
    z=corr^e
    if z in basis:return 1
    if sy(z):return 2
    return 3
def run():
    rows=[]
    for seq,name in ((order,'original'),(canonical,'protected'),(canonical,'extended')):
        fs=faults(seq)
        for pinned in (False,True):
            counts=[0]*4
            for word,e0 in single.items():
                pin=(e0.bit_length()-1)//6 if pinned else None
                for tag,obs,e1 in fs:
                    if (name!='original' and tag.startswith('M9_')) or (name=='extended' and tag.startswith('M13_')):
                        counts[0]+=2
                        continue
                    y=classify(word^obs,e0^e1,pin)
                    counts[y]+=1
            q=sum(counts)
            assert q==378*(169 if name=='original' else 177 if name=='protected' else 185)
            rows.append(dict(sequence=name,correct_pin=int(pinned),patterns=q,**dict(zip(outcomes,counts))))
    print(*rows,sep='\n')
    write('one_site_input.csv',rows)
if __name__=='__main__':run()

