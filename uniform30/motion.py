from retime import *
def run():
    rows=[];summary=[]
    for gap,T,p in [(20,35,.5),(20,40,.5),(20,40,.8),(19,40,1.3),(19,40,1.6),(19,35,1.3),(20,35,1.4),(20,30,.7)]:
        v=np.load(R/('path%d.npz'%gap))['V']
        q=resample(v,T,p)
        u=5.01*np.gradient(q,T/250,axis=0,edge_order=2)
        peak=max(abs(q+u).max(),abs(q-u).max())
        if peak>3.0:continue
        results=evaluate(q,T,T*2)
        rec=dict(gap=gap,T=T,scale=p,peak=peak,instant=results[0]['n_total'],settled=results[1]['n_total'])
        print(rec,flush=True)
        summary.append(rec)
        for rr in results:rows.append(dict(design=gap,scale=p,peak=peak,**rr))
        save('approaches.csv',rows)
        save('summary_approach.csv',summary)
if __name__=='__main__':run()

