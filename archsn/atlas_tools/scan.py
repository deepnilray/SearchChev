import requests, json, sys
from concurrent.futures import ThreadPoolExecutor
def g(i):
    for _ in range(3):
        try:
            r=requests.get(f'https://fallingstar-data.com/forcedphot/queue/{i}/',timeout=20)
            if r.status_code==404: return None
            q=r.json(); return dict(id=i,comment=q.get('comment'),ra=q.get('ra'),dec=q.get('dec'),fin=q.get('finishtimestamp'),url=q.get('result_url'))
        except Exception: pass
    return dict(id=i,err=1)
lo,hi=int(sys.argv[1]),int(sys.argv[2])
with ThreadPoolExecutor(12) as ex: R=[x for x in ex.map(g,range(lo,hi+1)) if x]
ours=[x for x in R if x.get('comment') and 'SearchChev' in x['comment']]
json.dump(ours,open(f'jobs_{lo}.json','w')); print(lo,hi,'seen',len(R),'ours',len(ours),'err',sum(1 for x in R if x.get('err')))
