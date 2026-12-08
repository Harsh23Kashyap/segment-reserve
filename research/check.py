"""Independent interval dynamic programming and saved-receipt validation."""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
import argparse,hashlib,itertools,json,math,time
P=Path(__file__).resolve().parents[1];NAMES=['source-prefix','time-prefix','time-quantiles','axis-minimax']
def checksum(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def validate_tokens(ts,fs):
 assert [t['id'] for t in ts]==list(range(1,len(ts)+1))
 for t in ts:
  assert type(t['axis']) is int and t['axis'] in [0,1,2] and type(t['ordinal']) is int and t['ordinal']>0
  assert type(t['start_point']) is int and type(t['end_point']) is int and 0<=t['start_point']<t['end_point']<10*fs
  assert t['u']==t['start_point']+t['end_point'] and t['len']==t['end_point']-t['start_point']+2
  assert t['dirct'] in [-1,1] and len(t['patch'])==32 and all(math.isfinite(v) for v in t['patch']) and math.isfinite(t['min']) and math.isfinite(t['max'])
  assert abs(t['position']-t['u']/(20*fs))<1e-14
 for a in range(3):
  lane=[t for t in ts if t['axis']==a];assert [t['ordinal'] for t in lane]==list(range(1,len(lane)+1));assert all(x['u']<=y['u'] for x,y in zip(lane,lane[1:]))

def radius(ts,chosen):
 keep={t['id']:t for t in ts if t['id'] in chosen};worst=0;missing=[];counts=[]
 for a in range(3):
  origin=[t for t in ts if t['axis']==a];centers=[t['u'] for t in keep.values() if t['axis']==a];counts.append(len(centers))
  if origin and not centers:missing.append(a);continue
  for t in origin:worst=max(worst,min(abs(t['u']-v) for v in centers))
 return None if missing else worst,missing,counts

def minimum_centers(coordinates,R):
 if not coordinates:return 0
 n=len(coordinates)
 @lru_cache(None)
 def dp(i):
  if i==n:return 0
  options=[]
  for c in coordinates:
   if abs(c-coordinates[i])<=R:
    j=i
    while j<n and coordinates[j]<=c+R:j+=1
    assert j>i;options.append(1+dp(j))
  return min(options)
 return dp(0)

def check(root,report):
 start=time.perf_counter();cohort=json.loads((P/'inputs/cohort.json').read_text());seal=json.loads((P/'inputs/seal.json').read_text());assert checksum(P/'PROTOCOL.md')==seal['protocol_sha256'] and checksum(P/'inputs/cohort.json')==seal['cohort_sha256']
 expected_windows=list(itertools.product([30,80],['sine','harmonic'],itertools.product([.75,2,3.5,4.75],repeat=3)))
 assert len(cohort['windows'])==256 and len(cohort['contexts'])==1536
 for i,(w,e) in enumerate(zip(cohort['windows'],expected_windows),1):assert w==dict(id=i,fs=e[0],shape=e[1],frequencies=list(e[2]),phase=[.17,.43,.79],seconds=10,amplitude=.2)
 for i,c in enumerate(cohort['contexts'],1):assert c==dict(id=i,window=(i-1)//6+1,permutation=list(list(itertools.permutations(range(3)))[(i-1)%6]),budget=192)
 windows=json.loads((root/'tokens.json').read_text());rows=json.loads((root/'study.json').read_text());summary=json.loads((root/'summary.json').read_text());assert len(windows)==256 and len(rows)==1536
 assert summary['tokens_sha256']==checksum(root/'tokens.json') and summary['study_sha256']==checksum(root/'study.json') and summary['cohort_sha256']==seal['cohort_sha256']
 token_count=0;selection_count=0;certificates=0
 for i,w in enumerate(windows,1):
  assert w['context']==cohort['windows'][i-1];validate_tokens(w['tokens'],w['context']['fs']);token_count+=len(w['tokens'])
  for r,c in zip(rows[(i-1)*6:i*6],cohort['contexts'][(i-1)*6:i*6]):
   ts=w['tokens'];fs=w['context']['fs'];n=len(ts);k=min(192,n);assert r['id']==c['id'] and r['window']==i and r['permutation']==c['permutation'] and r['reference_count']==n and r['budget']==k and set(r['methods'])==set(NAMES)
   sorted_time=sorted(ts,key=lambda t:(t['u'],c['permutation'].index(t['axis']),t['ordinal']));native=[t['id'] for a in c['permutation'] for t in ts if t['axis']==a][:k]
   for method in NAMES:
    m=r['methods'][method];chosen=m['selected'];assert chosen==sorted(set(chosen)) and len(chosen)==k and set(chosen)<=set(range(1,n+1))
    rad,missing,counts=radius(ts,chosen);assert m['radius']==rad and m['missing_axes']==missing and m['retained_counts']==counts
    q=None if rad is None else Fraction(rad,2*fs);assert m['radius_seconds']==(None if q is None else [q.numerator,q.denominator]);selection_count+=len(chosen)
    if method=='source-prefix':assert chosen==sorted(native)
    if method=='time-prefix':assert chosen==sorted(t['id'] for t in sorted_time[:k])
    if method=='time-quantiles':assert chosen==sorted(sorted_time[int(Fraction((2*j+1)*n,2*k))]['id'] for j in range(k))
    if n<=192:assert chosen==list(range(1,n+1)) and rad==0
   cert=r['minimax_certificate'];assert cert==rows[(i-1)*6]['minimax_certificate'];R=cert['radius'];assert R==r['methods']['axis-minimax']['radius'] and type(R) is int and R>=0
   core=cert['core'];assert len(core)==len(set(core)) and set(core)<=set(r['methods']['axis-minimax']['selected']);assert radius(ts,core)[0]<=R
   filled=set(core)
   for t in sorted(ts,key=lambda t:(t['u'],t['axis'],t['ordinal'])):
    if len(filled)==k:break
    filled.add(t['id'])
   assert sorted(filled)==r['methods']['axis-minimax']['selected']
   if c['permutation']==[0,1,2]:
    lanes=[[t['u'] for t in ts if t['axis']==a] for a in range(3)]
    assert sum(minimum_centers(lane,R) for lane in lanes)<=k
    if R>0:assert sum(minimum_centers(lane,R-1) for lane in lanes)>k
    certificates+=1
   assert len(r['native_pack_sha256'])==64 and all(v in '0123456789abcdef' for v in r['native_pack_sha256'])
 # Recompute numerical summaries without importing the scorer.
 byid={w['id']:w for w in cohort['windows']}
 def aggregate(subset):
  expected={'contexts':len(subset),'over_budget':sum(r['reference_count']>192 for r in subset),'comparisons':{},'methods':{}}
  for control in NAMES[:3]:
   a={'lower':0,'equal':0,'higher':0,'infinite_control':0};delta=[]
   for r in subset:
    if r['reference_count']<=192:continue
    x=r['methods']['axis-minimax']['radius'];y=r['methods'][control]['radius']
    if y is None:a['lower']+=1;a['infinite_control']+=1
    else:a['lower' if x<y else 'equal' if x==y else 'higher']+=1;delta.append(Fraction(y-x,2*byid[r['window']]['fs']))
   q=sum(delta,Fraction())/len(delta) if delta else None;a['mean_radius_reduction_seconds']=None if q is None else [q.numerator,q.denominator];expected['comparisons'][control]=a
  for name in NAMES:
   q=max([Fraction(*r['methods'][name]['radius_seconds']) for r in subset if r['methods'][name]['radius_seconds'] is not None]+[Fraction()]);expected['methods'][name]={'missing_axis_contexts':sum(len(r['methods'][name]['missing_axes'])>0 for r in subset),'max_radius_seconds':[q.numerator,q.denominator]}
  return expected
 full=aggregate(rows)
 for key,v in full.items():assert summary[key]==v,key
 for key in ['fs','shape']:
  for value in sorted(set(w[key] for w in cohort['windows'])):assert summary['strata'][key][str(value)]==aggregate([r for r in rows if byid[r['window']][key]==value])
 for name in NAMES:
  varying_radius=varying_set=0
  for i in range(256):
   chunk=rows[i*6:(i+1)*6];varying_radius+=len({r['methods'][name]['radius'] for r in chunk})>1;varying_set+=len({tuple(r['methods'][name]['selected']) for r in chunk})>1
  assert summary['permutation_groups'][name]==dict(radius_varies=varying_radius,selected_set_varies=varying_set)
 assert summary['windows']==256 and summary['native_calls']==1792 and summary['native_fields_matched']==sum(r['budget']*41 for r in rows)
 result=dict(passed=True,contexts=1536,windows=256,tokens=token_count,selected_token_receipts=selection_count,independent_DP_optimality_certificates=certificates,all_radii_memberships_strata_and_aggregates_checked=True,seconds=time.perf_counter()-start,scope='Saved integer endpoints and all selection policies checked; native extraction replay is separate; core optimality checked by independent interval DP, not scorer import')
 report.parent.mkdir(exist_ok=True,parents=True);report.write_text(json.dumps(result,indent=2)+'\n');return result
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--results',type=Path,default=P/'results');p.add_argument('--report',type=Path,default=P/'analysis/independent-validation.json');a=p.parse_args();print(json.dumps(check(a.results,a.report),indent=2))
