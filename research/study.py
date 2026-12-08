"""Audit fixed token retention using the pinned native extractor."""
from pathlib import Path
from bisect import bisect_left,bisect_right
from fractions import Fraction
import argparse,hashlib,importlib.util,itertools,json,math,platform,sys,time,warnings
import numpy as np
P=Path(__file__).resolve().parents[1]
METHODS=['source-prefix','time-prefix','time-quantiles','axis-minimax']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(path,data):path.write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+'\n')
def native_module():
 spec=importlib.util.spec_from_file_location('native_biopm_preprocessing',P/'vendor/biopm/preprocessing.py');m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);return m
def signal(w):
 t=np.arange(w['seconds']*w['fs'],dtype=np.float64)/w['fs'];columns=[]
 for f,phase in zip(w['frequencies'],w['phase']):
  theta=2*np.pi*f*t+phase;y=np.sin(theta)
  if w['shape']=='harmonic':y=y+.2*np.sin(2*theta+.31)
  columns.append(.2*y)
 return t,np.column_stack(columns)
def validate_context(c):
 assert set(c)=={'id','window','permutation','budget'} and type(c['id']) is int and c['id']>0 and type(c['window']) is int and c['window']>0
 assert type(c['permutation']) is list and all(type(v) is int for v in c['permutation']) and sorted(c['permutation'])==[0,1,2] and type(c['budget']) is int and c['budget']==192

def select_minimax(tokens,k,fs):
 if not tokens:return [],0,[]
 lanes=[[t for t in tokens if t['axis']==a] for a in range(3)]
 for lane in lanes:lane.sort(key=lambda t:(t['u'],t['ordinal']))
 def covering(radius):
  selected=[]
  for lane in lanes:
   coords=[t['u'] for t in lane];j=0
   while j<len(lane):
    center=bisect_right(coords,coords[j]+radius)-1;selected.append(lane[center]['id']);j=bisect_right(coords,coords[center]+radius)
  return selected
 low,high=0,20*fs
 while low<high:
  mid=(low+high)//2
  if len(covering(mid))<=k:high=mid
  else:low=mid+1
 core=covering(low);chosen=set(core)
 for token in sorted(tokens,key=lambda t:(t['u'],t['axis'],t['ordinal'])):
  if len(chosen)==k:break
  chosen.add(token['id'])
 assert len(chosen)==k
 return sorted(chosen),low,core

def measure(tokens,chosen,fs):
 selected=set(chosen);missing=[];worst=0;counts=[]
 for axis in range(3):
  lane=[t for t in tokens if t['axis']==axis];kept=sorted(t['u'] for t in lane if t['id'] in selected);counts.append(len(kept))
  if lane and not kept:missing.append(axis);continue
  for token in lane:
   j=bisect_left(kept,token['u']);near=[abs(token['u']-kept[i]) for i in [j-1,j] if 0<=i<len(kept)];worst=max(worst,min(near))
 radius=None if missing else worst
 return dict(selected=sorted(chosen),retained_counts=counts,missing_axes=missing,radius=radius,radius_seconds=None if radius is None else [Fraction(radius,2*fs).numerator,Fraction(radius,2*fs).denominator])

def summarize(rows,windows):
 byid={w['id']:w for w in windows}
 def group(a):
  out=dict(contexts=len(a),over_budget=sum(r['reference_count']>192 for r in a),comparisons={})
  for control in METHODS[:-1]:
   counts=dict(lower=0,equal=0,higher=0,infinite_control=0);deltas=[]
   for r in a:
    if r['reference_count']<=192:continue
    own=r['methods']['axis-minimax']['radius'];other=r['methods'][control]['radius']
    if other is None:counts['lower']+=1;counts['infinite_control']+=1
    else:
     counts['lower' if own<other else 'higher' if own>other else 'equal']+=1;deltas.append(Fraction(other-own,2*byid[r['window']]['fs']))
   mean=sum(deltas,Fraction())/len(deltas) if deltas else None
   counts['mean_radius_reduction_seconds']=None if mean is None else [mean.numerator,mean.denominator];out['comparisons'][control]=counts
  out['methods']={m:dict(missing_axis_contexts=sum(bool(r['methods'][m]['missing_axes']) for r in a),max_radius_seconds=max([Fraction(*r['methods'][m]['radius_seconds']) for r in a if r['methods'][m]['radius_seconds'] is not None]+[Fraction()])) for m in METHODS}
  for m in METHODS:
   q=out['methods'][m]['max_radius_seconds'];out['methods'][m]['max_radius_seconds']=[q.numerator,q.denominator]
  return out
 out=group(rows);out['windows']=len(windows);out['strata']={}
 for key in ['fs','shape']:
  out['strata'][key]={str(v):group([r for r in rows if byid[r['window']][key]==v]) for v in sorted(set(w[key] for w in windows))}
 permutation={m:dict(radius_varies=0,selected_set_varies=0) for m in METHODS}
 for w in windows:
  rs=[r for r in rows if r['window']==w['id']]
  for m in METHODS:
   permutation[m]['radius_varies']+=len({r['methods'][m]['radius'] for r in rs})>1
   permutation[m]['selected_set_varies']+=len({tuple(r['methods'][m]['selected']) for r in rs})>1
 out['permutation_groups']=permutation;return out

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,default=P/'results');args=parser.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
 seal=json.loads((P/'inputs/seal.json').read_text());assert sha(P/'inputs/cohort.json')==seal['cohort_sha256'] and sha(P/'PROTOCOL.md')==seal['protocol_sha256'] and sha(P/'vendor/biopm/preprocessing.py')==seal['upstream_preprocessing_sha256']
 cohort=json.loads((P/'inputs/cohort.json').read_text());assert len(cohort['windows'])==256 and len(cohort['contexts'])==1536
 native=native_module();saved_windows=[];rows=[];native_calls=0;native_fields=0
 for w in cohort['windows']:
  t,x=signal(w);cfg=native.PreprocessConfig(target_fs=w['fs'],pad_size=4096);patch,info,pos,cross_idx,cross_time=native.detect_zero_crossings(x,t,cfg);native_calls+=1;assert len(patch)<4096
  tokens=[];axis_ord=[0,0,0]
  for i,row in info.iterrows():
   a=int(row['axis']);axis_ord[a]+=1;token=dict(id=len(tokens)+1,axis=a,ordinal=axis_ord[a],u=int(row['start_point']+row['end_point']),position=float(pos[i]),patch=patch[i].tolist())
   for key in ['start_point','end_point','len','dirct','peaks']:token[key]=int(row[key])
   for key in ['min','max']:token[key]=float(row[key])
   tokens.append(token)
  n=len(tokens);k=min(192,n);minimax,radius,core=select_minimax(tokens,k,w['fs']);window=dict(context=w,tokens=tokens,uncapped_crossing_indices=[a.tolist() for a in cross_idx],uncapped_crossing_times=cross_time);saved_windows.append(window)
  lookup={(a,j+1):token for a in range(3) for j,token in enumerate([v for v in tokens if v['axis']==a])}
  for c in [v for v in cohort['contexts'] if v['window']==w['id']]:
   validate_context(c);perm=c['permutation'];cfg=native.PreprocessConfig(target_fs=w['fs'],pad_size=192);p2,i2,pos2,_,_=native.detect_zero_crossings(x[:,perm],t,cfg);native_calls+=1
   prefix=[v['id'] for axis in perm for v in tokens if v['axis']==axis][:k];assert len(p2)==k
   actual_ord=[0,0,0]
   for j,row in i2.iterrows():
    col=int(row['axis']);axis=perm[col];actual_ord[col]+=1;ref=lookup[axis,actual_ord[col]];assert ref['id']==prefix[j] and np.array_equal(p2[j],np.asarray(ref['patch'])) and pos2[j]==ref['position']
    for key in ['start_point','end_point','len','min','max','dirct','peaks']:assert row[key]==ref[key]
    native_fields+=41
   packed=native.pack_window(p2,i2,pos2,cfg);assert packed.shape==(192,38)
   order=sorted(tokens,key=lambda v:(v['u'],perm.index(v['axis']),v['ordinal']));timeprefix=[v['id'] for v in order[:k]];quantile=[order[((2*j+1)*n)//(2*k)]['id'] for j in range(k)] if k else []
   choices={'source-prefix':prefix,'time-prefix':timeprefix,'time-quantiles':quantile,'axis-minimax':minimax};methods={m:measure(tokens,v,w['fs']) for m,v in choices.items()}
   assert methods['axis-minimax']['radius']==radius
   if n<=192:assert all(m['radius']==0 for m in methods.values())
   rows.append(dict(id=c['id'],window=w['id'],permutation=perm,reference_count=n,budget=k,methods=methods,minimax_certificate=dict(radius=radius,core=core),native_pack_sha256=hashlib.sha256(packed.tobytes()).hexdigest()))
  if w['id']%32==0:print('Completed window',w['id'],flush=True)
 dump(out/'tokens.json',saved_windows);dump(out/'study.json',rows);summary=summarize(rows,cohort['windows']);summary.update(tokens_sha256=sha(out/'tokens.json'),study_sha256=sha(out/'study.json'),native_calls=native_calls,native_fields_matched=native_fields,cohort_sha256=seal['cohort_sha256']);dump(out/'summary.json',summary)
 dump(out/'execution.json',dict(python=sys.version,platform=platform.platform(),seconds=time.perf_counter()-start,native_calls=native_calls,scope='Only native detect_zero_crossings and pack_window; no filters/model/checkpoints/classifier execution'))
 print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
