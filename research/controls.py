"""Hand-enumerated interval cases, invalid inputs and planted saved-result corruption."""
from pathlib import Path
import argparse,copy,hashlib,itertools,json,shutil,tempfile,time
import check as independent
from study import select_minimax,measure,validate_context
P=Path(__file__).resolve().parents[1]
def tokens(lanes):
 return [dict(id=i+1,axis=a,ordinal=j+1,u=u) for i,(a,j,u) in enumerate((a,j,u) for a,coords in enumerate(lanes) for j,u in enumerate(coords))]
def fail(fn):
 try:fn()
 except (AssertionError,ValueError,KeyError,TypeError):return True
 raise AssertionError('Invalid or corrupted input unexpectedly accepted')
def main():
 start=time.perf_counter();hands=[]
 cases=[('empty',[[],[],[]],0,0),('single-axis',[[0,10,20],[],[]],1,10),('three-axis',[[0,20],[0,20],[0,20]],3,20),('underbudget',[[0],[10],[20]],3,0),('asymmetric',[[0,2,4,6,8],[0,8],[0,8]],5,4),('duplicate-coordinates',[[0,0,10],[],[]],2,0),('endpoints',[[0,20,40],[],[]],2,20)]
 for name,lanes,k,expected in cases:
  ts=tokens(lanes);selected,radius,core=select_minimax(ts,k,30);assert len(selected)==k and radius==expected and independent.radius(ts,selected)[0]==radius
  brute=[]
  for chosen in itertools.combinations(range(1,len(ts)+1),k):
   r=independent.radius(ts,chosen)[0]
   if r is not None:brute.append(r)
  assert min(brute or [0])==expected
  assert sum(independent.minimum_centers(lane,expected) for lane in lanes)<=k
  if expected>0:assert sum(independent.minimum_centers(lane,expected-1) for lane in lanes)>k
  hands.append(dict(name=name,expected_radius=expected,selected=selected,exhaustive_center_subsets_checked=True))
 valid=dict(id=1,window=1,permutation=[0,1,2],budget=192);bad=[]
 for key,value in [('id',0),('id',True),('window',0),('window',1.5),('permutation',[0,0,2]),('permutation',[False,1,2]),('permutation',[0,1]),('budget',191),('budget',192.0)]:
  c=copy.deepcopy(valid);c[key]=value;assert fail(lambda:validate_context(c));bad.append(dict(field=key,value=value))
 source_rows=json.loads((P/'results/study.json').read_text());source_tokens=json.loads((P/'results/tokens.json').read_text());source_summary=json.loads((P/'results/summary.json').read_text());mutations=[]
 names=['duplicate-selection','radius','token-coordinate','token-waveform','certificate-core','certificate-radius','native-physical-mapping','aggregate','stratum']
 with tempfile.TemporaryDirectory() as d:
  root=Path(d)
  for name in names:
   rows=copy.deepcopy(source_rows);ws=copy.deepcopy(source_tokens);summary=copy.deepcopy(source_summary)
   if name=='duplicate-selection':rows[0]['methods']['source-prefix']['selected'][0]=rows[0]['methods']['source-prefix']['selected'][1]
   elif name=='radius':rows[0]['methods']['source-prefix']['radius']+=1
   elif name=='token-coordinate':ws[0]['tokens'][0]['u']+=1
   elif name=='token-waveform':ws[0]['tokens'][0]['patch'][0]=float('nan')
   elif name=='certificate-core':rows[0]['minimax_certificate']['core'][0]=99999
   elif name=='certificate-radius':rows[0]['minimax_certificate']['radius']+=1
   elif name=='native-physical-mapping':rows[0]['permutation']=[2,1,0]
   elif name=='aggregate':summary['comparisons']['time-quantiles']['lower']+=1
   elif name=='stratum':summary['strata']['fs']['30']['over_budget']+=1
   for filename,data in [('study.json',rows),('tokens.json',ws)]: (root/filename).write_text(json.dumps(data,separators=(',',':'))+'\n')
   summary['study_sha256']=independent.checksum(root/'study.json');summary['tokens_sha256']=independent.checksum(root/'tokens.json');(root/'summary.json').write_text(json.dumps(summary)+'\n')
   assert fail(lambda:independent.check(root,root/'report.json'));mutations.append(dict(name=name,rejected_after_recomputing_file_hashes=True))
 result=dict(passed=True,hand_groups=hands,invalid_contexts=bad,planted_corruptions=mutations,originals_preserved=True,seconds=time.perf_counter()-start,scope='Independent DP compared against exhaustive subsets on seven hand cases; nine invalid contexts and nine internally corrupted saved result sets rejected, with file hashes recomputed')
 (P/'analysis/controls.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
