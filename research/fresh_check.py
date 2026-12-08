"""Preserve originals while comparing two fresh native extraction runs."""
from pathlib import Path
import hashlib,json,platform,subprocess,sys,tempfile
P=Path(__file__).resolve().parents[1]
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def compare(a,b,key=''):
 if key in ['native_pack_sha256','tokens_sha256','study_sha256']:return 0
 if isinstance(a,dict):assert a.keys()==b.keys();return max([compare(a[k],b[k],k) for k in a]+[0])
 if isinstance(a,list):assert len(a)==len(b);return max([compare(x,y,key) for x,y in zip(a,b)]+[0])
 if isinstance(a,float):assert isinstance(b,(int,float));delta=abs(a-b);assert delta<1e-9,(key,a,b,delta);return delta
 assert a==b,(key,a,b);return 0

def main():
 original={n:sha(P/'results'/n) for n in ['tokens.json','study.json','summary.json']}
 with tempfile.TemporaryDirectory() as d:
  a,b=Path(d)/'a',Path(d)/'b'
  for folder in [a,b]:subprocess.run([sys.executable,str(P/'research/study.py'),'--output',str(folder)],check=True,stdout=subprocess.DEVNULL)
  for n in original:assert (a/n).read_bytes()==(b/n).read_bytes(),n
  subprocess.run([sys.executable,str(P/'research/check.py'),'--results',str(a),'--report',str(P/'analysis/fresh-independent-validation.json')],check=True,stdout=subprocess.DEVNULL)
  delta=max(compare(json.loads((a/n).read_text()),json.loads((P/'results'/n).read_text())) for n in original)
  old=json.loads((P/'results/study.json').read_text());fresh=json.loads((a/'study.json').read_text());pack_different=sum(x['native_pack_sha256']!=y['native_pack_sha256'] for x,y in zip(old,fresh))
 assert original=={n:sha(P/'results'/n) for n in original}
 result=dict(passed=True,python=sys.version,platform=platform.platform(),two_same_environment_replays_byte_identical=True,originals_preserved=True,fresh_outputs_independently_checked=True,max_original_vs_fresh_float_difference=delta,native_float32_pack_hashes_differing_from_original=pack_different,scope='All integer identities, selections, endpoints and aggregates exact; spline floats absolute tolerance1e-9; original pack/file hashes identify original bytes and can differ across environments without implying changed integer science')
 (P/'analysis/fresh-environment.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
