from pathlib import Path
import datetime,hashlib,itertools,json
P=Path(__file__).resolve().parents[1]
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 out=P/'inputs';assert not (out/'seal.json').exists(),'Protocol already sealed'
 windows=[];contexts=[]
 for fs,shape,freq in itertools.product([30,80],['sine','harmonic'],itertools.product([.75,2,3.5,4.75],repeat=3)):
  w=dict(id=len(windows)+1,fs=fs,shape=shape,frequencies=list(freq),phase=[.17,.43,.79],seconds=10,amplitude=.2);windows.append(w)
  for perm in itertools.permutations(range(3)):contexts.append(dict(id=len(contexts)+1,window=w['id'],permutation=list(perm),budget=192))
 assert len(windows)==256 and len(contexts)==1536
 cohort=dict(schema=1,windows=windows,contexts=contexts);f=out/'cohort.json';f.write_text(json.dumps(cohort,separators=(',',':'))+'\n')
 source=P/'vendor/biopm/preprocessing.py';seal=dict(at=datetime.datetime.now(datetime.timezone.utc).isoformat(),stage='prospective_before_any_evaluation_extraction_or_scoring',protocol_sha256=h(P/'PROTOCOL.md'),cohort_sha256=h(f),paper_sha256=h(P/'sources/biopm-pmlr.pdf'),upstream_commit='41979e6c36decbd794e8e79550d98796efc47bdc',upstream_preprocessing_sha256=h(source),windows=256,contexts=1536)
 (out/'seal.json').write_text(json.dumps(seal,indent=2)+'\n');print(json.dumps(seal,indent=2))
if __name__=='__main__':main()
