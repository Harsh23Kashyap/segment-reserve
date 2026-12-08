from pathlib import Path
import hashlib,json,shutil
P=Path(__file__).resolve().parent;out=P/'website';out.mkdir(exist_ok=True);data=out/'data';data.mkdir(exist_ok=True)
windows=json.loads((P/'results/tokens.json').read_text());rows=json.loads((P/'results/study.json').read_text());summary=json.loads((P/'results/summary.json').read_text());seal=json.loads((P/'inputs/seal.json').read_text());cases=[];chunks={}
for start in range(0,len(windows),8):
 name=f'windows-{start//8+1:02}.json';group=[dict(window=w,results=rows[(w['context']['id']-1)*6:w['context']['id']*6]) for w in windows[start:start+8]];f=data/name;f.write_text(json.dumps(group,separators=(',',':'),allow_nan=False)+'\n');chunks[name]=dict(bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest())
 for w in group:
  c=w['window']['context']
  for r in w['results']:cases.append(dict(id=r['id'],window=c['id'],chunk=name,frequencies=c['frequencies'],fs=c['fs'],shape=c['shape'],permutation=r['permutation'],count=r['reference_count'],prefix=r['methods']['source-prefix']['radius'],quantile=r['methods']['time-quantiles']['radius'],minimax=r['methods']['axis-minimax']['radius']))
(data/'index.json').write_text(json.dumps(dict(cases=cases,chunks=chunks,summary=summary,seal=seal),separators=(',',':'))+'\n')
for f in (P/'src').iterdir():shutil.copy2(f,out/f.name)
shutil.copy2(P/'PROTOCOL.md',out/'PROTOCOL.md')
(out/'404.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Window not found — Segment Reserve</title><main><h1>This route has no saved window.</h1><p><a href="/segment-reserve/">Return to Segment Reserve</a> and choose a context from1to1536.</p></main></html>')
assert len(cases)==1536 and len(chunks)==32
print('Built',len(cases),'contexts in',len(chunks),'verified-hash shards; no scientific rescoring')
