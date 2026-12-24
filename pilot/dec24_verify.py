"""Exploratory decomposition after the comparator failed eligibility.
Use the intersection of cells eligible under every grid. Recheck minimum arm sizes
until the retained set is stable. Never reassign the original depth bins.
"""
import hashlib,json
from pathlib import Path
def load(path):
    return json.loads(Path(path).read_text(encoding="utf8"))
from collections import defaultdict
import sqlite3
if hashlib.sha256(Path('counts.sqlite').read_bytes()).hexdigest()!='82d75205c24500986548456d5891bbe3ae89187a460101db542b41bb49fbdc75':
    raise ValueError('snapshot mismatch')
db=sqlite3.connect('file:counts.sqlite?mode=ro&immutable=1',uri=True)
# Only donor/label/depth aggregates in memory.
data=list(db.execute("""SELECT donor,label,depth,count(*),sum(PRKG1>0),
sum(PRKG1>0 AND KCNMA1>0),sum(PRKG1=0 AND KCNMA1>0)
FROM cells WHERE tissue='TG' AND broad='neuron'
GROUP BY donor,label,depth ORDER BY donor,label,depth"""))
db.close()
grids=(3,4,5)
old=load('runs/2026-12-23.json')['results']
out=[]
for donor in ['1','2','3']:
    rows=[x for x in data if x[0]==donor]
    totals=defaultdict(int)
    starts=defaultdict(int)
    keys={}
    for _,label,depth,n,*_ in rows:totals[label]+=n
    for i,(_,label,depth,n,*_) in enumerate(rows):
        for g in grids:keys[i,g]=(label,g*(2*starts[label]+n)//(2*totals[label]))
        starts[label]+=n
    def effect(ids,g):
        bins=defaultdict(list)
        for i in ids:bins[keys[i,g]].append(i)
        kept=set()
        gap=0
        total=0
        for group in bins.values():
            n,p,kp,kn=[sum(rows[i][j] for i in group) for j in (3,4,5,6)]
            if min(p,n-p)<10:continue
            kept.update(group)
            total+=n
            gap+=100*n*(kp/p-kn/(n-p))
        return kept,total,gap/total if total else None
    ids=set(range(len(rows)))
    original=[effect(ids,g) for g in grids]
    for j,(_,n,gap) in enumerate(original):
        if j==0:
            ref=next(x for x in load('history/030.json')['rows'] if x[0]==donor)
            expected=(ref[4],ref[-1])
        else:
            ref=next(x for x in old[j-1]['rows'] if x[:2]==[donor,None])
            expected=(ref[4]+ref[5],ref[10])
        if n!=expected[0] or abs(gap-expected[1])>1e-7:raise ValueError('replay mismatch')
    rounds=0
    while True:
        support=set.intersection(*(effect(ids,g)[0] for g in grids))
        if support==ids:break
        ids=support
        rounds+=1
    out.append([donor,sum(totals.values()),rounds,sum(rows[i][3] for i in ids),*[effect(ids,g)[2] for g in grids]])
print(out)

import re
from query import query
def require(ok,msg):
    if not ok:raise ValueError(msg)
def screen(gene):
    require(re.fullmatch('[A-Z0-9]+',gene),'bad symbol')
    return f"""WITH b AS (
 SELECT donor,label,depth,COUNT(*) n,
 COUNT(CASE WHEN {gene} IS NULL OR {gene}<0 THEN 1 END) bad,
 COUNT(CASE WHEN {gene}>0 THEN 1 END)-COUNT(CASE WHEN KCNMA1>0 THEN 1 END) delta
 FROM cells WHERE tissue='TG' AND broad='neuron' GROUP BY donor,label,depth
), q AS (
 SELECT *,CAST(4.0*(SUM(n) OVER(PARTITION BY donor,label ORDER BY depth)-0.5*n)
 /SUM(n) OVER(PARTITION BY donor,label) AS INTEGER) quartile FROM b
), a AS (
 SELECT donor,label,quartile,SUM(n) n,SUM(delta) delta,SUM(bad) bad FROM q GROUP BY donor,label,quartile
) SELECT donor,SUM(bad) bad,100.0*SUM(delta)/SUM(n) marginal_pp,
 100.0*SUM(abs(delta))/SUM(n) profile_pp FROM a GROUP BY donor ORDER BY donor"""

expected=load('dec24-diagnostics.json')
require(expected['common_support']['rows']==out,'common support mismatch')
for gene,rows in expected['screen'].items():
    require([list(row) for row in query(screen(gene))['rows']]==rows,'profile mismatch')
eligible=[g for g,rows in expected['screen'].items() if all(not bad and abs(m)<=10 and p<=15 for d,bad,m,p in rows)]
print('Exploratory matches among 47 alternatives',eligible)
