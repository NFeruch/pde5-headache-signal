import run as r, tempfile, os, sqlite3
from pathlib import Path
r.verify()
assert r.routing('researcher')==('gpt-6.2-sol','high')
assert r.routing('architect')==('gpt-6.3-astra','low')
assert r.routing(r.role(r.dt.date(2027,1,1)))[1]=='medium'
for q in ["delete from cells","select * from sqlite_master","attach database 'x' as x"]:
    try:r.query(q)
    except sqlite3.Error:pass
    else:raise AssertionError(q)
import investigate as lab
from unittest.mock import patch
import meter
r.record={'date':'2026-12-24','usage':[]}
r.used=0
with tempfile.TemporaryDirectory() as tmp:
    here=Path.cwd()
    os.chdir(tmp)
    Path('meter').mkdir()
    def sample(p,reset=1):return {'windows':[dict(usedPercent=p,resetsAt=reset,windowDurationMins=10080)]}
    r.save('meter/2026-12-24.json',{'before':sample(40)})
    with patch.object(meter,'sample',return_value=sample(60)):
        try:r.enforce_budget()
        except RuntimeError:pass
        else:raise AssertionError('20 points exceeded')
    with patch.object(meter,'sample',return_value=sample(62,2)):r.enforce_budget()
    os.chdir(here)

def exercise(first,second,fail=False,verdict='ACCEPT'):
    log={}
    valid='SELECT COUNT(PRKG1) AS n FROM cells'
    sensitivity='SELECT COUNT(*) AS n FROM cells WHERE PRKG1>0'
    def respond(prompt,fields):
        vals={'sql':valid if fields=='sql sensitivity' and not fail else first,
              'sensitivity':sensitivity if fields=='sql sensitivity' and not fail else second,
              'verdict':verdict}
        return {k:vals.get(k,'fixture') for k in fields.split()}
    try:lab.investigate(log,respond,r.query,lambda:None,set())
    except RuntimeError:
        if not fail:raise
        assert 'progress_review' not in log
        assert len(log['attempts'])==3
    else:
        assert not fail and len(log['attempts'])==2
        assert log['progress_review']['verdict']=='ACCEPT'
    return log
bad='SELECT COUNT(t.PRGK1) AS n FROM cells t'
ok='SELECT COUNT(PRKG1) AS n FROM cells'
exercise(bad,bad+' WHERE depth>0')
exercise(ok,bad)
exercise('SKIP','SKIP',True)
exercise(bad,bad,True)
exercise(ok,ok,True)
exercise(ok,'SELECT MAX(depth) FROM cells',True,'REPAIR')
for badresult in [{'error':'test'},{'columns':['n'],'rows':[]},{'columns':['status','n'],'rows':[['invalid',10]]}]:
    try:lab.validate(badresult)
    except ValueError:pass
    else:raise AssertionError('failed output accepted')
with tempfile.TemporaryDirectory() as tmp:
    here=Path.cwd()
    os.chdir(tmp)
    r.export(dict(date='2026-12-24',role='researcher',status='failed'))
    assert not Path('outbox').exists()
    os.chdir(here)
print('PASS real SQLite typo recovery, partial failure, skipped queries, duplicates, exhausted retries, failed review, invalid outputs, export, budget and reset')
root=Path.cwd()
with tempfile.TemporaryDirectory() as t:
    os.chdir(t)
    try:
        Path('runs').mkdir(); r.save('validated.json',{'genes':[]})
        Path('BASELINE.md').write_text('test')
        r.save('state.json',{'week':'initial'})
        r.git=lambda *a:'test'
        r.verify=lambda:None
        r.sha=lambda f:'hash'
        def fake(prompt,fields):
            vals={'sql':f'SELECT COUNT(*) AS n FROM cells WHERE depth>{day}',
                  'sensitivity':f'SELECT MAX(depth) AS hi FROM cells WHERE depth>{day}',
                  'verdict':'ACCEPT','action':'DONE'}
            return {k:vals.get(k,'mock_'+k) for k in fields.split()}
        r.query=lambda s:{'columns':['n'],'rows':[[103021 if 'COUNT' in s else 123]]}
        r.ask=fake
        for day in [22,23,24,25,28,29]:
            r.today=r.dt.date(2026,12,day)
            r.log=Path('runs',str(day)+'.json')
            r.record=dict(role=r.role(r.today),date=str(r.today),usage=[],status='started')
            r.run()
            if day==23:
                assert 'SELECT COUNT(*) AS n FROM cells WHERE depth>22' in r.context and '103021' in r.context
            if day==25:assert '103021' in r.context and 'Observed weekly metrics' in r.context
            r.export(r.record)
            assert not {'usage','mission','error','version','calls'} & r.load('outbox/'+str(r.today)+'.json').keys()
            r.save(r.log,r.record)
            if day==28:assert 'mock_practice' in r.context
            if day==29:assert 'mock_priority1' in r.context and 'mock_practice' in r.context
        assert 'independent' in r.role(r.dt.date(2027,1,1))
        assert r.role(r.dt.date(2026,12,26))=='off'
        for i in range(4):r.save(Path('runs',str(i)+'.json'),dict(r.record,date='2026-12-28'))
        r.log=Path('runs/extra.json')
        try:r.run()
        except RuntimeError:assert Path('PAUSE').exists()
        else:raise AssertionError('pilot overrun')
    finally:os.chdir(root)
print('PASS baseline, SQL isolation, Friday feedback, Monday handoff, Tuesday continuity, roles and pilot stop')
# Inject only model responses. All six aggregate queries run against the real snapshot.
def continuation(stop_after,fail=False):
    calls=[]
    def scripted(prompt,fields):
        calls.append(fields)
        n=len(r.record['investigations'])+1
        if n>1:
            assert 'advance donor '+str(n) in r.context
            assert 'evidence from '+str(n-1) in r.context
        if fail and n==2:raise RuntimeError('Injected interruption')
        base=f" FROM cells WHERE tissue='TG' AND broad='neuron' AND donor='{n}'"
        values=dict(sql='SELECT COUNT(*) AS n'+base,sensitivity='SELECT SUM(PRKG1>0) AS positive'+base,
                    finding='evidence from '+str(n),verdict='ACCEPT',
                    action='DONE' if n==stop_after else 'CONTINUE',followup='advance donor '+str(n+1))
        return {k:values.get(k,'fixture') for k in fields.split()}
    r.context='test'
    r.record=dict(role='researcher',date='2026-12-24')
    with tempfile.TemporaryDirectory() as tmp:
        r.log=Path(tmp)/'test.json'
        with patch.object(r,'ask',scripted),patch.object(r,'query',lab_query):
            answer=r.research_session(set())
        results=r.record['results']
        count=1 if fail else min(3,stop_after)
        assert len(results)==2*count
        assert [o['rows'][0][0] for o in results]==[1946,1357,1785,1196,142,100][:2*count]
        assert len(calls)==3*count+int(fail)
        assert ('unfinished' in r.record)==fail
        print('PASS',len(calls),'calls',len(results),'real queries',r.record['stop_reason'])
from query import query as lab_query
continuation(4)
continuation(2)
continuation(3,True)
