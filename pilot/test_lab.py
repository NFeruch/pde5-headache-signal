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
            return {k:('SKIP' if k in ['sql','sensitivity'] else 'mock_'+k) for k in fields.split()}
        r.ask=fake
        for day in [22,23,24,25,28,29]:
            r.today=r.dt.date(2026,12,day)
            r.log=Path('runs',str(day)+'.json')
            r.record=dict(role=r.role(r.today),date=str(r.today),usage=[],status='started')
            r.run()
            if day==22:
                r.record['plan']['sql']='SELECT COUNT(*) AS n FROM cells'
                r.record['results']=[{'columns':['n'],'rows':[[103021]]}]
            if day==23:
                assert 'SELECT COUNT(*) AS n FROM cells' in r.context and '103021' in r.context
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