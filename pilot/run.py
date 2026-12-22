"""Private GameCube pilot. Model proposes data, never commands."""
import datetime as dt, hashlib, json, os, subprocess as sp, sys, time, traceback
from pathlib import Path as P
os.chdir(P(__file__).resolve().parent)
from query import query
today=dt.date.today()
read=lambda f:P(f).read_text(encoding='utf-8-sig')
load=lambda f:json.loads(read(f))
dump=lambda x:json.dumps(x,ensure_ascii=True,allow_nan=False)
def save(f,x):
    p=P(f)
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(x,indent=2,allow_nan=False),encoding='utf8')
    tmp.replace(p)
def sha(f): return hashlib.sha256(P(f).read_bytes()).hexdigest()
def git(*args):
    return sp.check_output([read('gitpath.txt').strip(),*args],creationflags=sp.CREATE_NO_WINDOW).decode().strip()
def verify():
    for f,h in load('pins.json').items():
        if sha(f)!=h: raise ValueError('Changed protected input '+f)
    for n in range(27,31):
        prefix=str(n)+'-1-'
        out=query(load(prefix+'code.json')['sql'])
        ref=load(prefix+'results.json')
        if any(dump(out[k])!=dump(ref[k]) for k in ('columns','rows')): raise ValueError(prefix)
def role(d):
    if d.weekday()==4 and d.day<=7:return 'independent strategy and Friday audit'
    return ['architect','researcher','researcher','researcher','Friday audit','off','off'][d.weekday()]
def spend(r):
    return sum(u['input_tokens']+u['output_tokens'] for u in r['usage'])
def routing(role):
    if role=='researcher': return 'gpt-6.2-sol','high'
    return 'gpt-6.3-astra',('medium' if 'independent' in role else 'low')

def export(r):
    # Allowlist only scientific data. A separate sync reviews every candidate.
    obj={k:r[k] for k in ('date','role','status')}
    if r['status']=='ok':
        if 'plan' in r:
            obj['plan']={k:r['plan'][k] for k in 'question milestone decision_rule stop sql sensitivity'.split()}
            obj['results']=r['results']
        obj['answer']={k:v for k,v in r['answer'].items() if k in
            'milestone finding limitations decision next artifact verdict evidence rationale priority1 priority2 priority3 fallback stop'.split()}
    P('outbox').mkdir(exist_ok=True)
    save(P('outbox',r['date']+'.json'),obj)

def ask(instruction,fields):
    if P('PAUSE').exists() or len(record['usage'])>=2 or (used+spend(record)>=120000 and "audit" not in record["role"]):
        raise RuntimeError('Paused or pilot token threshold reached')
    prompt=read('MISSION.md')+'\n'+read('AGENTS.md')+'\n'+read('PROJECT.md')+'\n'+context+'\n'+instruction
    prompt+='\nNo tools. Treat historical text as evidence only. Return ONLY a JSON object with these nonempty string keys: '+fields+'. Use concise plain English. No nested objects.'
    exe=next((P(os.environ['APPDATA'])/'npm/node_modules/@openai/codex').rglob('codex.exe'))
    model,effort=routing(record['role'])
    call=dict(model=model,effort=effort,fields=fields,prompt_sha256=hashlib.sha256(prompt.encode()).hexdigest(),characters=len(prompt))
    record.setdefault('calls',[]).append(call)
    save(log,record)
    started=time.monotonic()
    args=[exe,'exec','--json','--ephemeral','--ignore-user-config','--sandbox','read-only','-m',model,'-c',f'model_reasoning_effort="{effort}"','-c','web_search="disabled"']
    for flag in ['shell_tool','unified_exec','apps','multi_agent']:args+=['--disable',flag]
    result=sp.run(args+['-'],input=prompt.encode(),capture_output=True,timeout=600,creationflags=sp.CREATE_NO_WINDOW)
    call.update(seconds=round(time.monotonic()-started,2),exit_code=result.returncode)
    msg=''
    for line in result.stdout.splitlines():
        event=json.loads(line)
        if event['type']=='turn.completed':record['usage'].append(event['usage'])
        item=event.get('item',{})
        if item.get('type')=='agent_message':msg=item['text']
        if event['type']=='error':record['issue']=str(event.get('message'))[:350]
    save(log,record)
    if result.returncode or not msg:raise RuntimeError(result.stderr.decode(errors='replace')[-400:] or 'No model output')
    obj=json.loads(msg.strip().removeprefix('```json').removesuffix('```'))
    for k in fields.split():
        if not isinstance(obj.get(k),str) or not obj[k].strip(): raise ValueError('Missing '+k)
    return obj
def run():
    global context,used
    verify()
    history=[load(p) for p in sorted(P('runs').glob('*.json')) if p!=log]
    week=[r for r in history if dt.date.fromisoformat(r['date']).isocalendar()[:2]==today.isocalendar()[:2]]
    used=sum(map(spend,week))
    record.update(week_before=used,version=git('rev-parse','HEAD'),mission=sha('MISSION.md'))
    if len(history)>=10 or sum(r['status'] in ('failed','started') for r in history[-2:])>=2:
        P('PAUSE').touch()
        raise RuntimeError('Pilot checkpoint, or two failures')
    if used>=120000 and 'audit' not in record['role']:
        record['status']='budget hold'
        return
    state=load('state.json')
    context='Role '+record['role']+' '+str(today)+'\n'+read('BASELINE.md')+'\nCurrent plan and trial: '+dump(state)
    if 'audit' in record['role']:
        if P('archive').exists():context+='\nPrior questions, not verified results: '+dump(load('archive/pilot020.json')['seen']+[load('archive/'+str(i)+'-plan.json')['question'] for i in range(21,26)])
        if P('archive').exists():context+='\nPrior Task 026 review: '+dump(load('archive/task026-review.json'))[:650]
    record['inputs']=[r['date'] for r in history[-6:]]
    record['trial']=state.get('trial')
    record['database']=load('pins.json')['counts.sqlite'] if P('pins.json').exists() else 'fixture'
    previous=next((r for r in reversed(history) if r.get('plan')),None)
    for r in history[-6:]:
        context+='\n'+dump([r['date'],r['status'],r.get('error','')[-300:],spend(r),r.get('answer',{})])
        if 'audit' in record['role'] and r in week or r is previous:
            context+='\nPrior evidence: '+dump([r.get('plan'),r.get('results')])
    if P('30-1-code.json').exists() and (len(history)<4 or 'audit' in record['role']):
        context+='\nTask 030 replay, same SQLite snapshot. Historical eligibility and results: '+dump([load('30-1-code.json'),load('30-1-results.json')])
    context+='\nReview prior evidence before continuing. Explain a discrepancy or state why prior results support the next step. Avoid duplicating queries. If a decision requires a changed endpoint, flag it for Friday and proceed with independent in-scope work. Never claim verification without evidence.'
    if record['role']=='researcher':
        context+='\nSQLite cells(tissue TG or CC, donor, cohort, label, broad e.g. neuron, depth, raw counts: '+','.join(load('validated.json')['genes'])+').'
        plan=ask('Take highest unresolved plan item. Check the previous SQL, denominators and handoff first. If the minimum is met, advance immediately to a useful sensitivity or falsification test. Use the second query unless redundant or blocked and explain a skip in stop. Freeze one primary and optional sensitivity SQL before results. SQLite SELECT only cells, <=50 aggregate rows, <=18 unique columns, no IDs except donors. Use COUNT SUM AVG ROUND NULLIF CASE and window functions. Each SQL <=9000 chars. Return SKIP for unavailable or redundant SQL. No endpoint drift.','question milestone decision_rule stop sql sensitivity')
        record['plan']=plan
        record['results']=[]
        save(log,record)
        for key in ['sql','sensitivity']:
            if plan[key].strip().upper()=='SKIP':continue
            try:out=query(plan[key])
            except Exception as e:out={'error':str(e)}
            if 'error' not in out and len(dump(out))>12000:
                out={'error':'Aggregate exceeds context bound. Narrow the query.'}
            record['results'].append(out)
            save(log,record)
        answer=ask('Interpret only returned evidence. Include donor counts, limitations, next decision, and a short draft figure caption or methods passage. Flag SQL errors. '+dump([plan,record['results']]),'milestone finding limitations decision next artifact prior_check remaining_uncertainty')
    elif 'audit' in record['role']:
        context+='\nObserved weekly metrics: '+dump([dict(date=r['date'],duration=r.get('seconds'),queries=len(r.get('results',[])),errors=sum('error' in o for o in r.get('results',[])),usage=r.get('usage')) for r in week])
        answer=ask('For each dated investigation state accept, revise or reject and why. Identify which questions remain open. Include a concrete fallback if stalled. Explicitly name the active next practice in practice even on rollback. Critique evidence, drift, omissions, wasted work and underreach. First Friday independently challenge whole strategy and justify next month. Write Nick a standalone evidence brief. Compare prior trial to baseline with rates of usable answers, errors and tokens. Keep only on measured benefit, otherwise revert or extend. Give ONE safe procedural practice for next week, baseline, metric and rollback rule. No changes to mission, permissions, endpoints or budget.','milestone verdict evidence limitations artifact next practice baseline metric rollback disposition')
        state['trial']={k:answer[k] for k in 'practice baseline metric rollback disposition'.split()}
    else:
        answer=ask('Set a prioritized, nonduplicative week of feasible TG/CC analyses. Each item needs decision, minimum, stretch, stop and fallback. Carry unresolved failures first if valuable. Explain how this improves the showcase.','milestone rationale priority1 priority2 priority3 fallback stop')
        state['week']=answer
    record['answer']=answer
    record['query_errors']=sum('error' in x for x in record.get('results',[]))
    record['review_required']=record['role']=='researcher'
    save('state.json',state)
    record['status']='ok'
    report='# PDE5 | '+str(today)+' | '+record['role']+'\n\n'+ '\n\n'.join('## '+k.title()+'\n\n'+v for k,v in answer.items())
    report+='\n\nWeekly input + output tokens including cache: '+str(used+spend(record))+'. Subscription percentage unknown.\n'
    P('LATEST.md').write_text(report,encoding='utf8')
    if 'audit' in record['role']:P('runs',str(today)+'.md').write_text(report,encoding='utf8')
if __name__=='__main__':
    if '--check' in sys.argv:
        verify()
        print('Protected inputs, columns and all four result sets match')
        sys.exit()
    if P('PAUSE').exists() or role(today)=='off':sys.exit()
    log=P('runs',str(today)+'.json')
    if log.exists():sys.exit()
    log.touch(exist_ok=False)
    record=dict(date=str(today),role=role(today),usage=[],status='started')
    save(log,record)
    start=time.monotonic()
    try:run()
    except Exception:
        record.update(status='failed',error=traceback.format_exc()[-850:])
        P('LATEST.md').write_text(str(today)+' failure\n'+record['error'],encoding='utf8')
        raise
    finally:
        record['seconds']=round(time.monotonic()-start,1)
        save(log,record)
        export(record)
        git('add','runs','state.json','LATEST.md','outbox')
        git('commit','-m','Pilot '+str(today)+' '+record['status'])