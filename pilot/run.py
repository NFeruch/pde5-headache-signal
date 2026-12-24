"""Private GameCube pilot. Model proposes data, never commands."""
import datetime as dt, hashlib, json, os, subprocess as sp, sys, time, traceback
from pathlib import Path as P
os.chdir(P(__file__).resolve().parent)
from query import query
from investigate import investigate, check_pair, normalize, PLAN, ANSWER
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
    if r['status']!='ok':return
    if r['role']=='researcher':
        for unit in r.get('investigations') or [r]:
            check_pair(unit['plan'],unit['results'])
            if unit.get('progress_review',{}).get('verdict','').upper()!='ACCEPT':
                raise ValueError('Unreviewed investigation')
        if r.get('progress_review',{}).get('verdict','').upper()!='ACCEPT':
            raise ValueError('Unreviewed research cannot be exported')
    obj={k:r[k] for k in ('date','role','status')}
    if r['status']=='ok':
        if 'plan' in r:
            obj['plan']={k:r['plan'][k] for k in 'question milestone decision_rule stop sql sensitivity'.split()}
            obj['results']=r['results']
        obj['answer']={k:v for k,v in r['answer'].items() if k in
            'milestone finding limitations decision next artifact verdict evidence rationale priority1 priority2 priority3 fallback stop'.split()}
    P('outbox').mkdir(exist_ok=True)
    save(P('outbox',r['date']+'.json'),obj)

def weekly(sample):
    return next((w for w in sample.get('windows',[]) if w.get('windowDurationMins')==10080),{})

def enforce_budget():
    from meter import sample
    current=weekly(sample())
    record.setdefault('meter_checks',[]).append(current)
    reset=current.get('resetsAt')
    if not reset:
        if used+spend(record)>=240000:
            raise RuntimeError('Weekly meter unavailable and fallback token limit reached')
        return
    points=0
    for path in P('meter').glob('*.json'):
        measurement=load(path)
        before=weekly(measurement.get('before',{}))
        after=current if path.stem==record['date'] else weekly(measurement.get('after',{}))
        if before.get('resetsAt')==reset==after.get('resetsAt'):
            points+=max(0,after['usedPercent']-before['usedPercent'])
    record['observed_weekly_points']=points
    if points>=20:raise RuntimeError('Observed weekly project use reached 20 points')

def ask(instruction,fields):
    if P('PAUSE').exists() or len(record.get('calls',[]))>=9 or time.monotonic()-start>1200:
        raise RuntimeError('Paused or recovery ceiling reached')
    enforce_budget()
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
    result=sp.run(args+['-'],input=prompt.encode(),capture_output=True,timeout=max(1,min(600,1300-(time.monotonic()-start))),creationflags=sp.CREATE_NO_WINDOW)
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
def research_session(prior):
    global context
    accepted=record['investigations']=[]
    def checkpoint():
        save(log,record)
    def request(prompt,fields):
        if fields=='verdict reason':
            prompt+=(' Separately decide what to do after acceptance. Default to CONTINUE whenever '
                     'any in-scope follow-up or distinct weekly priority can advance a decision today. '
                     'Use action DONE, BLOCKED or DIMINISHING only after checking alternatives. '
                     'In followup give the precise next question or concrete justification for stopping. '
                     'Passing this review alone is never a reason to stop.')
            fields+=' action followup'
        return ask(prompt,fields)
    for index in range(3):
        current=record['in_progress']={}
        try:
            current['answer']=investigate(current,request,query,checkpoint,prior)
        except Exception as exc:
            if not accepted or P('PAUSE').exists():raise
            record['unfinished']=str(exc)[:500]
            record['stop_reason']='Follow-up interrupted. Retain accepted work and retry unresolved item.'
            break
        review=current['progress_review']
        accepted.append(record.pop('in_progress'))
        prior.update(normalize(current['plan'][k]) for k in ('sql','sensitivity'))
        checkpoint()
        action=review['action'].strip().upper()
        if action in ('DONE','BLOCKED','DIMINISHING'):
            record['stop_reason']=action+' '+review['followup']
            break
        if len(record.get('calls',[]))>6 or index==2:
            record['stop_reason']='Insufficient calls for another reviewed investigation'
            break
        context+='\nAlready accepted this morning: '+dump([current['plan'],current['results'],current['answer']])
        context+='\nAdvance the next distinct decision now: '+review['followup']
    record['attempts']=[a for item in accepted for a in item['attempts']]
    record['progress_review']=accepted[-1]['progress_review']
    record['results']=[result for item in accepted for result in item['results']]
    def combine(section,key):
        values=[item[section][key] for item in accepted]
        if len(values)==1:return values[0]
        if key in ('sql','sensitivity'):
            return '\n'.join(f'-- Investigation {i}\n'+s.rstrip().rstrip(';')+';' for i,s in enumerate(values,1))
        return '\n'.join(f'{i}. {s}' for i,s in enumerate(values,1))
    record['plan']={k:combine('plan',k) for k in PLAN.split()}
    return {k:combine('answer',k) for k in ANSWER.split()}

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
    for h in history[-6:]:
        if h.get('unfinished'):context+='\nUnfinished follow-up: '+dump([h['unfinished'],h.get('in_progress',{}).get('attempts',[])[:1]])[:2500]
        if h.get('stop_reason'):context+='\nReason for stopping: '+h['stop_reason']
        if h.get('recovery'):context+='\\nIncident and corrective evidence: '+dump(h['recovery'])
        if h.get('attempts'):context+='\\nDefects corrected or unresolved: '+dump([a.get('defect') for a in h['attempts']])
    if P('30-1-code.json').exists() and (len(history)<4 or 'audit' in record['role']):
        context+='\nTask 030 replay, same SQLite snapshot. Historical eligibility and results: '+dump([load('30-1-code.json'),load('30-1-results.json')])
    context+='\nReview prior evidence before continuing. Explain a discrepancy or state why prior results support the next step. Avoid duplicating queries. If a decision requires a changed endpoint, flag it for Friday and proceed with independent in-scope work. Never claim verification without evidence.'
    if record['role']=='researcher':
        context+='\nSQLite cells(tissue TG or CC, donor, cohort, label, broad e.g. neuron, depth, raw counts: '+','.join(load('validated.json')['genes'])+').'
        prior={normalize(v) for h in history for item in h.get('investigations') or [h]
               for k,v in item.get('plan',{}).items() if k in ('sql','sensitivity')}
        answer=research_session(prior)
    elif 'audit' in record['role']:
        context+='\nObserved weekly metrics: '+dump([dict(date=r['date'],duration=r.get('seconds'),queries=len(r.get('results',[])),errors=sum('error' in o for o in r.get('results',[])),usage=r.get('usage')) for r in week])
        answer=ask('For each dated investigation state accept, revise or reject and why. Identify which questions remain open. Include a concrete fallback if stalled. Explicitly name the active next practice in practice even on rollback. Critique evidence, drift, omissions, wasted work and underreach. First Friday independently challenge whole strategy and justify next month. Write Nick a standalone evidence brief. Compare prior trial to baseline with rates of usable answers, errors and tokens. Keep only on measured benefit, otherwise revert or extend. Give ONE safe procedural practice for next week, baseline, metric and rollback rule. No changes to mission, permissions, endpoints or budget.','milestone verdict evidence limitations artifact next practice baseline metric rollback disposition')
    else:
        answer=ask('Set a prioritized, nonduplicative week of feasible TG/CC analyses. Each item needs decision, minimum, stretch, stop and fallback. Carry unresolved failures first if valuable. Explain how this improves the showcase.','milestone rationale priority1 priority2 priority3 fallback stop')
    if record['role']!='researcher':
        review=ask('Challenge this proposal against actual prior evidence. Require a concrete new '
            'decision, distinct executable next steps, and specific stop conditions. Friday must '
            'adjudicate each run and choose a measurable change. Return ACCEPT or REVISE. '
            +dump(answer),'verdict reason')
        if review['verdict'].upper()!='ACCEPT':
            answer=ask('Fix these defects while preserving validated evidence: '+dump([answer,review]),' '.join(answer))
            review=ask('Recheck revision. ACCEPT only with specific evidence and decisions. '+dump([answer,review]),'verdict reason')
            if review['verdict'].upper()!='ACCEPT':raise ValueError('Strategic review failed')
        record['progress_review']=review
        if 'audit' in record['role']:
            state['trial']={k:answer[k] for k in 'practice baseline metric rollback disposition'.split()}
        else:state['week']=answer
    record['answer']=answer
    record['rejected_attempts']=sum('defect' in x for x in record.get('attempts',[]))
    record['review_required']=record['role']=='researcher'
    save('state.json',state)
    record['status']='ok'
    report='# PDE5 | '+str(today)+' | '+record['role']+'\n\n'+ '\n\n'.join('## '+k.title()+'\n\n'+v for k,v in answer.items())
    if record.get('stop_reason'):report+='\n\nSession stop: '+record['stop_reason']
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
    if log.exists():sys.exit(0 if load(log).get('status')=='ok' else 1)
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
        git('add','runs','state.json','LATEST.md')
        if P('outbox').exists():git('add','outbox')
        git('commit','-m','Pilot '+str(today)+' '+record['status'])