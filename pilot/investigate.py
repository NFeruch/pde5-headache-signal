"""Require executed evidence, repair technical failures, and challenge the conclusion."""
import json
import sqlite3

PLAN='question milestone decision_rule stop sql sensitivity'
ANSWER='milestone finding limitations decision next artifact prior_check remaining_uncertainty'
RULES="""Select an unresolved decision. Require an aggregate primary query and a distinct
sensitivity, falsification or diagnostic query that could change the interpretation.
Use only cells, SQLite SELECT or WITH, at most 9000 characters, 18 unique columns,
50 aggregate rows, no individual records. Avoid constant settings tables, use literals.
Use count sum avg min max abs round nullif coalesce or window ranks. Freeze thresholds
and exclusions. No SKIP. Do not repackage a prior result. If a planned test is infeasible,
quantify why and resolve a separate open question in scope. Do not shop for positive results."""
def normalize(s):
    return ' '.join(s.lower().split()).rstrip(';')

def validate(output):
    if set(output)!={'columns','rows'} or not output['rows']:
        raise ValueError('Expected nonempty aggregate results')
    cols=output['columns']
    if not cols or len(cols)>18 or len(set(cols))!=len(cols) or len(output['rows'])>50:
        raise ValueError('Invalid aggregate dimensions')
    for row in output['rows']:
        if len(row)!=len(cols) or not any(isinstance(v,(float,int)) for v in row):
            raise ValueError('No numeric evidence. Quantify exclusions or failed eligibility.')
        if 'status' in cols and row[cols.index('status')]!='ok':
            raise ValueError('Scientific stop condition. Report quantitative diagnostic instead.')
    if len(json.dumps(output,allow_nan=False))>12000:raise ValueError('Narrow aggregate output')

def check_pair(plan,results):
    if len(results)!=2:raise ValueError('Missing primary or challenge')
    if normalize(plan['sql'])==normalize(plan['sensitivity']):raise ValueError('Duplicate check')
    for item in results:validate(item)

def investigate(record,ask,query,checkpoint,prior):
    attempts=record['attempts']=[]
    plan=None
    repair=''
    cache={}
    for cycle in range(3):
        attempt={'cycle':cycle+1}
        attempts.append(attempt)
        try:
            if plan is None:
                plan=ask(RULES+' '+repair,PLAN)
                frozen={k:plan[k] for k in PLAN.split()[:-2]}
            else:
                patch=ask(RULES+' Repair the implementation only. Preserve the original question, '
                    'comparator, endpoint and thresholds. No changing criteria after results. '
                    'Keep passing SQL unchanged unless the review identifies a defect. '
                    +json.dumps([plan,repair]),'sql sensitivity')
                plan={**frozen,'sql':patch['sql'],'sensitivity':patch['sensitivity']}
            attempt['plan']=plan
            checkpoint()
            results=[]
            problems=[]
            for key in ('sql','sensitivity'):
                s=plan[key]
                try:
                    if normalize(s) in prior:raise ValueError('Prior query. Supply a new test.')
                    if not normalize(s).startswith(('with ','select ')) or 'cells' not in s.lower():
                        raise ValueError('Missing analysis of cells')
                    if s not in cache:
                        cache[s]=query(s)
                    validate(cache[s])
                    results.append(cache[s])
                except (ValueError,sqlite3.Error) as exc:
                    problems.append(key+' '+str(exc)[:220])
            attempt['results']=results
            checkpoint()
            if problems:raise ValueError(' | '.join(problems))
            check_pair(plan,results)
            evidence=json.dumps([plan,results])
            answer=ask('Interpret actual results under the frozen rules. Quantify the primary and '
                'challenge results and who was excluded. Explain the decision changed or ruled out, '
                'limitations and next step. Supply a reusable results paragraph or caption. '+evidence,ANSWER)
            attempt['answer']=answer
            checkpoint()
            review=ask('Audit this proposed research record from scratch. Check SQL against design, '
                'stop rules, novelty, numeric claims, denominators, exclusions and independent units. '
                'Accept a rigorous negative result or quantified barrier with a decision. Reject '
                'busywork, unsupported claims and inconclusive output with no new information. '
                'Return verdict ACCEPT, REWRITE if only prose needs repair, or REPAIR for technical '
                'failure. Explain the concrete decision and any defect. Compare to original plan. '
                +json.dumps([attempts[0].get('plan'),plan,results,answer]),'verdict reason')
            attempt['review']=review
            checkpoint()
            if review['verdict'].upper()=='REWRITE':
                answer=ask('Correct interpretation only. '+json.dumps([plan,results,answer,review]),ANSWER)
                attempt['revision']=answer
                review=ask('Recheck revised conclusion and prior defect. ACCEPT only if supported '
                    'and substantive, otherwise REPAIR. '+json.dumps([plan,results,answer,review]),'verdict reason')
                attempt['revision_review']=review
            if review['verdict'].upper()!='ACCEPT':raise ValueError(review['reason'])
            record.update(plan=plan,results=results,progress_review=review)
            return answer
        except (ValueError,KeyError) as exc:
            repair=str(exc)[:800]
            attempt['defect']=repair
            checkpoint()
            if cycle==1 and not any(a.get('results') for a in attempts):
                repair='Blocked on '+repair+'. Pick a distinct, feasible fallback from the weekly plan. Preserve original as unresolved.'
                plan=None
    raise RuntimeError('No accepted evidence after bounded recovery: '+repair)
