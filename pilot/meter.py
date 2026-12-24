import json,os,subprocess as sp,time,threading,sys
from pathlib import Path
def snapshot():
    exe=next((Path(os.environ['APPDATA'])/'npm/node_modules/@openai/codex').rglob('codex.exe'))
    with sp.Popen([exe,'app-server'],stdin=sp.PIPE,stdout=sp.PIPE,stderr=sp.DEVNULL,creationflags=sp.CREATE_NO_WINDOW) as p:
        timer=threading.Timer(15,p.kill)
        timer.start()
        try:
            for i,m,params in [(1,'initialize',{'clientInfo':{'name':'pilot_meter','version':'1.0'}}),(2,'account/rateLimits/read',{})]:
                p.stdin.write((json.dumps(dict(id=i,method=m,params=params))+'\n').encode())
                p.stdin.flush()
                for line in p.stdout:
                    obj=json.loads(line)
                    if obj.get('id')==i:break
                else:raise TimeoutError()
                if 'error' in obj:raise ValueError(m)
                if i==1:
                    p.stdin.write(b'{"method":"initialized"}\n')
            d=obj['result']['rateLimits']
            return {'time':int(time.time()),'id':d.get('limitId'),'windows':[d[k] for k in ('primary','secondary') if d.get(k)]}
        finally:
            timer.cancel()
            p.kill()
def sample():
    try:return snapshot()
    except Exception as e:return {'unavailable':type(e).__name__}
def measure():
    from datetime import date
    import run
    day=date.today().isoformat()
    log=Path('meter',day+'.json')
    if Path('PAUSE').exists() or Path('runs',day+'.json').exists():return
    log.parent.mkdir(exist_ok=True)
    data={'before':sample()}
    run.save(log,data)
    try:
        code=sp.call([sys.executable,'run.py'],creationflags=sp.CREATE_NO_WINDOW)
        data['exit']=code
    finally:
        time.sleep(12)
        data['after']=sample()
        def weekly(key):
            return next((w for w in data[key].get('windows',[]) if w.get('windowDurationMins')==10080),{})
        a,b=weekly('before'),weekly('after')
        if a.get('resetsAt') and a['resetsAt']==b.get('resetsAt'):
            data['observed_points']=b['usedPercent']-a['usedPercent']
        run.save(log,data)
    sys.exit(code)
if __name__=='__main__':
    if '--scheduled' in sys.argv:measure()
    else:print(sample())