import sqlite3,sys,json,time,math
def query(sql):
 if not 10<len(sql)<=9000:raise ValueError('SQL size')
 db=sqlite3.connect('file:counts.sqlite?mode=ro&immutable=1',uri=True)
 db.execute('PRAGMA query_only=1')
 db.execute('PRAGMA trusted_schema=OFF')
 db.execute('PRAGMA temp_store=MEMORY')
 db.setlimit(sqlite3.SQLITE_LIMIT_LENGTH,100000)
 db.setlimit(sqlite3.SQLITE_LIMIT_COLUMN,90)
 db.setlimit(sqlite3.SQLITE_LIMIT_EXPR_DEPTH,80)
 db.setlimit(sqlite3.SQLITE_LIMIT_COMPOUND_SELECT,12)
 db.setconfig(sqlite3.SQLITE_DBCONFIG_DEFENSIVE,True)
 allow='count min max sum total avg abs coalesce nullif round ifnull sqrt pow power ln log exp row_number dense_rank rank ntile lag lead iif floor ceil'.split()
 def guard(op,a,b,dbname,src):
  if op==sqlite3.SQLITE_SELECT or (op==sqlite3.SQLITE_READ and a=='cells' and b not in ['ROWID','rowid']) or (op==sqlite3.SQLITE_FUNCTION and b in allow):return sqlite3.SQLITE_OK
  return sqlite3.SQLITE_DENY
 db.set_authorizer(guard)
 start=time.monotonic()
 db.set_progress_handler(lambda: int(time.monotonic()-start>12),10000)
 c=db.execute(sql)
 cols=[x[0] for x in c.description]
 if len(cols)>18 or len(set(cols))!=len(cols):raise ValueError('Use at most 18 unique output columns')
 rows=c.fetchmany(51)
 if not 1<=len(rows)<=50:raise ValueError('Need 1-50 aggregate rows')
 if any(type(v)==str and len(v)>70 for row in rows for v in row):raise ValueError('No large strings')
 return dict(columns=cols,rows=rows)
if __name__=='__main__':
 try:print(json.dumps(query(sys.stdin.read()),allow_nan=False))
 except Exception as e:print(json.dumps(dict(error=str(e)[:300])))
