import subprocess,sys,threading,queue,os
orders=[int(x) for x in open(sys.argv[1]).read().split()]; tag=sys.argv[2]; W=4
cnt=dict(tuple(map(int,l.split())) for l in open('counts.txt'))
q=queue.Queue()
for n in orders:
    k=cnt[n]; step=250
    for a in range(1,k+1,step): q.put((n,a,min(k,a+step-1)))
lock=threading.Lock()
def work():
    while True:
        try:n,a,b=q.get_nowait()
        except queue.Empty:return
        code=f'Read("lib.g");c:=[0,0,0];;mn:=[10^9,0];;for i in [{a}..{b}] do x:=test(SmallGroup({n},i));c[x[1]+1]:=c[x[1]+1]+1; if x[1]=1 and x[3]<=x[2] then Print("HIT {n} ",i," b=",x[2]," s=",x[3],"\\n");fi; if x[1]=1 and x[3]/x[2]<mn[1] then mn:=[x[3]/x[2],i];fi;od;Print("DONE {n} {a} {b} ",c[1]," ",c[2]," ",c[3]," min ",mn[1]," ",mn[2],"\\n");\n'
        r=subprocess.run(['gap','-q','-l',''+os.environ.get('SMALLGRP_ROOT','')+';'],input=code,capture_output=True,text=True)
        with lock:
            with open(f'out_{tag}.txt','a') as f: f.write(r.stdout if 'DONE' in r.stdout else f'FAIL {n} {a} {b} {r.stdout[-200:]!r} {r.stderr[-200:]!r}\n')
ts=[threading.Thread(target=work) for _ in range(W)];[t.start() for t in ts];[t.join() for t in ts]
