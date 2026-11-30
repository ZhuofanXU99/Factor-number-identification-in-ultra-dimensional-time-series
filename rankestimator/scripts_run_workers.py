"""Launch independent MATLAB processes; numerical work remains MATLAB/MEX."""
import argparse,concurrent.futures,subprocess,pathlib,time,json
p=argparse.ArgumentParser();p.add_argument('kinds',nargs='+');p.add_argument('--workers',type=int,default=16);a=p.parse_args()
root=pathlib.Path(__file__).resolve().parent;logdir=root/'validation';logdir.mkdir(exist_ok=True)
def run(i):
    expr="maxNumCompThreads(1); "+'; '.join(f"Run_V6_Worker('{k}',{i},{a.workers})" for k in a.kinds)+";"
    log=logdir/('_'.join(a.kinds)+f'_worker_{i:02d}.log')
    with log.open('w') as f:
        r=subprocess.run(['/home/xuzf/Matlab/bin/matlab','-singleCompThread','-batch',expr],cwd=root,stdout=f,stderr=subprocess.STDOUT)
    return i,r.returncode,str(log)
start=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as pool:
 for i,code,log in pool.map(run,range(1,a.workers+1)):
  print(f'worker {i}: exit {code}, {log}',flush=True)
print('Wall seconds',time.time()-start,flush=True)
