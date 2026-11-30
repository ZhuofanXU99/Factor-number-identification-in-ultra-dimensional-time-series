import subprocess,concurrent.futures,pathlib
root=pathlib.Path(__file__).resolve().parent;w=24
def run(i):
 log=root/'validation'/f'remaining_worker_{i:02d}.log'
 expr=f"maxNumCompThreads(1); Run_V6_Remaining({i},{w});"
 with log.open('w') as f:r=subprocess.run(['taskset','-c',str(2*(i-1)),'/home/xuzf/Matlab/bin/matlab','-singleCompThread','-batch',expr],cwd=root,stdout=f,stderr=subprocess.STDOUT)
 return i,r.returncode
with concurrent.futures.ThreadPoolExecutor(max_workers=w) as p:
 for i,c in p.map(run,range(1,w+1)):print(i,c,flush=True)
