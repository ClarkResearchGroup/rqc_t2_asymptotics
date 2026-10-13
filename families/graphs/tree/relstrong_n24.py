import os,sys,json,time
os.environ['OMP_NUM_THREADS']='1'; os.environ['VECLIB_MAXIMUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
_HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.dirname(_HERE))))
from families.graphs.tree import mn_exact as ME
n=int(sys.argv[1]); site=int(sys.argv[2]); m=int(sys.argv[3])
r=ME.route_b_one(n,site,m,time.perf_counter()+520)
json.dump(r,open(os.path.join(_HERE,'results','relstrong',f'routeB_n{n}_site{site}.json'),'w'),indent=1,default=float)
print({k:v for k,v in r.items()})
