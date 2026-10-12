import json,glob
from fractions import Fraction as F
C={}
for h in range(1,9):
    best=None
    for f in glob.glob(f'results/guess_lvl/h{h}_K16.json')+glob.glob(f'results/museries/h{h}_K1[13].json')+glob.glob(f'results/guess_lvl/h{h}_K14.json'):
        d=json.load(open(f))
        if best is None or len(d['coeffs'])>len(best): best=d['coeffs']
    if best: C[h]=[F(c) for c in best]
d=json.load(open('results/museries/coeffs.json'))['coeffs']
C['inf']=[F(d[f'c{k}']) for k in range(17)]
if __name__=='__main__':
    for h in C: print(h,len(C[h]))
    hs=sorted(h for h in C if h!='inf')
    for k in range(0,17):
        row=[]
        for h in hs[1:]:
            if k<len(C[h]) and k<len(C[h-1]): row.append(str(C[h][k]-C[h-1][k]))
            else: row.append('?')
        print(k,row)
