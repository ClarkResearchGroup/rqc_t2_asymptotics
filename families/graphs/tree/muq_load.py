import json, numpy as np
def load(fn='results/muq/e1.jsonl'):
    D={}
    for l in open(fn):
        d=json.loads(l); D.setdefault(d['q'],{})[(d['n'],d['chi'])]=d['E_S']
    return D
if __name__=='__main__':
    D=load()
    for q in sorted(D):
        print(q, {k:'%.13f'%v for k,v in sorted(D[q].items())})
