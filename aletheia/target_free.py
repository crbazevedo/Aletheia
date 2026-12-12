"""M10-W calibration: target-free cuts, then complete known five-variable comparison."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
from random import Random
import argparse
import copy
import json
import numpy as np
from . import joint_information as j
from . import separation as s

ROOT=Path(__file__).resolve().parent.parent
# Comparator only. DFZ arXiv:0910.0284v3 (1)-(24), printed pp.2-3.
# Signed CMI terms: ab/c denotes I(A;B|C), a:bc means I(A;BC).
DFZ=[
('-ab','ab/c ab/d cd/e ae'),
('-ab','ab/c ac/d ad/e be'),
('-ab','ac ab/d be/c ad/ce'),
('-ab','ac ab/de bd/c ae/cd'),
('-ab','ac bd/c ae/d ab/ce bc/de'),
('-ab','ac bd/e de/c ab/cd ac/de'),
('-ab','ac/d ae/c bd bd/ce ab/de'),
('-2ab','ab/c ab/d ab/e cd cd:e'),
('-2ab','ac ab/d ab/e de b:de/c'),
('-2ab','ab/c ab/d cd ae bd/e ac/de'),
('-a:bc','ac/bd a:ce ab/de bd/ce'),
('-a:bc','ac ab/d ad/e be/c ac/be ce/bd'),
('-a:bc','ab/d a:ce bd/ce ac/be ce/bd'),
('-a:bc','ad be/d ab/ce ac/bd ac/de'),
('-a:bc','ad be/d ac/e ab/cd ac/bd bd/ce'),
('-a:bc','ab/cd ac/bd bc:d/e bc/de ae'),
('-ab:cd','ab:d ad/bc bd/ac ac/be bc/ae ab/de ce/d'),
('-ab -ac','bc ab/d ac/d bd/e cd/e ae'),
('-ab -ac','bd 2ac/d ab/e de be/cd cd/be'),
('-ab -ac','bc bd ac/d ab/e ae/b cd/e be/cd'),
('-ab -ac','bd ac/d ad/e ce ab/ce bc/de be/cd'),
('-2ab -ac','ab/c ab/d cd ac/e ad/e 2be bc/de ce/bd'),
('-ab -a:bc','ab/d 2ac/e be de ab/cd 2bd/ce ce/bd'),
('-a:cd -b:cd','bd bc/e ce/d ae ac/bd ab:d/c ad/be ab/de'),
]


def parse(t,p):
    sign=1
    if t.startswith('-'):sign=-1;t=t[1:]
    if t.startswith('2'):sign*=2;t=t[1:]
    ab,*rest=t.split('/');c=rest[0] if rest else ''
    a,b=ab.split(':') if ':' in ab else tuple(ab)
    mask=lambda x:sum(p[ord(a)-97] for a in x)
    return j.times(j.I(mask(a),mask(b),mask(c)),sign)


def known(si):
    rows=set(si);origins={}
    for i,(lhs,rhs) in enumerate(DFZ,1):
        for p in permutations((1,2,4,8,16)):
            row=j.plus(*(parse(t,p) for t in (lhs+' '+rhs).split()))
            rows.add(row);origins.setdefault(row,(i,p))
    return tuple(sorted(rows)),origins


def inputs(si):
    # M10-V planted controls: only coordinates, never original target names.
    data=json.loads((ROOT/'research/M10-V-witnesses.json').read_text())
    points=[('planted',tuple(Q(a,w['denominator']) for a in w['base'])) for w in data['witnesses']]
    points.append(('planted',(Q(1),)*31))
    seen={b for _,b in points};rng=Random(189);dups=unresolved=0
    mat=j.matrix(si,31);eq=j.matrix([j.H(31)],31)
    for _ in range(32):
        r=s.solve([rng.randrange(-3,4) for _ in range(31)],A_ub=-mat,b_ub=np.zeros(len(si)),
                  A_eq=eq,b_eq=[1],bounds=(None,None))
        if not r.success:unresolved+=1;continue
        b=tuple(s.rational(x) for x in r.x)
        if b[-1]!=1 or any(j.dot(q,b)<0 for q in si):unresolved+=1;continue
        if b in seen:dups+=1;continue
        points.append(('fresh_SI_objective',b));seen.add(b)
    return points,dups,unresolved


def run():
    si=tuple(sorted(set(j.shannon(5)+j.ingleton())))
    rows=j.shannon(7)
    eq=tuple(j.requirements(j.A,j.B,j.Z)+j.requirements(j.A,j.C,j.Y))
    points,dups,unresolved=inputs(si);results=[];cuts={};controls=[]
    for i,(kind,b) in enumerate(points):
        if b[-1]!=1 or any(j.dot(q,b)<0 for q in si):raise ValueError('inadmissible base')
        r=s.separate(rows,eq,127,b)
        if r['status']!='unresolved':s.verify(rows,eq,127,b,r)
        if kind=='planted':controls.append(r['status'])
        if r['status']=='separated':cuts.setdefault(tuple(tuple(x) for x in r['cut']),i)
        results.append({'id':i,'kind':kind,'base':[str(x) for x in b],**r})
    # Freeze all generation before consulting DFZ coefficients.
    kr,origins=known(si);comparison=[]
    for cut,i in cuts.items():
        cert=s.implication(cut,kr,31)
        comparison.append({'cut':cut,'witness':i,'known_implication':True if cert is not None else None,
                           'comparison_status':'implied' if cert is not None else 'unresolved',
                           'known_certificate':cert,'exact_DFZ_instance':cut in origins,'dfz_origin':origins.get(cut)})
    if controls!=['separated','separated','extended']:raise AssertionError('planted controls failed')
    bad=copy.deepcopy(results[0]);bad['certificate'][0][1]=str(Q(bad['certificate'][0][1])+1)
    try:s.verify(rows,eq,127,points[0][1],bad)
    except ValueError:pass
    else:raise AssertionError('corruption not rejected')
    incomplete=bool(unresolved or any(x['status']=='unresolved' for x in results)
                    or any(c['comparison_status']=='unresolved' for c in comparison))
    return {'status':'unresolved' if incomplete else 'development_calibration','known_rows':len(kr),'dfz_rows':len(origins),
            'random_objectives':32,'random_duplicates':dups,'random_unresolved':unresolved,
            'fresh_counts':dict(Counter(x['status'] for x in results if x['kind']=='fresh_SI_objective')),
            'planted_controls':controls,'distinct_cuts':len(cuts),
            'known_implications':sum(c['known_implication'] is True for c in comparison),
            'exact_DFZ_instances':sum(c['exact_DFZ_instance'] for c in comparison),
            'corruption_rejected':True,'results':results,'comparison':comparison}


def main():
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);a=p.parse_args()
    r=run();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps({k:v for k,v in r.items() if k not in ('results','comparison')},indent=2))
    print(json.dumps(r['comparison'],indent=2))
    if r['status']!='development_calibration':raise SystemExit(1)


if __name__=='__main__':main()
