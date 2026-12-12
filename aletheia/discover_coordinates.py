"""Public structured-corpus interface for the M09 discovery mechanism."""
import argparse
import json
from pathlib import Path
import re
import sympy as sp
from .coordinates import discover, verify_dictionary, public

MAX_OBSERVABLES=12
MAX_VARIABLES=6
MAX_TERMS=100
MAX_EXPONENT=8


def parse_corpus(data):
    # Inputs are coefficient/exponent lists, never executable expression strings.
    variables=data['variables']
    entries=data['observables']
    if not isinstance(variables,list) or not 1<=len(variables)<=MAX_VARIABLES:
        raise ValueError('unsupported primitive-variable count')
    if len(set(variables))!=len(variables) or any(not isinstance(x,str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',x) for x in variables):
        raise ValueError('invalid primitive names')
    if not isinstance(entries,list) or not 1<=len(entries)<=MAX_OBSERVABLES:
        raise ValueError('unsupported observable count')
    xs=tuple(sp.Symbol(x) for x in variables)
    obs=[]; labels=[]
    for e in entries:
        name=e['id'];terms=e['terms']
        if not isinstance(name,str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',name) or name in labels:
            raise ValueError('invalid observable identifier')
        if not isinstance(terms,list) or len(terms)>MAX_TERMS:
            raise ValueError('unsupported polynomial size')
        d={}
        for term in terms:
            exps=term['powers'];coef=term['coefficient']
            if not isinstance(exps,list) or len(exps)!=len(xs) or any(type(k) is not int or not 0<=k<=MAX_EXPONENT for k in exps):
                raise ValueError('invalid exponent')
            if not isinstance(coef,str) or len(coef)>80 or not re.fullmatch(r'-?[0-9]+(?:/[1-9][0-9]*)?',coef):
                raise ValueError('invalid rational coefficient')
            k=tuple(exps)
            if k in d:
                raise ValueError('duplicate monomial')
            d[k]=sp.Rational(coef)
        obs.append(sp.Poly.from_dict(d,xs,domain=sp.QQ));labels.append(name)
    return tuple(obs),labels


def discover_corpus(data,degree=3):
    if type(degree) is not int or not 1<=degree<=3:
        raise ValueError('unsupported feature degree')
    obs,labels=parse_corpus(data)
    result,stats=discover(obs,degree)
    if result is None:
        return {'status':'abstained','reason':'no witnessed complete dictionary within search limits',
                'search':stats,'scope':'not a proof that no coordinate structure exists'}
    verify_dictionary(obs,result)
    return {'status':'exact_symbolic_reconstruction','observables':labels,
            'primitive_variables':list(data['variables']),
            'coordinate_ids':[labels[i] for i in result['basis']],
            'coordinate_maps':[str(obs[i].as_expr()) for i in result['basis']],
            'representation':public(result),'search':stats,
            'scope':'rational polynomial identities; positive Jacobian witness; not Lean-certified'}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('corpus',type=Path);p.add_argument('--degree',type=int,default=3)
    a=p.parse_args()
    print(json.dumps(discover_corpus(json.loads(a.corpus.read_text()),a.degree),indent=2))


if __name__=='__main__':main()
