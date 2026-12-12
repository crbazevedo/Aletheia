"""Compile fixed-grammar equational certificates in an independent Lean kernel."""
import argparse
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

VERSION = '4.19.0'
V = lambda s: ('?', s)
X,Y,W = map(V, 'xyw')
ONE,ZERO = ('one',),('zero',)
M = lambda a,b: ('mul',a,b)
A = lambda a,b: ('add',a,b)
MONOID = {'assoc_m':(M(M(X,Y),W),M(X,M(Y,W))),
          'left_m':(M(ONE,X),X),'right_m':(M(X,ONE),X)}
SEMIRING = {**MONOID,'assoc_a':(A(A(X,Y),W),A(X,A(Y,W))),
            'left_a':(A(ZERO,X),X),'right_a':(A(X,ZERO),X),
            'zero_l':(M(ZERO,X),ZERO),'zero_r':(M(X,ZERO),ZERO),
            'dist_l':(M(A(X,Y),W),A(M(X,W),M(Y,W))),
            'dist_r':(M(X,A(Y,W)),A(M(X,Y),M(X,W)))}
THEORIES={'monoid':MONOID,'semiring':SEMIRING}
OPS={'one':0,'zero':0,'mul':2,'add':2}


def digest(x):
    return sha256(json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def parse(t, theory):
    if not isinstance(t,(list,tuple)) or not t or not isinstance(t[0],str):
        raise ValueError('invalid term')
    op=t[0]
    if op in ('v','?'):
        if len(t)!=2 or not isinstance(t[1],str) or not t[1]: raise ValueError('invalid variable')
        return tuple(t)
    allowed={'mul','one'} if theory=='monoid' else set(OPS)
    if op not in allowed or len(t)!=OPS[op]+1: raise ValueError('invalid operation/arity')
    return (op,*(parse(a,theory) for a in t[1:]))


def symbols(t,kind=None):
    if t[0] in ('v','?'): return {t} if kind is None or t[0]==kind else set()
    return set().union(*(symbols(a,kind) for a in t[1:]))


def operators(t):
    if t[0] in ('v','?'): return set()
    return {t[0]} | set().union(*(operators(a) for a in t[1:]))


def inst(t,env):
    if t[0]=='?': return env[t[1]]
    return (t[0],*(inst(a,env) for a in t[1:]))


def at(t,path):
    for i in path:
        if type(i) is not int or t[0] in ('v','?') or not 0<=i<len(t)-1: raise ValueError('invalid context path')
        t=t[i+1]
    return t


def replace(t,path,u):
    if not path:return u
    k=path[0]+1
    return t[:k]+(replace(t[k],path[1:],u),)+t[k+1:]


def render(t,names):
    if t in names:return names[t]
    if t[0] in ('v','?'): raise ValueError('unbound variable')
    if t[0] not in OPS: raise ValueError('unknown symbol')
    if OPS[t[0]]==0:return t[0]
    return '('+t[0]+' '+' '.join(render(a,names) for a in t[1:])+')'


def theorem(name,proof,theory,kind):
    if not re.fullmatch(r'm06_[a-z0-9_]+',name) or theory not in THEORIES or kind not in ('schema','held'):
        raise ValueError('invalid theorem metadata')
    axioms=THEORIES[theory]
    raw_states,raw_steps=proof
    states=tuple(parse(t,theory) for t in raw_states)
    if not states or len(states)!=len(raw_steps)+1: raise ValueError('bad proof length')
    allvars=set().union(*(symbols(t) for t in states)); ops=set().union(*(operators(t) for t in states))
    steps=[]; used=set()
    for src,dst,item in zip(states,states[1:],raw_steps):
        rule,path,bindings=item
        if rule not in axioms or not isinstance(path,(list,tuple)):raise ValueError('invalid rule/path')
        lhs,rhs=axioms[rule]; keys={t[1] for t in symbols(lhs,'?')}
        env={k:parse(t,theory) for k,t in bindings}
        if len(env)!=len(bindings) or set(env)!=keys: raise ValueError('invalid substitution')
        if at(src,path)!=inst(lhs,env) or replace(src,path,inst(rhs,env))!=dst: raise ValueError('invalid rewrite')
        for t in env.values():allvars|=symbols(t);ops|=operators(t)
        used.add(rule);ops|=operators(lhs)|operators(rhs)
        steps.append((rule,tuple(path),env))
    if kind=='schema' and (len(steps)<2 or states[0]==states[-1] or not {t for t in allvars if t[0]=='?'}<=symbols(states[0],'?')):
        raise ValueError('invalid executable schema')
    if kind=='held' and any(t[0]=='?' for t in allvars):raise ValueError('metavariable in held-out proof')
    names={v:'v'+str(i) for i,v in enumerate(sorted(allvars))}
    lines=[f'theorem {name} (Carrier : Type)']
    for op in sorted(ops):
        typ=' → '.join(['Carrier']*(OPS[op]+1));lines.append(f'    ({op} : {typ})')
    axargs={}
    for rule in sorted(used):
        lhs,rhs=axioms[rule]; vv=sorted(symbols(lhs,'?')); nn={v:'a'+str(i) for i,v in enumerate(vv)}
        axargs[rule]=[v[1] for v in vv]
        bind=' '.join(nn[v] for v in vv)
        lines.append(f'    (law_{rule} : ∀ {bind} : Carrier, {render(lhs,nn)} = {render(rhs,nn)})')
    if names:lines.append('    ('+' '.join(names.values())+' : Carrier)')
    lines.append(f'    : {render(states[0],names)} = {render(states[-1],names)} := by')
    if not steps:lines.append('  rfl')
    else:
        lines.append('  calc')
        for i,(rule,path,env) in enumerate(steps):
            src,dst=states[i:i+2]
            hole=('v','__internal_hole__')
            while hole in allvars:hole=('v',hole[1]+'_')
            ctx=render(replace(src,path,hole),{**names,hole:'hole'})
            proof_term='(law_'+rule+' '+' '.join(render(env[k],names) for k in axargs[rule])+')'
            if path:proof_term=f'congrArg (fun hole : Carrier => {ctx}) {proof_term}'
            lines.append(f'    {render(src,names) if i==0 else "_"} = {render(dst,names)} := {proof_term}')
    return '\n'.join(lines)+'\n#print axioms '+name+'\n'


STRUCTURAL = '''theorem m06_shared_witness (Carrier I J K : Type)
    (B : J → Type) (p : (j : J) → Carrier → B j)
    (joint : ∀ x y : Carrier, (∀ j : J, p j x = p j y) → x = y)
    (lhs rhs : I → K → Carrier) :
    (∃ i : I, ∀ k : K, lhs i k = rhs i k) ↔
    (∃ i : I, ∀ (j : J) (k : K), p j (lhs i k) = p j (rhs i k)) := by
  constructor
  · intro h
    cases h with
    | intro i hi => exact ⟨i, fun j k => congrArg (p j) (hi k)⟩
  · intro h
    cases h with
    | intro i hi => exact ⟨i, fun k => joint (lhs i k) (rhs i k) (fun j => hi j k)⟩
#print axioms m06_shared_witness

theorem m06_local_guards (Carrier I J : Type)
    (B : J → Type) (p : (j : J) → Carrier → B j)
    (joint : ∀ x y : Carrier, (∀ j : J, p j x = p j y) → x = y)
    (x y : Carrier) (G : J → I → Prop)
    (sufficient : ∀ (j : J) (i : I), G j i → p j x = p j y)
    (hasGuard : ∀ j : J, ∃ i : I, G j i) : x = y := by
  apply joint x y
  intro j
  cases (hasGuard j) with
  | intro i hi => exact sufficient j i hi
#print axioms m06_local_guards

theorem m06_mixed_witness : (∀ j : Bool, ∃ i : Bool, i = j) ∧
    ¬ (∃ i : Bool, ∀ j : Bool, i = j) := by
  constructor
  · intro j
    exact ⟨j, rfl⟩
  · intro h
    cases h with
    | intro i hi =>
      cases i with
      | false =>
        have hf : false = true := hi true
        cases hf
      | true =>
        have hf : true = false := hi false
        cases hf
#print axioms m06_mixed_witness

theorem m06_endpoint_counterexample : ¬ ((1 : Nat) * 1 = 0) := by decide
#print axioms m06_endpoint_counterexample
'''
STRUCTURAL_NAMES=['m06_shared_witness','m06_local_guards','m06_mixed_witness','m06_endpoint_counterexample']
CONTROLS={
 'Invalid.lean': 'theorem m06_invalid : (1 : Nat) = 0 := by rfl\n',
 'Custom.lean': 'axiom hidden_assumption : False\ntheorem m06_custom : False := hidden_assumption\n#print axioms m06_custom\n',
 'Sorry.lean': 'theorem m06_incomplete : False := by sorry\n#print axioms m06_incomplete\n'}


def export(report,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    blocks=['set_option autoImplicit false\n'];manifest=[];seen=set();counts={}
    for e in report['experiments']:
        theory=e['theory']
        if theory in seen or theory not in THEORIES:raise ValueError('unexpected theory')
        seen.add(theory);lib=e['libraries']['lgg']; held=e['held']
        if len(held)!=9 or len({r['id'] for r in held})!=9 or len(lib)!=e['library_stats']['lgg']['selected']:
            raise ValueError('incomplete M05 report')
        counts[theory]={'schemas':len(lib),'held':0}
        def add(name,p,kind,origin):
            blocks.append(theorem(name,p,theory,kind));manifest.append({'name':name,'theory':theory,'kind':kind,'origin':origin,'trace_sha256':digest(p)})
        for i,p in enumerate(lib):add(f'm06_{theory}_schema_{i:03}',p,'schema',i)
        for i,row in enumerate(held):
            p=row['methods']['lgg']['proof']; metrics=row['methods']['lgg']['metrics']
            if (p is not None)!=(metrics['reason']=='solved'):raise ValueError('inconsistent proof status')
            if p is None:continue
            if p[0][0]!=row['start'] or p[0][-1]!=row['goal']:raise ValueError('proof goal mismatch')
            add(f'm06_{theory}_held_{i:03}',p,'held',row['id']);counts[theory]['held']+=1
        if counts[theory]['held']!=e['summary']['lgg']['solved']:raise ValueError('inconsistent held count')
    if seen!=set(THEORIES):raise ValueError('missing theory')
    blocks.append(STRUCTURAL)
    manifest.extend({'name':name,'kind':'structural','origin':'M04/M05 written proof'} for name in STRUCTURAL_NAMES)
    source='\n'.join(blocks);(out/'Proofs.lean').write_text(source,encoding='utf-8')
    for k,v in CONTROLS.items():(out/k).write_text(v,encoding='utf-8')
    result={'toolchain':VERSION,'source_sha256':sha256(source.encode()).hexdigest(),'input_report_sha256':digest(report),
            'counts':counts,'theorems':manifest,'status':'exported_not_verified'}
    (out/'manifest.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def audit_output(code,log,expected):
    clean=Counter(re.findall(r"'([a-zA-Z0-9_]+)' does not depend on any axioms",log))
    return code==0 and clean==Counter(expected) and not re.search(r'\b(?:warning|error):|depends on axioms:|sorryAx',log)


def certify(out,manifest,lean='lean'):
    out=Path(out).resolve(); result={'status':'lean_not_verified','checks':{},'manifest':manifest}
    def persist():(out/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    exe=shutil.which(lean)
    if not exe:
        result['blocker']='Lean executable not found';persist();return result
    exe=str(Path(exe).absolute());env={k:v for k,v in os.environ.items() if k not in ('LEAN_PATH','LEAN_SRC_PATH')}
    def invoke(arg):
        p=subprocess.run([exe,arg],cwd=out,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=180)
        return p.returncode,p.stdout
    try:
        rc,version=invoke('--version');result['lean_version']=version.strip();result['lean_executable_sha256']=sha256(Path(exe).read_bytes()).hexdigest()
        if rc or not re.search(r'\bversion '+re.escape(VERSION)+r'\b',version):raise ValueError('wrong Lean version')
        if sha256((out/'Proofs.lean').read_bytes()).hexdigest()!=manifest['source_sha256']:raise ValueError('source changed')
        rc,log=invoke('Proofs.lean');(out/'Proofs.log').write_text(log)
        result['checks']['positive']=audit_output(rc,log,[t['name'] for t in manifest['theorems']])
        for file,name,dependency in [('Invalid.lean','m06_invalid',None),('Custom.lean','m06_custom','hidden_assumption'),('Sorry.lean','m06_incomplete','sorryAx')]:
            if (out/file).read_text()!=CONTROLS[file]:raise ValueError('negative control changed')
            rc,log=invoke(file);(out/file.replace('.lean','.log')).write_text(log)
            result['checks'][file]=((rc!=0 and 'error:' in log) if dependency is None else
                ("'"+name+"' depends on axioms:" in log and dependency in log and not audit_output(rc,log,[name])))
        if all(result['checks'].values()):result['status']='lean_verified'
        else:result['blocker']='compiler or axiom/negative-control audit failed'
    except (OSError,ValueError,subprocess.TimeoutExpired) as e:result['blocker']=str(e)
    persist();return result


def main():
    p=argparse.ArgumentParser();p.add_argument('report',type=Path);p.add_argument('out',type=Path);p.add_argument('--lean',default='lean');p.add_argument('--export-only',action='store_true');a=p.parse_args()
    m=export(json.loads(a.report.read_text()),a.out)
    r=m if a.export_only else certify(a.out,m,a.lean)
    print(json.dumps({'status':r['status'],'counts':m['counts'],'theorems':len(m['theorems']),'checks':r.get('checks',{}),'blocker':r.get('blocker')},indent=2))
    if not a.export_only and r['status']!='lean_verified':raise SystemExit(1)


if __name__=='__main__':main()
