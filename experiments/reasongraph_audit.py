"""One-off compatibility audit of the pinned ReasonGraph implementation.

Run with a separate checkout of crbazevedo/reasongraph at the audited commit.
Not a runtime dependency of Aletheia. The expected observations record why its
argumentation and decision semantics must not be used as proof authority.
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path

COMMIT = "02eb564ff1df168ea626a8136b53646c8fc66141"


def run(checkout):
    checkout=Path(checkout).resolve()
    def git(*args):
        return subprocess.check_output(['git','-C',str(checkout),*args],text=True).strip()
    if git('rev-parse','HEAD')!=COMMIT or git('status','--porcelain'):
        raise ValueError('audit requires clean pinned checkout')
    sys.path.insert(0,str(checkout))
    from reasongraph import ReasonGraph, new_graph, make_node, make_edge, A
    import reasongraph
    if not Path(reasongraph.__file__).resolve().is_relative_to(checkout):
        raise ValueError('unexpected ReasonGraph import')
    def node(i,status='open',kind='target',**kw):
        return make_node(i,kind,i,status,**kw)
    def graph(nodes,edges=()):
        g=new_graph('isolated Aletheia compatibility audit')
        g['nodes']=list(nodes);g['edges']=list(edges)
        return ReasonGraph(g)

    # An unsupported conjectural attacker is accepted in the grounded labelling.
    # Its victim then appears in both the effective refuted and ready sets.
    rg=graph([node('attacker','conjectural',kind='hypothesis'),
              node('target')],[make_edge('attacker','target','refutes')])
    d=rg.deduction()
    attack={'attacker_label':rg.grounded_extension()['attacker'],
            'target_label':rg.grounded_extension()['target'],
            'target_effectively_refuted':'target' in d['refuted'],
            'target_ready':'target' in d['ready']}
    assert attack=={'attacker_label':'in','target_label':'out',
                    'target_effectively_refuted':True,'target_ready':True},attack

    # High utility does not make a blocked proof obligation feasible.
    hi=A(payoff=1,effort=0,tract=1,ready=1,fit=1,info=1,risk=0)
    lo=A(payoff=0,effort=1,tract=0,ready=0,fit=0,info=0,risk=1)
    rg=graph([node('failure','refuted',frontier=False),
              node('blocked',attrs=hi),node('ready',attrs=lo)],
             [make_edge('failure','blocked','enables')])
    d=rg.deduction(); ranked=rg.decision(d)
    decision={'blocked':'blocked' in d['blocked'],'ready':'ready' in d['ready'],
              'top':ranked[0][1],'ranking':[[r[1],r[0]] for r in ranked]}
    assert decision['blocked'] and decision['ready'] and decision['top']=='blocked',decision

    # Repetition of the same pointer increases reported confidence.
    rg=graph([])
    single=rg.opinion({'evidence':['same-proof']})
    repeated=rg.opinion({'evidence':['same-proof']*100})
    duplicate={'one_pointer':single['confidence'],'repeated_pointer':repeated['confidence']}
    assert repeated['confidence']>single['confidence'],duplicate

    # Proposer-supplied status crosses the intended firewall.
    rg=graph([node('origin','refuted',frontier=False)])
    added,rejected=rg.ingest_abduced([{'id':'unverified','kind':'hypothesis','title':'Unverified',
                                    'statement':'unproved assertion','abduced_from':'origin',
                                    'status':'proven'}])
    promotion={'added':added,'rejected':len(rejected),'stored_status':rg.N['unverified']['status'],
               'evidence_count':len(rg.N['unverified']['evidence']),
               'counts_as_proven':'unverified' in rg.deduction()['proven']}
    assert promotion['stored_status']=='proven' and promotion['evidence_count']==0 and promotion['counts_as_proven'],promotion

    # Two incoming prerequisites are conjunctive, not alternative proof paths.
    rg=graph([node('valid_route','proven',frontier=False),
              node('failed_route','refuted',frontier=False),node('theorem')],
              [make_edge('valid_route','theorem','enables'),make_edge('failed_route','theorem','enables')])
    d=rg.deduction()
    alternatives={'valid_route_proven':'valid_route' in d['proven'],
                  'theorem_blocked':'theorem' in d['blocked']}
    assert all(alternatives.values()),alternatives
    return {'commit':COMMIT,'source_blobs':{p:git('hash-object',p) for p in
              ('reasongraph/engine.py','reasongraph/schema.py')},
            'observations':{'unsupported_attack':attack,'blocked_ranking':decision,
              'duplicate_evidence':duplicate,'proposal_status':promotion,'alternative_proofs':alternatives},
            'decision':'reject runtime integration; reuse only scoped dependency and negative-evidence principles'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkout',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    report=run(args.checkout)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
