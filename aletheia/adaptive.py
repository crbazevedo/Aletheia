"""M08: conditional marginal coverage, exact integer cross-product audits."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
from random import Random
import json


class Audit:
    def __init__(self):
        self.counts = defaultdict(Counter)
        self.examples = {}
        self.candidates = Counter({(a,b):0 for a,b in product((-1,0,1), repeat=2)})

    def partition(self, mode, ws, residual, overlap, before, after, signals, context):
        w = sum(ws)
        if not w:
            return None
        groups = defaultdict(list)
        for i,(weight,signal) in enumerate(zip(ws,signals)):
            if weight:
                groups[signal].append(i)
        r = sum(a*b for a,b in zip(ws,before))
        if r != sum(a*b for a,b in zip(ws,residual)):
            raise AssertionError('residual mismatch')
        l = sum(a*b for a,b in zip(ws,overlap))
        c = self.counts[mode]
        c['partitions'] += 1
        total_d = total_pos = total_info_pos = total_abs = 0
        mean_independent = True
        for signal, ids in sorted(groups.items()):
            q = sum(ws[i] for i in ids)
            a = sum(ws[i]*residual[i] for i in ids)
            j = sum(ws[i]*overlap[i] for i in ids)
            p = sum(ws[i]*after[i] for i in ids)
            d, info, loss = w*p-r*q, w*a-r*q, w*j
            if d != info-loss or not 0 <= j <= a or p != a-j:
                raise AssertionError('decomposition mismatch')
            if mode == 'binary_action':
                for x,y in self.candidates:
                    self.candidates[x,y] += d != x*info+y*loss
            mean_independent = mean_independent and info == 0
            if mode == 'binary_action' and signal == 0:
                # M00: change after failure = negative covariance / P(failure).
                success_mass = sum(ws[i] for i in groups.get(1, []))
                joint_mass = sum(ws[i]*residual[i] for i in groups.get(1, []))
                if d != r*success_mass-w*joint_mass:
                    raise AssertionError('M00 covariance mismatch')
                c['m00_failure_checks'] += 1
            c['branches'] += 1
            c['increase' if d>0 else 'decrease' if d<0 else 'tie'] += 1
            c['static_false_nonincrease'] += d>0
            c['information_only_sign_errors'] += (d>0)-(d<0) != (info>0)-(info<0)
            c['information_only_false_increase'] += info>0 and d<=0
            c['loss_only_sign_errors'] += (d>0)-(d<0) != -(loss>0)
            c['nonpositive_information_cases'] += info<=0
            c['nonpositive_information_violations'] += info<=0 and d>0
            c['zero_overlap_cases'] += loss==0
            c['zero_overlap_increases'] += loss==0 and d>0
            c['zero_information_cases'] += info==0
            c['zero_information_increases'] += info==0 and d>0
            c['threshold_errors'] += (d<=0) != (loss>=max(info,0))
            c['positive_information_cases'] += info>0
            c['positive_information_consumed'] += info>0 and d<=0
            total_d += d
            total_pos += max(d,0)
            total_info_pos += max(info,0)
            total_abs += abs(d)
            for label,test in [('increase',d>0),('positive_information_consumed',info>0 and d<=0),('zero_overlap_increase',loss==0 and d>0)]:
                key = mode+':'+label
                if test and key not in self.examples:
                    self.examples[key] = {'context':context,'weights':ws,'residual':residual,'overlap':overlap,
                        'signals':signals,'observed':signal,'prior':str(Fraction(r,w)), 'posterior':str(Fraction(p,q)),
                        'information':str(Fraction(info,w*q)), 'consumption':str(Fraction(loss,w*q)),
                        'change':str(Fraction(d,w*q))}
        if total_d != -w*l or total_pos>total_info_pos or 2*total_pos != total_abs-w*l:
            raise AssertionError('tower or positive-part identity mismatch')
        c['mean_independent_partitions'] += mean_independent
        c['mean_independent_violations'] += mean_independent and total_pos>0
        c['expected_decrease_checks'] += 1
        c['partitions_with_increase'] += total_pos>0
        c['expected_strict_decrease'] += l>0
        c['positive_part_checks'] += 1
        return total_pos, total_info_pos, w

    def report(self):
        return {'counts':dict(self.counts),'examples':self.examples,
                'candidate_signed_sums':[{'information':a,'consumption':b,'errors':n}
                    for (a,b),n in sorted(self.candidates.items())]}


def case(audit, prefix, ws, masks, weights, selected, b, c, history, feedbacks, context):
    ids = [i for i in range(len(ws)) if selected is None or masks[i][selected]==history]
    ws = [ws[i] for i in ids]
    if not sum(ws):
        return
    states = [masks[i] for i in ids]
    def mass(mask):
        return sum(weight for k,weight in enumerate(weights) if mask & (1<<k))
    old = [0 if selected is None else row[selected] for row in states]
    residual = [mass(row[b]&~u) for row,u in zip(states,old)]
    overlap = [mass(row[b]&row[c]&~u) for row,u in zip(states,old)]
    before = [mass(u|row[b])-mass(u) for row,u in zip(states,old)]
    after = [mass(u|row[c]|row[b])-mass(u|row[c]) for row,u in zip(states,old)]
    info_result, action_result = {}, {}
    for label,fn in feedbacks:
        signals = [fn(row[c]) for row in states]
        action_result[label] = audit.partition(prefix+label+'_action',ws,residual,overlap,before,after,signals,context)
        info_result[label] = audit.partition(prefix+label+'_information',ws,residual,[0]*len(ws),before,before,signals,context)
    if 'full' in action_result and 'parity' in action_result:
        for label,rs in [('action',action_result),('information',info_result)]:
            f,p = rs['full'],rs['parity']
            if f[2]!=p[2] or f[0]<p[0]:
                raise AssertionError('refinement positive part')
            count = audit.counts['posthoc_refinement_'+label]
            count['comparisons'] += 1
            count['strict_increase'] += f[0]>p[0]


def binary(audit):
    masks = list(product((0,1),repeat=3))
    for ws in product(range(3),repeat=8):
        if not sum(ws):
            continue
        for b,c,s in permutations(range(3)):
            for selected,h in [(None,None),(s,0),(s,1)]:
                case(audit,'',ws,masks,[1],selected,b,c,h,[('binary',int)],
                     {'b':b,'c':c,'selected':selected,'history':h,'joint_weights':ws})


def multi(audit):
    rng=Random(83)
    for table in range(256):
        weights=[rng.randint(1,5) for _ in range(4)]
        ws=[rng.randrange(10) for _ in range(8)]
        if not sum(ws):ws[0]=1
        masks=[[rng.randrange(16) for _ in range(4)] for _ in ws]
        for s,b,c in permutations(range(4),3):
            for h in sorted({row[s] for row in masks}):
                case(audit,'',ws,masks,weights,s,b,c,h,[('full',int),('parity',lambda x:x.bit_count()%2)],
                     {'table':table,'b':b,'c':c,'selected':s,'history':h,'target_weights':weights,'masks':masks,'joint_weights':ws})


def run():
    a=Audit();binary(a)
    selected=[k for k,n in a.candidates.items() if n==0]
    if selected != [(1,-1)]:raise AssertionError('unexpected discovered coefficients')
    multi(a)
    return {'status':'finite_tested','selected_coefficients':selected,'binary_distributions':3**8-1,
            'multi_tables':256,**a.report()}


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
