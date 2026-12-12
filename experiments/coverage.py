"""M07: discover weighted coverage laws by finite atom refinement and gap factorization."""
import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
from random import Random
import re
import shutil
import subprocess
from hashlib import sha256
from aletheia.lean_bridge import audit_output, VERSION

ROWS = tuple(product((0, 1), repeat=3))
FULL = (1 << len(ROWS)) - 1
SOURCE = (0, 1, 2, 4, 6, 7)


def bit(mask, row):
    return (mask >> row) & 1


def subset(a, b):
    return not (a & ~b)


def monotone(mask):
    return all(not bit(mask, i) or bit(mask, j) for i, x in enumerate(ROWS)
               for j, y in enumerate(ROWS) if all(a <= b for a, b in zip(x, y)))


def positive_dnf(mask):
    """Canonical minimal positive clauses for a monotone function."""
    if not monotone(mask):
        raise ValueError('not monotone')
    return tuple(tuple(1 if v else -1 for v in row) for i, row in enumerate(ROWS)
                 if bit(mask, i) and not any(bit(mask, j) and j != i and
                     all(a <= b for a, b in zip(other, row)) for j, other in enumerate(ROWS)))


def cube_mask(cube):
    return sum(1 << i for i, row in enumerate(ROWS)
               if all(c == -1 or c == x for c, x in zip(cube, row)))


def dnf_mask(dnf):
    m = 0
    for c in dnf:
        m |= cube_mask(c)
    return m


def literals(dnf):
    return sum(c != -1 for cube in dnf for c in cube)


@lru_cache(None)
def minimum_dnf(mask):
    """Exact cover over all Boolean cubes, with literal/size/lexicographic objective."""
    if not 0 <= mask <= FULL:
        raise ValueError('invalid mask')
    cubes = tuple((c, cube_mask(c)) for c in product((-1, 0, 1), repeat=3)
                  if subset(cube_mask(c), mask))

    @lru_cache(None)
    def cover(remaining):
        if not remaining:
            return ()
        first = remaining & -remaining
        options = [tuple(sorted((c, *cover(remaining & ~m)))) for c, m in cubes if m & first]
        return min(options, key=lambda cs: (literals(cs), len(cs), cs))

    result = cover(mask)
    if dnf_mask(result) != mask:
        raise AssertionError('DNF mismatch')
    return result


def matched(left, right):
    """Whether L >= R follows from pairing events with inclusions."""
    a, b = left
    c, d = right
    return (subset(c, a) and subset(d, b)) or (subset(d, a) and subset(c, b))


def candidates():
    terms = tuple(m for m in range(1, FULL) if monotone(m))
    pairs = tuple(combinations_with_replacement(terms, 2))
    laws = []
    for l, r in combinations(pairs, 2):
        if not matched(l, r) and not matched(r, l):
            laws.extend(((l, r), (r, l)))
    return terms, tuple(sorted(laws))


def gap(law, i):
    l, r = law
    return sum(bit(m, i) for m in l) - sum(bit(m, i) for m in r)


def filter_laws(laws, rows):
    survivors, work = [], 0
    for law in laws:
        for i in rows:
            work += 1
            if gap(law, i) < 0:
                break
        else:
            survivors.append(law)
    return tuple(survivors), work


def refine(laws):
    known = list(SOURCE)
    survivors, initial_work = filter_laws(laws, known)
    source = survivors
    witnesses, trace, work = [], [], initial_work
    while True:
        failed = None
        inspected = 0
        for law in survivors:
            for i in range(8):
                inspected += 1
                if gap(law, i) < 0:
                    failed = (law, i)
                    break
            if failed:
                break
        work += inspected
        if failed is None:
            trace.append({'survivors': len(survivors), 'validation_inspections': inspected})
            break
        law, i = failed
        if i in known:
            raise AssertionError('counterexample not new')
        before = len(survivors)
        known.append(i)
        survivors, w = filter_laws(survivors, (i,))
        work += w
        witnesses.append({'law': law, 'row': i, 'membership': ROWS[i], 'gap': gap(law, i)})
        trace.append({'before': before, 'after': len(survivors), 'row': i,
                      'validation_inspections': inspected, 'filter_inspections': w})
    return source, survivors, witnesses, trace, work, initial_work


def gap_masks(law):
    ds = tuple(gap(law, i) for i in range(8))
    if min(ds) < 0:
        raise ValueError('negative gap')
    return tuple(sum(1 << i for i, d in enumerate(ds) if d >= k) for k in (1, 2))


def mass(mask, weights):
    return sum(w * bit(mask, i) for i, w in enumerate(weights))


def cost(dnf):
    return 1 + len(dnf) + literals(dnf)


def run():
    terms, laws = candidates()
    exact, direct_work = filter_laws(laws, range(8))
    source, refined, witnesses, trace, work, source_work = refine(laws)
    if exact != refined:
        raise AssertionError('refinement disagrees with exact oracle')
    groups = defaultdict(list)
    rng = Random(71)
    weights = [tuple(rng.randrange(101) for _ in ROWS) for _ in range(32)]
    checks = 0
    for law in exact:
        masks = gap_masks(law)
        groups[masks].append(law)
        if any(gap(law, i) != sum(bit(m, i) for m in masks) for i in range(8)):
            raise AssertionError('pointwise mismatch')
        for w in weights:
            if sum(mass(m, w) for m in law[0]) != sum(mass(m, w) for m in law[1]) + sum(mass(m, w) for m in masks):
                raise AssertionError('weighted mismatch')
            checks += 1
    predicates = sorted({m for masks in groups for m in masks})
    classes = [{'masks': masks, 'count': len(group), 'representative': group[0], 'laws': group}
               for masks, group in sorted(groups.items())]
    per_law_cost = sum(sum(cost(minimum_dnf(m)) for m in gap_masks(law)) for law in exact)
    library_cost = sum(cost(minimum_dnf(m)) for m in predicates) + 2 * len(exact)
    return {'status': 'finite_tested', 'terms': [{'mask': m, 'dnf': positive_dnf(m)} for m in terms],
            'candidate_count': len(laws), 'source_survivors': len(source), 'exact_survivors': len(exact),
            'false_source_accepts': len(source)-len(exact), 'row_inspections': {'source': source_work, 'direct': direct_work, 'cegis': work},
            'counterexamples': witnesses, 'refinement': trace, 'classes': classes,
            'predicate_library': [{'mask': m, 'dnf': minimum_dnf(m)} for m in predicates],
            'storage_proxy': {'per_law': per_law_cost, 'shared_with_references': library_cost},
            'weights': weights, 'weighted_checks': checks, 'certificate_representatives': len(classes[:32])}


def render_dnf(dnf):
    clauses = []
    for cube in dnf:
        parts = [x if c == 1 else '(!' + x + ')' for x, c in zip('abc', cube) if c != -1]
        clauses.append('(' + ' && '.join(parts) + ')' if parts else 'true')
    return '(' + ' || '.join(clauses) + ')' if clauses else 'false'


PRELUDE = '''import Lean
set_option autoImplicit false
set_option linter.unusedVariables false
abbrev CPred := Bool → Bool → Bool → Bool
abbrev CRow := Bool × Bool × Bool × Nat

def cbit (b : Bool) : Nat := if b then 1 else 0

def atom (f : CPred) (r : CRow) : Nat := r.2.2.2 * cbit (f r.1 r.2.1 r.2.2.1)

def mass (f : CPred) : List CRow → Nat
  | [] => 0
  | r :: rs => atom f r + mass f rs

theorem m07_aggregate (f g h k p q : CPred)
    (localEq : ∀ a b c : Bool,
      cbit (f a b c) + cbit (g a b c) =
      cbit (h a b c) + cbit (k a b c) + cbit (p a b c) + cbit (q a b c))
    (rows : List CRow) :
    mass f rows + mass g rows = mass h rows + mass k rows + mass p rows + mass q rows := by
  have shuffle : ∀ a b c d : Nat, (a + b) + (c + d) = (a + c) + (b + d) := by
    intro a b c d
    calc
      (a + b) + (c + d) = a + (b + (c + d)) := Nat.add_assoc a b (c + d)
      _ = a + ((b + c) + d) := congrArg (fun x => a + x) (Nat.add_assoc b c d).symm
      _ = a + ((c + b) + d) := congrArg (fun x => a + (x + d)) (Nat.add_comm b c)
      _ = a + (c + (b + d)) := congrArg (fun x => a + x) (Nat.add_assoc c b d)
      _ = (a + c) + (b + d) := (Nat.add_assoc a c (b + d)).symm
  have group4 : ∀ a b c d e f g h : Nat,
      (a + b) + (c + d) + (e + f) + (g + h) = (a + c + e + g) + (b + d + f + h) := by
    intro a b c d e f g h
    calc
      _ = ((a + c) + (b + d)) + (e + f) + (g + h) :=
        congrArg (fun n => n + (e + f) + (g + h)) (shuffle a b c d)
      _ = (((a + c) + e) + ((b + d) + f)) + (g + h) :=
        congrArg (fun n => n + (g + h)) (shuffle (a + c) (b + d) e f)
      _ = _ := shuffle ((a + c) + e) ((b + d) + f) g h
  induction rows with
  | nil => rfl
  | cons r rs ih =>
    have hr : atom f r + atom g r = atom h r + atom k r + atom p r + atom q r := by
      have hrow := congrArg (fun n : Nat => r.2.2.2 * n) (localEq r.1 r.2.1 r.2.2.1)
      -- Expand only the four distributivity instances, with no automation on propositions.
      let w := r.2.2.2
      let x := cbit (f r.1 r.2.1 r.2.2.1)
      let y := cbit (g r.1 r.2.1 r.2.2.1)
      let u := cbit (h r.1 r.2.1 r.2.2.1)
      let v := cbit (k r.1 r.2.1 r.2.2.1)
      let s := cbit (p r.1 r.2.1 r.2.2.1)
      let t := cbit (q r.1 r.2.1 r.2.2.1)
      change w*x + w*y = w*u + w*v + w*s + w*t
      calc
        _ = w * (x + y) := (Nat.mul_add w x y).symm
        _ = w * (u + v + s + t) := hrow
        _ = w * (u + v + s) + w*t := Nat.mul_add w (u + v + s) t
        _ = w * (u + v) + w*s + w*t :=
          congrArg (fun n => n + w*t) (Nat.mul_add w (u + v) s)
        _ = _ := congrArg (fun n => n + w*s + w*t) (Nat.mul_add w u v)
    calc
      mass f (r :: rs) + mass g (r :: rs) =
          (atom f r + atom g r) + (mass f rs + mass g rs) :=
        shuffle (atom f r) (mass f rs) (atom g r) (mass g rs)
      _ = (atom h r + atom k r + atom p r + atom q r) +
          (mass h rs + mass k rs + mass p rs + mass q rs) :=
        (congrArg (fun n => n + (mass f rs + mass g rs)) hr).trans
          (congrArg (fun n => (atom h r + atom k r + atom p r + atom q r) + n) ih)
      _ = mass h (r :: rs) + mass k (r :: rs) + mass p (r :: rs) + mass q (r :: rs) :=
        (group4 (atom h r) (mass h rs) (atom k r) (mass k rs)
          (atom p r) (mass p rs) (atom q r) (mass q rs)).symm
#print axioms m07_aggregate

theorem m07_zero_gap (l r p q : Nat) (heq : l = r + p + q) :
    l = r ↔ p = 0 ∧ q = 0 := by
  constructor
  · intro h
    have hsum : r + (p + q) = r + 0 :=
      (Nat.add_assoc r p q).symm.trans (heq.symm.trans h)
    have cancel : ∀ n x y : Nat, x + n = y + n → x = y := by
      intro n
      induction n with
      | zero => intro x y hxy; exact hxy
      | succ n ih =>
        intro x y hxy
        exact ih x y (Nat.succ.inj hxy)
    have hr : (p + q) + r = 0 + r :=
      (Nat.add_comm (p + q) r).trans (hsum.trans (Nat.add_comm r 0))
    have hz : p + q = 0 := cancel r (p + q) 0 hr
    have sumZero : ∀ u v : Nat, u + v = 0 → u = 0 ∧ v = 0 := by
      intro u v hv
      cases v with
      | zero => exact ⟨hv, rfl⟩
      | succ v =>
        have hb : true = false :=
          congrArg (fun n : Nat => match n with | 0 => false | _ + 1 => true) hv
        cases hb
    exact sumZero p q hz
  · intro h
    exact heq.trans (congrArg (fun n => r + n + q) h.1 |>.trans
      (congrArg (fun n => r + 0 + n) h.2))
#print axioms m07_zero_gap
'''


def lean_law(name, law, masks):
    if not re.fullmatch(r'm07_[a-z0-9_]+', name):
        raise ValueError('bad name')
    fs = [render_dnf(positive_dnf(m)) for pair in law for m in pair]
    fs.extend(render_dnf(minimum_dnf(m)) for m in masks)
    # Fresh definitions have canonical names and only generated Boolean syntax.
    defs = [f'def {name}_{i} : CPred := fun a b c => {f}' for i, f in enumerate(fs)]
    ns = [f'{name}_{i}' for i in range(6)]
    return '\n'.join(defs) + '\n' + f'''theorem {name} (rows : List CRow) :
    mass {ns[0]} rows + mass {ns[1]} rows = mass {ns[2]} rows + mass {ns[3]} rows + mass {ns[4]} rows + mass {ns[5]} rows := by
  apply m07_aggregate
  intro a b c
  cases a <;> cases b <;> cases c <;> decide
#print axioms {name}
'''


def export(report, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    names = ['m07_aggregate', 'm07_zero_gap']
    blocks = [PRELUDE]
    for i, group in enumerate(report['classes'][:32]):
        name = f'm07_law_{i:03}'
        blocks.append(lean_law(name, group['representative'], group['masks']))
        names.append(name)
    source = '\n'.join(blocks)
    (out / 'Coverage.lean').write_text(source)
    # The false training-only law cannot have a zero gap on every membership row.
    bad = report['counterexamples'][0]['law']
    negative = PRELUDE + '\n' + lean_law('m07_negative', bad, (0, 0))
    (out / 'Negative.lean').write_text(negative)
    manifest = {'toolchain': VERSION, 'theorems': names,
                'source_sha256': sha256(source.encode()).hexdigest(),
                'negative_sha256': sha256(negative.encode()).hexdigest(),
                'certified_class_candidates': len(names)-2, 'total_classes': len(report['classes'])}
    (out / 'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    return manifest


def certify(out, manifest, lean):
    out = Path(out).resolve()
    exe = shutil.which(lean)
    result = {'status': 'lean_not_verified', 'manifest': manifest}
    try:
        if not exe:
            raise ValueError('Lean executable not found')
        exe = str(Path(exe).absolute())
        def invoke(arg):
            p = subprocess.run([exe, arg], cwd=out, capture_output=True, text=True, timeout=180)
            return p.returncode, p.stdout+p.stderr
        rc, version = invoke('--version')
        result['lean_version'] = version.strip()
        if rc or not re.search(r'\bversion '+re.escape(VERSION)+r'\b', version):
            raise ValueError('wrong Lean version')
        for file, key in [('Coverage.lean', 'source_sha256'), ('Negative.lean', 'negative_sha256')]:
            if sha256((out/file).read_bytes()).hexdigest() != manifest[key]:
                raise ValueError('source changed')
        rc, log = invoke('Coverage.lean')
        (out/'Coverage.log').write_text(log)
        positive = audit_output(rc, log, manifest['theorems'])
        rc, log = invoke('Negative.lean')
        (out/'Negative.log').write_text(log)
        errors = [line for line in log.splitlines() if 'error:' in line]
        negative = (rc != 0 and bool(errors) and all("tactic 'decide'" in line for line in errors)
                    and 'm07_negative' in log)
        result['checks'] = {'positive': positive, 'negative': negative}
        if positive and negative:
            result['status'] = 'lean_verified'
        else:
            result['blocker'] = 'Lean compiler or audit failed'
    except (ValueError, OSError, subprocess.TimeoutExpired) as e:
        result['blocker'] = str(e)
    (out/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument('out', type=Path)
    p.add_argument('--lean', default='lean')
    p.add_argument('--export-only', action='store_true')
    args = p.parse_args()
    r = run()
    m = export(r, args.out)
    (args.out/'report.json').write_text(json.dumps(r, indent=2)+'\n')
    print(json.dumps({k:v for k,v in r.items() if k not in ('terms','classes','predicate_library','weights')},indent=2))
    print('gap classes:', len(r['classes']), 'unique predicates:', len(r['predicate_library']))
    if not args.export_only:
        v = certify(args.out, m, args.lean)
        print(json.dumps(v, indent=2))
        if v['status'] != 'lean_verified':
            raise SystemExit(1)


if __name__ == '__main__':
    main()
