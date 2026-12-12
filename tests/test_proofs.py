import copy
import unittest
from aletheia.proofs import (V,M,E,Z,Mul,Add,MONOID,SEMIRING,step,trace,check,
                            schema,derive,antiunify,substitute,match,search,
                            dag,check_dag,negative_control,run)


class ProofTests(unittest.TestCase):
    def test_joint_lgg_preserves_correlated_occurrences(self):
        a,b,c=map(V,'abc')
        source=[(Mul(a,a),a),(Mul(Mul(b,c),Mul(b,c)),Mul(b,c))]
        general,envs=antiunify(source)
        self.assertEqual(general,(Mul(M('g0'),M('g0')),M('g0')))
        self.assertEqual([tuple(substitute(t,e) for t in general) for e in envs],source)
        with self.assertRaises(ValueError): antiunify([source[0],source[1][:1]])

    def test_checker_rejects_corruption(self):
        a,b=V('a'),V('b')
        p=trace((Mul(E,a),a),(step('left_m',(),{'x':a}),))
        self.assertEqual(check(p,MONOID),a)
        for bad in [trace((Mul(E,a),b),p[1]),trace(p[0],(step('left_m',(),{'x':b}),)),
                    trace(p[0],(step('invented',(),{'x':a}),)),trace(p[0],(step('left_m',(1,),{'x':a}),))]:
            with self.assertRaises(ValueError): check(bad,MONOID)

    def test_contextual_lemma_expansion(self):
        x=M('t');a,b=V('a'),V('b')
        lemma=derive((Mul(Mul(E,x),E),Mul(x,E),x),(('left_m',(0,)),('right_m',())),MONOID)
        start=Mul(b,Mul(Mul(E,a),E));goal=Mul(b,a)
        p,m=search(start,goal,MONOID,[lemma],depth=1)
        self.assertEqual(check(p,MONOID),goal)
        self.assertEqual(m['primitive_steps'],2);self.assertEqual(m['macro_steps'],1)
        self.assertEqual([s[1] for s in p[1]],[(1,0),(1,)])

    def test_macro_cannot_exceed_primitive_state_bound(self):
        x,y,z=map(M,'xyz')
        start=Mul(Add(x,y),Mul(E,z))
        distributed=Add(Mul(x,Mul(E,z)),Mul(y,Mul(E,z)))
        middle=Add(Mul(x,z),Mul(y,Mul(E,z)))
        goal=Add(Mul(x,z),Mul(y,z))
        lemma=derive((start,distributed,middle,goal),
                     (('dist_l',()),('left_m',(0,1)),('left_m',(1,1))),SEMIRING)
        a,b,c=map(V,'abc')
        env={'x':a,'y':b,'z':c}
        self.assertIsNone(search(substitute(start,env),substitute(goal,env),SEMIRING,
                                 [lemma],depth=1,bound=7)[0])
        p,_=search(substitute(start,env),substitute(goal,env),SEMIRING,[lemma],depth=1,bound=11)
        self.assertEqual(check(p,SEMIRING),substitute(goal,env))

    def test_endpoint_generalization_is_not_proof(self):
        r=negative_control()
        self.assertEqual(r['natural_values'],[1,0])
        self.assertNotEqual(r['proof_search']['reason'],'solved')
        with self.assertRaises(ValueError):
            derive(r['generalized_endpoints'],(('zero_l',()),),SEMIRING)

    def test_dag_reference_and_goal_validation(self):
        a=V('a');p,_=search(Mul(E,Mul(a,E)),a,MONOID)
        d=dag([p,p]);self.assertEqual(check_dag(d,MONOID),2)
        self.assertEqual(len(d['nodes']),len(p[0]))
        bad=copy.deepcopy(d);_,s,t=bad['nodes'][1];bad['nodes'][1]=(1,s,t)
        with self.assertRaises(ValueError): check_dag(bad,MONOID)
        bad=copy.deepcopy(d);r,e,l,h=bad['goals'][0];bad['goals'][0]=(r,e,l,E)
        with self.assertRaises(ValueError): check_dag(bad,MONOID)

    def test_registered_benchmarks(self):
        r=run()
        for e,ax in zip(r['experiments'],(MONOID,SEMIRING)):
            self.assertEqual(len(e['source']),9);self.assertEqual(len(e['held']),9)
            self.assertTrue(all(x['proof'] for x in e['source']))
            self.assertEqual(e['summary']['lgg']['solved'],9)
            self.assertEqual(e['summary']['direct8']['solved'],9)
            self.assertGreater(e['summary']['lgg']['solved'],e['summary']['abstract']['solved'])
            for lib in e['libraries'].values():
                for p in lib: schema(p,ax)
            for row in e['held']:
                for m in row['methods'].values():
                    if m['proof']:
                        self.assertEqual(m['proof'][0][0],row['start'])
                        self.assertEqual(check(m['proof'],ax),row['goal'])
            self.assertEqual(check_dag(e['dag'],ax),e['dag_stats']['goals'])


if __name__=='__main__': unittest.main()
