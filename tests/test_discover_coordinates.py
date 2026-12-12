import copy
import unittest
from aletheia.discover_coordinates import discover_corpus

CORPUS={'variables':['x','y'],'observables':[
    {'id':'a','terms':[{'powers':[1,0],'coefficient':'1'}]},
    {'id':'b','terms':[{'powers':[0,1],'coefficient':'1'}]},
    {'id':'c','terms':[{'powers':[1,1],'coefficient':'1'}]},
    {'id':'d','terms':[{'powers':[2,0],'coefficient':'1'},{'powers':[0,1],'coefficient':'1/2'}]}]}


class CorpusInterfaceTests(unittest.TestCase):
    def test_external_corpus(self):
        result=discover_corpus(CORPUS)
        self.assertEqual(result['status'],'exact_symbolic_reconstruction')
        self.assertEqual(len(result['coordinate_ids']),2)
        self.assertEqual(len(result['representation']['definitions']),4)
        self.assertEqual(discover_corpus(CORPUS,degree=1)['status'],'abstained')

    def test_no_executable_input(self):
        data=copy.deepcopy(CORPUS)
        data['observables'][0]['terms'][0]['coefficient']='x+1'
        with self.assertRaises(ValueError):discover_corpus(data)
        data=copy.deepcopy(CORPUS);data['observables'][0]['terms'][0]['powers']=[True,0]
        with self.assertRaises(ValueError):discover_corpus(data)
