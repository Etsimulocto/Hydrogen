import unittest
from import_nist import rows, DESC, split_triples, triple_key

class ImportTests(unittest.TestCase):
    def test_table(self):
        html='<table><tr><td><a>aHOC</a></td><td>CH<sub>3</sub>OH</td><td>Methyl alcohol</td><td>108.87</td><td></td></tr></table>'
        self.assertEqual(rows(html), [['aHOC','CH3OH','Methyl alcohol','108.87','']])
    def test_symbols(self):
        self.assertEqual(DESC.fullmatch("aClSiH").groups(),("Cl","Si","H"))
        self.assertIsNone(DESC.fullmatch("aHC=S"))
    def test_holdout(self):
        records=[dict(a=a,b=b,c=c) for a,b,c in [('H','O','C'),('C','O','H'),('H','C','O'),('O','H','C')]]
        hold=split_triples(records)
        self.assertTrue(hold)
        train={s for r in records if r['split']=='train' for s in (r['a'],r['b'],r['c'])}
        self.assertEqual(train,{'H','O','C'})
        for k in hold:
            self.assertTrue(all(r['split']=='test' for r in records if triple_key(r)==k))
if __name__=='__main__': unittest.main()
