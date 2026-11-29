"""Exhaustive small-circuit checks for polarity, constants, fanout and outputs."""
import itertools
import random
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from export_bristol import export
from prepare import read, evaluate


class ExportTests(unittest.TestCase):
    def check(self, gates, outputs):
        names=[g.split()[1] for g in gates]
        text='\n'.join(['begin circuit test','Inputs: a b c','Outputs: '+' '.join(outputs),
                        'Internal: '+' '.join(n for n in names if n not in outputs),
                        'GateSyntax: GateName Output Inputs','begin SLP',*gates,'end SLP','end circuit'])
        with tempfile.TemporaryDirectory(dir='/tmp/emp-bench') as tmp:
            src=Path(tmp)/'test.slp'; src.write_text(text)
            lowered = None
            for naive in (False, True):
                dest=Path(tmp)/'test.fashion'; original=export(src,dest,naive=naive)
                parsed=read(dest)
                if not naive: lowered = parsed
                self.assertEqual(sum(g[0]=='AND' for g in parsed[-1]),sum(g.startswith('AND ') for g in gates))
                for inp in itertools.product((0,1),repeat=3):
                    val=original.evaluate(inp)
                    self.assertEqual(evaluate(parsed,list(inp)),[val[o] for o in outputs])
            return lowered

    def test_aliases_constants_and_fanout(self):
        self.check(['NOT n a','NOT nn n','XNOR x n b','XOR y x n',
                    'AND p n x','AND q n y','XOR z 0 1','NOT o nn',
                    'NOT alias nn','AND r p q'],['r','o','alias','z','y'])

    def test_already_contiguous(self):
        self.check(['XOR x a b','AND y x c'],['x','y'])

    def test_cached_and_complements(self):
        parsed=self.check(['NOT n a','AND x n b','AND y n c'],['x','y'])
        # Outputs already contiguous; both ANDs share the single INV(a).
        self.assertEqual([g[0] for g in parsed[-1]],['INV','AND','AND'])
        self.assertEqual(parsed[-1][1][1][0],parsed[-1][2][1][0])

    def test_xnor_not_cancel_without_inversions(self):
        parsed=self.check(['XNOR x a b','NOT y x'],['y'])
        self.assertEqual([g[0] for g in parsed[-1]],['XOR'])

    def test_generated_exhaustive(self):
        rng=random.Random(20261129)
        for _ in range(40):
            available=['a','b','c','0','1']; gates=[]
            for i in range(40):
                op=rng.choice(['NOT','AND','XOR','XNOR']); out=f'w{i}'
                args=rng.choices(available,k=1 if op=='NOT' else 2)
                gates.append(' '.join([op,out,*args])); available.append(out)
            self.check(gates,rng.sample(available[5:],8))


if __name__=='__main__': unittest.main()
