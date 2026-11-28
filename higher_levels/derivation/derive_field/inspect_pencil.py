import importlib.util
from pathlib import Path
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'non_axisymmetric/implementation_a'))
from gnc import EQ, FIELDS
from indicial import pencil
if __name__ == '__main__':
    print('python-flint', importlib.util.find_spec('flint'))
    for name,row in zip(EQ,pencil().tolist()):
        print(name, {k:str(v) for k,v in zip(FIELDS,row) if v})
