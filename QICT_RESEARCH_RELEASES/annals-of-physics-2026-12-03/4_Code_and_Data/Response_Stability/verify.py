from fractions import Fraction as F
from pathlib import Path
import json
p=Path(__file__).resolve().parent.parent/'Continuous_Response_and_Selection'/'inverse_response_bounds.json'
b=json.loads(p.read_text()); e=F(1,40000); delta=F(1,10000)
assert all(e<F(v['lower']) for v in b.values())
assert 2*e<delta
for q, expected in [('1',F(80000,644864401)),('-1',F(80000,114101601))]:
    gap=(delta-2*e)/((F(b[q]['upper'])+e)*(F(b['0']['upper'])+e))
    assert gap==expected
    print(q, gap, float(gap))
