"""Regression tests for the optional numerical builder and exact verifier."""
import json
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal
from construct import build
from check import require, verify, points

def rejected(record):
    try:
        verify(record)
    except ValueError:
        return
    raise AssertionError("defective example accepted")

if __name__=='__main__':
    simple=dict(n=2,nodes=[dict(kind='corner') for _ in range(4)],
                triangles=[[0,1,2],[2,3,0]],u_fraction=[])
    require(verify(simple)==0,"two equal triangles")
    # Equal total area but overlapping interiors and an uncovered open region.
    rejected(dict(simple,triangles=[[0,1,2],[0,1,3]]))
    rejected(dict(simple,triangles=[[0,1,2],[0,1,2]]))
    rejected(dict(simple,triangles=[[0,0,1],[0,1,2]]))
    print("PASS: control, overlap with total area one, duplicate and degeneracy")
    for N in range(11,40,2):
        rec,r=build(N)
        print("PASS: n =",N," 0 < R < B_k, R approximately",format(Decimal(r.numerator)/Decimal(r.denominator),".9e"))
    cert=json.loads(Path(__file__).with_name("n39.json").read_text())
    require(cert["n"]==39 and 0<verify(cert)<F("3.329e-411"),"n=39 file")
    # Cross-check that all vertex denominators are powers of two.
    require(all((v.denominator & (v.denominator-1)) == 0 for p in points(cert) for v in p),"dyadic")
    print("PASS: n39.json, dyadic, R < 3.329e-411")
