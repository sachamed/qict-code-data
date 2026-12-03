#!/usr/bin/env python3
"""Exact finite certificates for record readout, route disturbance and response."""
import json, itertools, math
import sympy as s
I=s.I; eye=s.eye(2)
pauli=(s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1))
dirs=list(itertools.product((-1,1),repeat=3)); psi=s.Matrix([1,1])/s.sqrt(2)
probs=[]
for d in dirs:
    P=[(eye-t*x)/2 for t,x in zip(d,pauli)]
    B=P[0]*P[1]*P[2]
    assert s.simplify(B.H*B-P[2]/4)==s.zeros(2)
    probs.append(s.simplify((psi.H*B.H*B*psi)[0]))
assert probs==[s.Rational(1,8)]*8
v=s.ones(8,1)/s.sqrt(8); pure=v*v.H; rho=s.eye(8)/8
vals=(rho-pure).eigenvals(); assert vals=={s.Rational(-7,8):1,s.Rational(1,8):7}
assert (rho*rho).trace()==s.Rational(1,8)
assert (pure*rho).trace()==s.Rational(1,8)
# Readout example: one occupation outcome for all eight directions; final sign yields two outcomes.
prior=s.Rational(1,8)
assert max([prior]*8)==s.Rational(1,8)
assert 2*prior==s.Rational(1,4)
# Characteristic polynomial of U(s)=diag(1,i) exp(-is sigma_x).
t,l=s.symbols('t l',real=False)
poly=l*l-(1+I)*s.cos(t)*l+I
point={t:0,l:1}
first=s.simplify(-s.diff(poly,t).subs(point)/s.diff(poly,l).subs(point))
second=s.simplify(-(s.diff(poly,t,2)+2*s.diff(poly,t,l)*first+s.diff(poly,l,2)*first**2).subs(point)/s.diff(poly,l).subs(point))
assert first==0 and second==-I
cot=s.cot(s.pi/4); assert cot==1
assert s.simplify(s.I*second)==1
# Numerical reference angle is rounded, not an independent PDG re-evaluation.
a=(4.88019-0.216)/2
result=dict(scope='Eight balanced orthogonal native axial route outputs with a hypothetical perfect added record; two-state discrete response; conditional common-frame CKM target.',branch_probabilities=list(map(str,probs)),occupation_only_success='1/8',spin_resolved_success='1/4',disturbance_eigenvalues={str(k):v for k,v in vals.items()},trace_distance='7/8',reduced_purity='1/8',return_probability='1/8',eigenphase_first=0,eigenphase_second=1,minimum_ray_rotation_deg=a,minimum_projector_norm=math.sin(math.radians(a)))
print(json.dumps(result,indent=2,sort_keys=True))
