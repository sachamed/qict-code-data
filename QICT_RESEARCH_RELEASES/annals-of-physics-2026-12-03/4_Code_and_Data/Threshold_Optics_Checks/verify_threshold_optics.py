#!/usr/bin/env python3
"""Synthetic exact/finite tests of two spectral/optical identities; no measured inputs."""
import json
from pathlib import Path
import numpy as np
import sympy as sp
rng=np.random.default_rng(20261113)
checks={}

def ck(name,condition):
    checks[name]=bool(condition)
    if not condition:
        raise AssertionError(name)

energies=np.array([0.7,1.4,2.0,3.8])
weights=np.array([0.2,0.3,0.4,0.1])

def C(t): return np.sum(weights*np.exp(-t*energies))
def eff(t):
    w=weights*np.exp(-t*energies)
    return np.dot(w,energies)/np.sum(w)
def L(t): return -np.log(C(t)/C(0.0))/t
E0=energies.min(); d=0.3; wdelta=weights[0]
ts=np.linspace(.1,30,100)
ck('nonnegative_positive_correlator',all(C(float(t))>0 for t in ts))
ck('effective_energy_monotone',all(eff(float(b)) <= eff(float(a))+1e-12 for a,b in zip(ts[:-1],ts[1:])))
ck('effective_energy_edge_bound',all(eff(float(t))>=E0-1e-12 for t in ts))
ck('effective_energy_log_bound',all(eff(float(t)) <= L(float(t))+1e-12 for t in ts))
ck('finite_time_upper_bracket',all(L(float(t)) <= E0+d+np.log(C(0)/wdelta)/t+1e-12 for t in ts))
ck('finite_time_lower_bracket',all(L(float(t)) >= E0-1e-12 for t in ts))
h=.07
ratio=np.array([np.log(C(float(t))/C(float(t+h)))/h for t in ts]);
ck('discrete_step_monotonic',np.all(np.diff(ratio)<=1e-12))
ck('discrete_step_lower_edge',np.min(ratio)>=E0-1e-12)

# Full-rank aggregate source changes cannot remove a positive matrix-spectral atom.
source_matrices=[]
for i in range(4):
    R=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
    source_matrices.append(R.conj().T@R)
B=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
B+=2*np.eye(3)
ck('invertible_source_basis',abs(np.linalg.det(B))>1e-5)
ck('frame_positive_support_invariant',all((np.trace(X).real>1e-8)==(np.trace(B.conj().T@X@B).real>1e-8) for X in source_matrices))

x,g=sp.symbols('x g',real=True)
N=1+x;H=1-g*x
n=H/N
ck('isotropic_metric_reconstruction',sp.simplify(N*n-H)==0)
ck('weak_field_optical_ppn',sp.simplify(sp.diff(n,x).subs(x,0)+(1+g))==0)
# Dimensionless impact b positive and integral for derivative of 1/r.
b,z=sp.symbols('b z',positive=True)
integral=sp.integrate(b/(z*z+b*b)**sp.Rational(3,2),(z,0,sp.oo))
ck('weak_field_deflection_integral',sp.simplify(integral-1/b)==0)

hbar,cc,tau,eps,gr=sp.symbols('hbar cc tau eps gr',positive=True)
m=hbar*eps/(cc**2*tau)
GN=cc**5*tau**2/(8*sp.pi*hbar*gr)
ck('clock_scale_cancels',sp.simplify(GN*m*m/(hbar*cc)-eps*eps/(8*sp.pi*gr))==0)

nrandom=1200
for i in range(nrandom):
    es=np.sort(rng.uniform(.1,20,size=6));ws=rng.uniform(.01,2,size=6);t=rng.uniform(.03,20)
    ww=ws*np.exp(-t*(es-es[0]))
    c=ww.sum();e=(ww*es).sum()/c
    l=es[0]-np.log(c/ws.sum())/t
    if not (es[0]-1e-11 <= e <= l+1e-10):
       raise AssertionError(f'randomized spectral ordering {i}')
ck('randomized_spectral_bounds_1200',True)

output={"scope":"synthetic finite positive measures and analytic isotropic weak-field geometry; not a fitted or physical C8/C10 spectrum", "passed":sum(checks.values()), "total":len(checks), "random_cases":nrandom,"checks":checks}
Path(__file__).with_name('results.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps({k:output[k] for k in ('passed','total','random_cases')},indent=2))
