#!/usr/bin/env python3
"""Symbolic checks only; does not calculate physical C8/C10 masses or gravity."""
import sympy as s
from pathlib import Path
import json
c,h,t,e,g,G,M,b,z,x,p=s.symbols('c h t e g G M b z x p', positive=True)
m=h*e/(c**2*t); GN=c**5*t**2/(8*s.pi*h*g)
assert s.simplify(GN*m**2/(h*c)-e**2/(8*s.pi*g))==0
n=(1-p*x)/(1+x)
assert s.expand(s.series(n,x,0,2).removeO()-(1-(1+p)*x))==0
phi=-G*M/s.sqrt(b*b+z*z)
assert s.simplify(s.integrate(s.diff(phi,b),(z,-s.oo,s.oo))-2*G*M/b)==0
assert s.simplify((1+p).subs(p,0)/(1+p).subs(p,1)-s.Rational(1,2))==0
out={'structural_tests_passed':4,'physical_C8C10_masses_calculated':False,'physical_gamma_R_calculated':False,'identity':'G_N m_f^2/(hbar c)=epsilon_f^2/(8 pi gamma_R)','lapse_only_bending_fraction':0.5}
path=Path(__file__).resolve().parents[1]/'results'/'verification.json';path.write_text(json.dumps(out,indent=2)+'\n');print(out)
