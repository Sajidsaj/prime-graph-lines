"""CP-SAT search for the largest admissible configuration (window length Y): usage  python3 cpsat_pattern.py n Y seconds.
n=5, Y=250 -> OPTIMAL 10 points.  n=6, Y=420 -> an admissible 71-element set with 38 returns (found, not proven optimal). Needs ortools, sympy."""
import sys
from ortools.sat.python import cp_model
from sympy import primerange
n=int(sys.argv[1]); Y=int(sys.argv[2]); T=float(sys.argv[3])
m=cp_model.CpModel()
x=[m.NewBoolVar(f"x{t}") for t in range(Y+1)]
m.Add(x[0]==1)
for p in primerange(2,Y+2):
    ys={r:m.NewBoolVar(f"y{p}_{r}") for r in range(1,p)}
    m.AddExactlyOne(ys.values())
    for t in range(1,Y+1):
        r=t%p
        if r!=0: m.AddBoolOr([x[t].Not(), ys[r].Not()])
rets=[]
for t in range(0,Y+1,n):
    j=t//n; r=m.NewBoolVar(f"r{t}")
    m.AddImplication(r,x[t])
    if t>0: m.Add(sum(x[:t])==j).OnlyEnforceIf(r)
    rets.append(r)
m.Maximize(sum(rets))
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=T; s.parameters.num_workers=2
st=s.Solve(m)
print("status",s.StatusName(st),"best",int(s.ObjectiveValue()),"bound",s.BestObjectiveBound())
S=[t for t in range(Y+1) if s.Value(x[t])]
print("|S|",len(S),"S=",S)
