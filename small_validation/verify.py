"""Small independent 2SRSAS verification. Run with Python 3.12 and gurobipy 13.0.2."""
import csv
import itertools
import json
import math
import platform
import time
from pathlib import Path

import gurobipy as gp
from gurobipy import GRB

HERE = Path(__file__).resolve().parent
SUM = gp.quicksum
TOL = 1e-6
SCORE_TOL = 1e-5
TYPES = CLASSES = range(2)
SCENARIOS = range(2)


def inputs():
    """Time columns are ordered chronologically; no random draws."""
    for horizon, family in [(2, "A"), (3, "B")]:
        T = range(horizon)
        costs = [[4.1, 2.35, 2.65], [5.7, 3.05, 3.25]]
        budgets_by_case = [(0, 0), (1, 1), (1, 2)]
        if family == "B":
            budgets_by_case.append((1, 2))
        for suffix, budgets in enumerate(budgets_by_case):
            yield dict(id=f"{family}{suffix}", horizon=horizon, budgets=budgets,
                       probabilities=[0.4, 0.6], workforce=[1, 2 if suffix == 3 else 4],
                       shifts=[[1] * horizon, [int(t < horizon-1) for t in T],
                               [int(t > 0) for t in T]], shift_cost=costs,
                       service_time=[[1.0, None], [1.4, 0.8]],
                       capacity=[[2.0, 2.2, 1.8][:horizon], [1.8, 2.0, 2.2][:horizon]],
                       emergency_limit=[[0.7]*horizon, [0.5]*horizon],
                       emergency_cost=[[2.0]*horizon, [2.5]*horizon],
                       abandonment=[5.0, 4.5], backlog=[2.0, 2.5],
                       nominal=[[[3, 1, 3][:horizon], [1, 3, 1][:horizon]],
                                [[1, 3, 2][:horizon], [4, 1, 3][:horizon]]],
                       deviation=[[[2, 1, 2][:horizon], [1, 2, 1][:horizon]],
                                  [[1, 2, 1][:horizon], [3, 1, 2][:horizon]]])


def model(env):
    m = gp.Model(env=env)
    m.Params.Threads = 1
    m.Params.Seed = 0
    m.Params.MIPGap = m.Params.MIPGapAbs = 0
    m.Params.FeasibilityTol = m.Params.OptimalityTol = 1e-9
    m.Params.IntFeasTol = 1e-9
    return m


def optimal(m, callback=None):
    m.optimize(callback)
    if m.Status != GRB.OPTIMAL:
        raise RuntimeError(f"Expected OPTIMAL, got {m.Status}")


def patterns(d, w):
    n = 2 * d["horizon"]
    for k in range(d["budgets"][w] + 1):
        yield from itertools.combinations(range(n), k)


def demand(d, w, pattern):
    T = range(d["horizon"])
    return [[d["nominal"][w][j][t] + (j*len(T)+t in pattern)*d["deviation"][w][j][t]
             for t in T] for j in CLASSES]


def shifts(m, d):
    x = m.addVars(TYPES, range(3), vtype=GRB.INTEGER, name="x")
    total = x.sum()
    m.addConstr(total >= d["workforce"][0])
    m.addConstr(total <= d["workforce"][1])
    coverage = {(i,t): SUM(a[t]*x[i,s] for s,a in enumerate(d["shifts"]))
                for i in TYPES for t in range(d["horizon"])}
    cost = SUM(d["shift_cost"][i][s]*v for (i,s),v in x.items())
    return x, coverage, cost


def master(env, d):
    m = model(env)
    x, coverage, cost = shifts(m, d)
    y = m.addVars(list(coverage), vtype=GRB.INTEGER, name="y")
    m.addConstrs(y[k] <= coverage[k] for k in y)
    eta = m.addVars(SCENARIOS, name="eta")
    m.setObjective(cost + SUM(d["probabilities"][w]*eta[w] for w in SCENARIOS))
    return m, x, y, eta


def primal_block(m, d, y, arrivals, measures=None):
    """Primal LP for one trajectory. Only compatible service arcs exist."""
    T = range(d["horizon"])
    arcs = [(i,j,t) for i in TYPES for j in CLASSES for t in T
            if d["service_time"][i][j] is not None]
    f = m.addVars(arcs)
    backlog = m.addVars(CLASSES, T)
    abandon = m.addVars(CLASSES, T)
    emergency = m.addVars(TYPES, T)
    for j,t in backlog:
        carried = backlog[j,t-1] if t else 0
        m.addConstr(carried + arrivals[j][t] == f.sum("*",j,t) + abandon[j,t] + backlog[j,t])
    for i,t in emergency:
        workload = SUM(d["service_time"][i][j]*f[i,j,t] for j in CLASSES if (i,j,t) in f)
        m.addConstr(workload <= d["capacity"][i][t]*y[i,t] + emergency[i,t])
        m.addConstr(emergency[i,t] <= d["emergency_limit"][i][t])
    if measures is not None:
        measures.update(emergency=emergency.sum(), abandonment=abandon.sum(),
                        nonterminal_backlog=SUM(v for (j,t),v in backlog.items() if t+1 < len(T)),
                        terminal_backlog=backlog.sum("*",len(T)-1))
    return (SUM(d["abandonment"][j]*abandon[j,t] + d["backlog"][j]*backlog[j,t] for j,t in backlog)
            + SUM(d["emergency_cost"][i][t]*v for (i,t),v in emergency.items()))


def vector(vars_):
    return {k: round(v.X) for k,v in vars_.items()}


def extensive(env, d):
    m, x, y, eta = master(env, d)
    for w in SCENARIOS:
        for pattern in patterns(d, w):
            m.addConstr(eta[w] >= primal_block(m, d, y, demand(d, w, pattern)))
    optimal(m)
    result = (m.ObjVal, m.ObjBound, vector(x), vector(y), {"blocks": sum(1 for w in SCENARIOS for _ in patterns(d,w))})
    m.dispose()
    return result


class Separator:
    """Joint binary-pattern/dual MILP, built independently of primal_block and patterns."""
    def __init__(self, env, d, w, normalized):
        m = self.m = model(env)
        self.d = d
        T = range(d["horizon"])
        gamma = self.gamma = m.addVar(lb=0 if normalized else 1, ub=1)
        a = m.addVars(CLASSES, T)
        b = self.beta = m.addVars(TYPES, T)
        delta = m.addVars(TYPES, T)
        theta = m.addVars(CLASSES, T, vtype=GRB.BINARY)
        prod = m.addVars(CLASSES, T)
        if normalized:
            m.addConstr(b.sum() + gamma == 1)
            mix = m.addVars(CLASSES, T)
        else:
            mix = theta
        m.addConstr(theta.sum() <= d["budgets"][w])
        for j,t in a:
            M = d["abandonment"][j]
            m.addConstr(a[j,t] <= M*gamma)
            following = a[j,t+1] if t+1 < len(T) else 0
            m.addConstr(a[j,t]-following <= d["backlog"][j]*gamma)
            for i in TYPES:
                tau = d["service_time"][i][j]
                if tau is not None:
                    m.addConstr(a[j,t] <= tau*b[i,t])
            if normalized:
                m.addConstr(mix[j,t] <= gamma)
                m.addConstr(mix[j,t] <= theta[j,t])
                m.addConstr(mix[j,t] >= gamma+theta[j,t]-1)
            m.addConstr(prod[j,t] <= a[j,t])
            m.addConstr(prod[j,t] <= M*mix[j,t])
            m.addConstr(prod[j,t] >= a[j,t]-M*(gamma-mix[j,t]))
        for i,t in b:
            m.addConstr(b[i,t]-delta[i,t] <= d["emergency_cost"][i][t]*gamma)
        self.intercept = (SUM(d["nominal"][w][j][t]*a[j,t] + d["deviation"][w][j][t]*prod[j,t] for j,t in a)
                          - SUM(d["emergency_limit"][i][t]*v for (i,t),v in delta.items()))

    def solve(self, point, eta=0):
        m = self.m
        m.setObjective(self.intercept - SUM(self.d["capacity"][i][t]*point[i,t]*v
                                             for (i,t),v in self.beta.items()) - eta*self.gamma, GRB.MAXIMIZE)
        optimal(m)
        slope = {k:self.d["capacity"][k[0]][k[1]]*v.X for k,v in self.beta.items()}
        return Certificate(m.ObjVal, self.intercept.getValue(), slope, self.gamma.X, sum(v.X for v in self.beta.values()))


class Certificate:
    def __init__(self, value, intercept, slope, gamma, beta_sum):
        self.value, self.intercept, self.slope = value, intercept, slope
        self.gamma, self.scale = gamma, 1 / (1 + beta_sum)

    def cut(self, y, eta, factor=1):
        return factor*self.gamma*eta + SUM(factor*v*y[k] for k,v in self.slope.items()) >= factor*self.intercept


def bd(env, subenv, d):
    m, x, y, eta = master(env, d)
    sep = [Separator(subenv,d,w,False) for w in SCENARIOS]
    cuts = iterations = 0
    while True:
        optimal(m)
        iterations += 1
        added = 0
        for w in SCENARIOS:
            cert = sep[w].solve(vector(y))
            if cert.value - eta[w].X > TOL:
                m.addConstr(cert.cut(y,eta[w]))
                added += 1
        cuts += added
        if not added:
            break
    result = (m.ObjVal, m.ObjBound, vector(x), vector(y), dict(cuts=cuts, iterations=iterations))
    m.dispose()
    for s in sep:
        s.m.dispose()
    return result


def ibbc(env, subenv, d):
    m, x, y, eta = master(env, d)
    for w in SCENARIOS:
        m.addConstr(eta[w] >= primal_block(m,d,y,d["nominal"][w]))
    std = [Separator(subenv,d,w,False) for w in SCENARIOS]
    mis = [Separator(subenv,d,w,True) for w in SCENARIOS]
    m.Params.LazyConstraints = m.Params.PreCrush = 1
    counters = dict(lazy=0, mis=0, standard_user=0, fractional=0, repairs=0)
    repair = model(subenv)
    rx, cover, cost = shifts(repair, d)
    targets = {k:repair.addConstr(v >= 0) for k,v in cover.items()}
    repair.setObjective(cost)
    submitted = set()
    errors = []
    cb = GRB.Callback

    def separate(master_, where):
        if where == cb.MIPSOL:
            point = master_.cbGetSolution(y)
            prices = master_.cbGetSolution(eta)
            for w in SCENARIOS:
                cert = std[w].solve(point)
                if cert.value - prices[w] > SCORE_TOL:
                    master_.cbLazy(cert.cut(y,eta[w]))
                    counters["lazy"] += 1
        elif where == cb.MIPNODE and master_.cbGet(cb.MIPNODE_STATUS) == GRB.OPTIMAL:
            px, point = master_.cbGetNodeRel(x), master_.cbGetNodeRel(y)
            if all(abs(v-round(v)) < TOL for v in [*px.values(), *point.values()]):
                return
            counters["fractional"] += 1
            prices = master_.cbGetNodeRel(eta)
            for k,row in targets.items():
                row.RHS = math.floor(point[k]+1e-9)
            optimal(repair)
            fixed = vector(rx)
            key = tuple(fixed.values())
            if key not in submitted:
                submitted.add(key)
                staffing = {k:round(v.getValue()) for k,v in cover.items()}
                q = [s.solve(staffing).value for s in std]
                master_.cbSetSolution(list(x.values()), list(fixed.values()))
                master_.cbSetSolution(list(y.values()), [staffing[k] for k in y])
                master_.cbSetSolution(list(eta.values()), q)
                master_.cbUseSolution()
                counters["repairs"] += 1
            for w in SCENARIOS:
                b = std[w].solve(point)
                h = mis[w].solve(point,prices[w])
                score = b.scale*max(0,b.value-prices[w])
                if h.value > SCORE_TOL and (score <= SCORE_TOL or h.value > score+SCORE_TOL):
                    master_.cbCut(h.cut(y,eta[w]))
                    counters["mis"] += 1
                elif score > SCORE_TOL:
                    master_.cbCut(b.cut(y,eta[w],b.scale))
                    counters["standard_user"] += 1

    def callback(master_, where):
        try:
            separate(master_,where)
        except Exception as exc:
            errors.append(exc)
            master_.terminate()

    m.optimize(callback)
    if errors:
        raise errors[0]
    if m.Status != GRB.OPTIMAL:
        raise RuntimeError(f"IBBC status {m.Status}")
    result = m.ObjVal, m.ObjBound, vector(x), vector(y), counters
    for sub in std + mis:
        sub.m.dispose()
    repair.dispose()
    m.dispose()
    return result


def audit(env, d, x, y):
    n = sum(x.values())
    assert d["workforce"][0] <= n <= d["workforce"][1]
    assert all(0 <= v <= sum(a[t]*x[i,s] for s,a in enumerate(d["shifts"])) for (i,t),v in y.items())
    first = sum(d["shift_cost"][i][s]*v for (i,s),v in x.items())
    scenario_records = []
    for w in SCENARIOS:
        costs = []
        for pattern in patterns(d,w):
            with model(env) as m:
                measures = {}
                m.setObjective(primal_block(m,d,y,demand(d,w,pattern),measures))
                optimal(m)
                costs.append(dict(positions=pattern, cost=m.ObjVal,
                                  quantities={k:v.getValue() for k,v in measures.items()}))
        scenario_records.append(costs)
    maxima = [max(r["cost"] for r in rows) for rows in scenario_records]
    return first, maxima, first + sum(r*q for r,q in zip(d["probabilities"],maxima)), scenario_records


def main():
    summary, records = [], []
    instances = list(inputs())
    with gp.Env(empty=True) as env, gp.Env(empty=True) as subenv:
        for e in (env,subenv):
            e.setParam("OutputFlag",0)
            e.start()
        for d in instances:
            for name in ("EF","BD","IBBC"):
                start = time.perf_counter()
                if name == "EF":
                    result = extensive(env,d)
                elif name == "BD":
                    result = bd(env,subenv,d)
                else:
                    result = ibbc(env,subenv,d)
                wall = time.perf_counter()-start
                obj, bound, x, y, diagnostic = result
                first, maxima, replay, patterns_checked = audit(env,d,x,y)
                dual_maxima = []
                for w in SCENARIOS:
                    check = Separator(subenv,d,w,False)
                    dual_maxima.append(check.solve(y).value)
                    check.m.dispose()
                if name == "EF":
                    reference = obj
                err = max(abs(obj-bound),abs(obj-reference),abs(replay-obj),
                          max(abs(p-q) for p,q in zip(maxima,dual_maxima)))
                if err > TOL:
                    raise ValueError((d["id"],name,obj,bound,replay,reference))
                row = dict(case=d["id"],method=name,status="OPTIMAL",objective=obj,bound=bound,
                           relative_gap=abs(obj-bound)/max(1,abs(obj)),staff_cost=first,
                           q1=maxima[0],q2=maxima[1],replay=replay,seconds=wall)
                summary.append(row)
                records.append(dict(**row, x=[[x[i,s] for s in range(3)] for i in TYPES],
                                    y=[[y[i,t] for t in range(d["horizon"])] for i in TYPES],
                                    diagnostics=diagnostic, dual_maxima=dual_maxima, primal_replay=patterns_checked))
                print(d["id"],name,round(obj,8),diagnostic,flush=True)
    with (HERE/"results.csv").open("w",newline="",encoding="utf-8") as out:
        writer = csv.DictWriter(out,fieldnames=summary[0])
        writer.writeheader()
        writer.writerows(summary)
    archive = dict(python=platform.python_version(),gurobi=list(gp.gurobi.version()),
                   pattern_index="zero-based j*T+t",instances=instances,runs=records)
    (HERE/"verification.json").write_text(json.dumps(archive,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()

