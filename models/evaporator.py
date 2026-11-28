"""Five-effect forward-feed evaporator sizing (kg/s, kW, m², °C)."""
from argparse import ArgumentParser
from math import pi

import numpy as np
from pyscipopt import Model, exp, quicksum
from scipy.optimize import minimize


def solve(cap=1000, feed_temp=90.0):
    if not isinstance(cap, int) or cap < 5:
        raise ValueError("Tube budget must be an integer >= 5")
    if not 30 <= feed_temp <= 120:
        raise ValueError("Feed temperature must be in [30,120] C")

    effects = range(5)
    feed, b0, bp = 20000 / 3600, 10.0, 70.0
    ts, tc, cp, cw = 102.0, 55.0, 3.8, 4.18
    tube_area = pi * 0.038 * 9.5
    product = feed * b0 / bp

    model = Model("evaporator")
    model.hideOutput()
    model.setParam("limits/time", 30.0)
    model.setParam("limits/gap", 0.001)

    def variables(name, lower, upper=None, kind="C"):
        return [
            model.addVar(f"{name}_{i + 1}", vtype=kind, lb=lower, ub=upper)
            for i in effects
        ]

    liquid = variables("L", product, feed)
    vapor = variables("V", 0, feed - product)
    brix = variables("b", b0, bp)
    theta = variables("theta", tc, ts)
    boiling = variables("T", tc, ts)
    driving = variables("DT", 1, ts - tc)
    heat = variables("Q", 0)
    tubes = variables("N", 1, cap, "I")
    steam = model.addVar("S", lb=0)
    model.chgVarLb(brix[-1], bp)
    model.chgVarUb(theta[-1], tc)

    for i in effects:
        lin = feed if i == 0 else liquid[i - 1]
        bin_ = b0 if i == 0 else brix[i - 1]
        tin = feed_temp if i == 0 else boiling[i - 1]
        hot = ts if i == 0 else theta[i - 1]
        vhot = steam if i == 0 else vapor[i - 1]

        model.addCons(liquid[i] + vapor[i] == lin)
        model.addCons(brix[i] * liquid[i] == b0 * feed)
        model.addCons(boiling[i] == theta[i] + 0.0954 * exp(0.0553 * brix[i]))
        model.addCons(driving[i] == hot - boiling[i])
        model.addCons(heat[i] == vhot * (2501 - 2.386 * hot))
        model.addCons(
            heat[i] == vapor[i] * (2501 + (cw - 2.386) * theta[i])
            + cp * (liquid[i] * boiling[i] - lin * tin)
        )
        u = 9.4915 * (0.5 * (bin_ + brix[i])) ** (-0.652)
        model.addCons(heat[i] <= u * tube_area * tubes[i] * driving[i])

    model.addCons(quicksum(tubes) <= cap)
    model.setObjective(steam, "minimize")

    # Reserve five tubes so rounding up the continuous starting design can fit.
    def state(x):
        l = np.r_[x[:4], product]
        t_vapor = np.r_[x[4:8], tc]
        v = np.r_[feed, l[:-1]] - l
        b = b0 * feed / l
        t = t_vapor + 0.0954 * np.exp(0.0553 * b)
        hot = np.r_[ts, t_vapor[:-1]]
        dt = hot - t
        q = np.r_[x[-1], v[:-1]] * (2501 - 2.386 * hot)
        sensible = cp * (l * t - np.r_[feed * feed_temp, (l * t)[:-1]])
        u = 9.4915 * (0.5 * (np.r_[b0, b[:-1]] + b)) ** (-0.652)
        n = q / (u * tube_area * np.maximum(dt, 0.5))
        residual = q - v * (2501 + (cw - 2.386) * t_vapor) - sensible
        return (l, v, b, t_vapor, t, dt, q), n, residual

    def residuals(x):
        return state(x)[2] / 2500

    def margins(x):
        columns, n, _ = state(x)
        return np.r_[columns[1], columns[5] - 1, (cap - 5 - n.sum()) / cap]

    initial = np.r_[
        np.linspace(feed, product, 6)[1:-1],
        np.linspace(ts, tc, 6)[1:-1],
        (feed - product) / 5,
    ]
    start = minimize(
        lambda x: x[-1],
        initial,
        method="SLSQP",
        bounds=[(product, feed)] * 4 + [(tc, ts)] * 4 + [(0, None)],
        constraints=[
            {"type": "eq", "fun": residuals},
            {"type": "ineq", "fun": margins},
        ],
        options={"ftol": 1e-12, "maxiter": 200},
    )
    if start.success:
        columns, needed, _ = state(start.x)
        installed = np.maximum(1, np.ceil(needed)).astype(int)
        candidate = model.createSol()
        for stage_vars, values in zip(
            (liquid, vapor, brix, theta, boiling, driving, heat, tubes),
            (*columns, installed),
        ):
            for variable, value in zip(stage_vars, values):
                model.setSolVal(candidate, variable, float(value))
        model.setSolVal(candidate, steam, float(start.x[-1]))
        model.addSol(candidate)

    model.optimize()
    status = model.getStatus()
    candidates = model.getSols()

    if not candidates:
        raise RuntimeError(f"SCIP found no candidate design (status: {status})")

    solution = next(
        (
            candidate
            for candidate in candidates
            if model.checkSol(
                candidate,
                printreason=False,
                completely=True,
                original=True,
                checklprows=False,
            )
        ),
        None,
    )

    if solution is None:
        raise RuntimeError(
            f"SCIP returned {len(candidates)} candidate(s), "
            f"but none passed the original model checks (status: {status})"
        )

    live_steam = solution[steam]
    total_tubes = round(sum(solution[n] for n in tubes))
    economy = sum(solution[v] for v in vapor) / live_steam
    print(
        f"status={status}, fresh_steam={live_steam:.8f} kg/s, "
        f"tubes={total_tubes}, steam_economy={economy:.6f}"
    )
    print("effect    N   V_kg/s   L_kg/s     Brix     theta    T_juice     DT_K      Q_kW")
    for i in effects:
        columns = (vapor, liquid, brix, theta, boiling, driving, heat)
        print(
            f"{i + 1:6d} {round(solution[tubes[i]]):4d}"
            + "".join(f" {solution[column[i]]:9.4f}" for column in columns)
        )
    return model, solution


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cap", type=int, default=1000)
    parser.add_argument("--feed-temp", type=float, default=90.0)
    args = parser.parse_args()
    try:
        solve(args.cap, args.feed_temp)
    except (ValueError, RuntimeError) as error:
        parser.exit(1, f"{error}\n")