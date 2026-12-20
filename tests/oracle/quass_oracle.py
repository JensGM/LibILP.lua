# Produces the expected numbers of tests/ported/TestQuassOracle.lua with highspy.
import highspy, numpy as np, sys
inf = highspy.kHighsInf

def fmt(x):
    if x == inf: return "inf"
    if x == -inf: return "-inf"
    return repr(float(x))

def lv(a):
    return "{" + ", ".join(fmt(x) if isinstance(x, float) else str(int(x)) for x in a) + "}"

# model: n, m, cost, lo, up, rlo, rup, astart, aindex, avalue (colwise), qstart, qindex, qvalue (lower triangular), sense, offset, reg
models = {}
models["qod1"] = dict(n=1, m=0, c=[1.0], lo=[-inf], up=[inf], rlo=[], rup=[], As=[0, 0], Ai=[], Av=[],
                      Qs=[0, 1], Qi=[0], Qv=[2.0], sense=1, offset=0.25, reg=0.0)
models["qod2"] = dict(n=2, m=0, c=[1.0, -1.0], lo=[-inf, -inf], up=[inf, inf], rlo=[], rup=[], As=[0, 0, 0], Ai=[], Av=[],
                      Qs=[0, 1, 2], Qi=[0, 1], Qv=[2.0, 2.0], sense=1, offset=0.25, reg=0.0)
models["qod3"] = dict(n=2, m=1, c=[1.0, -1.0], lo=[-inf, -inf], up=[inf, inf], rlo=[0.5], rup=[inf], As=[0, 1, 2], Ai=[0, 0], Av=[1.0, 1.0],
                      Qs=[0, 1, 2], Qi=[0, 1], Qv=[2.0, 2.0], sense=1, offset=0.25, reg=0.0)
models["qjh_uncon"] = dict(n=3, m=0, c=[0.0, -1.0, -3.0], lo=[-inf]*3, up=[inf]*3, rlo=[], rup=[], As=[0, 0, 0, 0], Ai=[], Av=[],
                           Qs=[0, 2, 3, 4], Qi=[0, 2, 1, 2], Qv=[2.0, -1.0, 0.2, 2.0], sense=1, offset=0.0, reg=0.0)
models["qjh"] = dict(n=3, m=1, c=[0.0, -1.0, -3.0], lo=[0.0]*3, up=[inf]*3, rlo=[-inf], rup=[2.0], As=[0, 1, 1, 2], Ai=[0, 0], Av=[1.0, 1.0],
                     Qs=[0, 2, 3, 4], Qi=[0, 2, 1, 2], Qv=[2.0, -1.0, 0.2, 2.0], sense=1, offset=0.0, reg=0.0)
models["max_negative_definite"] = dict(n=3, m=1, c=[1.0, 1.0, 2.0], lo=[0.0]*3, up=[inf]*3, rlo=[4.0], rup=[inf], As=[0, 1, 2, 3], Ai=[0, 0, 0], Av=[1.0, 1.0, 1.0],
                                       Qs=[0, 2, 3, 4], Qi=[0, 2, 1, 2], Qv=[-2.0, -1.0, -1.0, -1.0], sense=-1, offset=-1.0, reg=0.0)
models["semi_definite0"] = dict(n=3, m=1, c=[1.0, 1.0, 2.0], lo=[0.0]*3, up=[inf]*3, rlo=[2.0], rup=[inf], As=[0, 1, 2, 3], Ai=[0, 0, 0], Av=[1.0, 1.0, 1.0],
                                Qs=[0, 2, 3, 4], Qi=[0, 2, 1, 2], Qv=[2.0, -1.0, 0.0, 1.0], sense=1, offset=0.0, reg=0.0)
models["semi_definite1"] = dict(n=2, m=1, c=[-2.0, 0.0], lo=[-inf]*2, up=[inf]*2, rlo=[1.0], rup=[1.0], As=[0, 1, 2], Ai=[0, 0], Av=[1.0, 1.0],
                                Qs=[0, 2, 3], Qi=[0, 1, 1], Qv=[1.0, -1.0, 1.0], sense=1, offset=0.0, reg=0.0)
models["semi_definite2"] = dict(n=2, m=1, c=[0.0, -1.0], lo=[-inf]*2, up=[inf]*2, rlo=[-inf], rup=[1.0], As=[0, 1, 2], Ai=[0, 0], Av=[1.0, 1.0],
                                Qs=[0, 1, 2], Qi=[0, 1], Qv=[1.0, 0.0], sense=1, offset=0.0, reg=0.0)
models["min_negative_definite"] = dict(n=1, m=0, c=[0.0], lo=[0.0], up=[inf], rlo=[], rup=[], As=[0, 0], Ai=[], Av=[],
                                       Qs=[0, 1], Qi=[0], Qv=[-0.5], sense=1, offset=0.0, reg=1e-7)
models["rowless_qp"] = dict(n=2, m=0, c=[0.0, -3.0], lo=[0.0]*2, up=[inf]*2, rlo=[], rup=[], As=[0, 0, 0], Ai=[], Av=[],
                            Qs=[0, 2, 3], Qi=[0, 1, 1], Qv=[2.0, 1.0, 2.0], sense=1, offset=0.0, reg=0.0)
models["pass_square_hessian"] = dict(n=5, m=3, c=[0.0, -4.0, -4.0, -2.0, -2.0], lo=[0.0]*5, up=[inf]*5, rlo=[4.0, 0.0, 0.0], rup=[4.0, 0.0, 0.0],
                                     As=[0, 1, 3, 4, 5, 7], Ai=[0, 0, 2, 1, 1, 1, 2], Av=[1.0, 3.0, 1.0, 1.0, 1.0, -2.0, -1.0],
                                     Qs=[0, 3, 6, 9, 11, 12], Qi=[0, 1, 3, 1, 2, 3, 2, 3, 4, 3, 4, 4], Qv=[4.0, -1.0, 1.0, 8.0, -2.0, 3.0, 9.0, -3.0, 2.0, 6.0, -4.0, 5.0],
                                     sense=1, offset=0.0, reg=1e-7)
models["qptestnw"] = dict(n=2, m=3, c=[-2.0, -5.0], lo=[0.0]*2, up=[inf]*2, rlo=[-2.0, -6.0, -2.0], rup=[inf]*3,
                          As=[0, 3, 6], Ai=[0, 1, 2, 0, 1, 2], Av=[1.0, -1.0, -1.0, -2.0, -2.0, 2.0],
                          Qs=[0, 1, 2], Qi=[0, 1], Qv=[2.0, 2.0], sense=1, offset=0.0, reg=0.0)
models["qpunbounded"] = dict(n=2, m=0, c=[1.0, 0.0], lo=[0.0, 0.0], up=[inf, 40.0], rlo=[], rup=[], As=[0, 0, 0], Ai=[], Av=[],
                             Qs=[0, 1, 2], Qi=[0, 1], Qv=[0.0, -1.0], sense=-1, offset=0.0, reg=1e-7)
models["qpinfeasible"] = dict(n=2, m=1, c=[1.0, 0.0], lo=[0.0, 0.0], up=[10.0, 10.0], rlo=[42.0], rup=[inf], As=[0, 1, 2], Ai=[0, 0], Av=[1.0, 1.0],
                              Qs=[0, 1, 2], Qi=[0, 1], Qv=[0.0, -1.0], sense=-1, offset=0.0, reg=1e-7)

def make_lp(d, zero_cost=False):
    lp = highspy.HighsLp()
    lp.num_col_ = d["n"]; lp.num_row_ = d["m"]
    lp.col_cost_ = [0.0]*d["n"] if zero_cost else d["c"]
    lp.col_lower_ = d["lo"]; lp.col_upper_ = d["up"]
    lp.row_lower_ = d["rlo"]; lp.row_upper_ = d["rup"]
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = d["As"]; lp.a_matrix_.index_ = d["Ai"]; lp.a_matrix_.value_ = d["Av"]
    lp.offset_ = d["offset"]
    lp.sense_ = highspy.ObjSense.kMaximize if d["sense"] == -1 else highspy.ObjSense.kMinimize
    return lp

out = []
for name, d in models.items():
    model = highspy.HighsModel()
    model.lp_ = make_lp(d)
    hess = highspy.HighsHessian()
    hess.dim_ = d["n"]; hess.format_ = highspy.HessianFormat.kTriangular
    hess.start_ = d["Qs"]; hess.index_ = d["Qi"]; hess.value_ = d["Qv"]
    model.hessian_ = hess
    h = highspy.Highs(); h.setOptionValue("output_flag", False)
    h.setOptionValue("qp_regularization_value", d["reg"])
    h.setOptionValue("presolve", "off")
    h.passModel(model)
    status = h.run()
    ms = h.getModelStatus()
    sol = h.getSolution()
    info = h.getInfo()
    line = f'  {name} = {{ run_status = {int(status)}, model_status = {int(ms)}, objective = {fmt(info.objective_function_value)}, col_value = {lv(list(sol.col_value))}, row_value = {lv(list(sol.row_value))}, qp_iterations = {info.qp_iteration_count}'
    if d["m"] > 0:
        # phase 1 as computeStartingPointHighs does it
        p = highspy.Highs(); p.setOptionValue("output_flag", False); p.setOptionValue("presolve", "on")
        p.passModel(make_lp(d, zero_cost=True))
        p.run()
        b = p.getBasis(); s = p.getSolution()
        line += f', phase1_status = {int(p.getModelStatus())}, phase1_col_status = {lv([int(x) for x in b.col_status])}, phase1_row_status = {lv([int(x) for x in b.row_status])}, phase1_col_value = {lv(list(s.col_value))}, phase1_row_value = {lv(list(s.row_value))}'
    out.append(line + " },")
print("\n".join(out))
