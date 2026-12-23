"""Read-only numerical checks of exported aggregate results, standard library only."""
import csv
import json
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).parent / "results"


def rows(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def adjust(ps, method):
    order = sorted(range(len(ps)), key=ps.__getitem__)
    out = [0.] * len(ps)
    if method == "holm":
        prev = 0.
        for rank, idx in enumerate(order):
            prev = max(prev, min(1., ps[idx] * (len(ps)-rank)))
            out[idx] = prev
    else:
        prev = 1.
        for rank in reversed(range(len(ps))):
            idx = order[rank]
            prev = min(prev, ps[idx] * len(ps)/(rank+1))
            out[idx] = min(1., prev)
    return out


def f_sf(f, d1, d2):
    if d1 == 2:
        return (d2/(d2+2*f))**(d2/2)
    assert d1 == 1
    # F(1,df) equals t(df)^2; integrate the t density using Simpson's rule.
    end = math.sqrt(f)
    n = 20000
    step = end/n
    const = math.exp(math.lgamma((d2+1)/2)-math.lgamma(d2/2))/(math.sqrt(d2*math.pi))
    def density(t):
        return const*(1+t*t/d2)**(-(d2+1)/2)
    integral = (density(0)+density(end)+sum((4 if i%2 else 2)*density(i*step) for i in range(1,n)))*step/3
    return max(0.,1-2*integral)


split = rows("split_reliability.csv")
gates = rows("TECHNICAL_GATES.csv")
split_summary = []
for gate in gates:
    selected = [row for row in split if row["feature"] == gate["feature"]]
    assert len(selected) == 20 and len({row["split"] for row in selected}) == 20
    out = {"feature": gate["feature"], "n_splits": len(selected)}
    for prefix in ["raw", "conditional"]:
        rs = [float(row[prefix+"_r"]) for row in selected]
        sbs = [2*r/(1+r) for r in rs]
        stored = [float(row[prefix+"_SB"]) for row in selected]
        error = max(abs(a-b) for a,b in zip(sbs,stored))
        out[prefix] = {"r_median": statistics.median(rs), "SB_median": statistics.median(sbs), "SB_min": min(sbs), "SB_max": max(sbs), "max_SB_error": error}
        assert error < 1e-12
        assert abs(statistics.median(sbs)-float(gate["median_"+prefix+"_SB"])) < 1e-12
    fraction = float(gate["residual_variance_fraction"])
    assert abs(1-fraction-float(gate["volume_peak_R2"])) < 1e-12
    passed = out["raw"]["SB_median"] >= .6 and out["conditional"]["SB_median"] >= .6 and fraction > .05
    assert passed == (gate["pass_final"] == "True")
    out["pass"] = passed
    split_summary.append(out)

checks = []
shape = [row for row in rows("shape_joint_tests.csv") if row["scenario"] == "primary"]
rcs = [row for row in rows("RCS_tests.csv") if row["scenario"] == "primary" and row["test"] == "nonlinear"]
combined = rows("RCS_nonlinearity_combined12.csv")
for label, group, method, column in [("shape_Holm2",shape,"holm","p_holm2"),("RCS_BH4",rcs,"BH","p_bh_new4"),("RCS_BH12",combined,"BH","p_bh12")]:
    expected = adjust([float(row["p_raw"]) for row in group],method)
    error = max(abs(value-float(row[column])) for row,value in zip(group,expected))
    assert error < 1e-12
    checks.append({"family":label,"n":len(group),"max_error":error,"adjusted":expected})

all_tests = rows("RCS_tests.csv")+rows("shape_joint_tests.csv")
f_error = max(abs(f_sf(float(row["statistic"]),int(row["numerator_df"]),int(row["denominator_df"]))-float(row["p_raw"])) for row in all_tests)
assert f_error < 1e-9

coeff = [row for row in rows("shape_coefficients.csv") if row["term"] == "lskew_z"]
f_by = {(row["outcome"],row["scenario"]):float(row["statistic"]) for row in rows("shape_joint_tests.csv")}
coef_error=max(abs((float(row["estimate"])/float(row["se"]))**2-f_by[(row["outcome"],row["scenario"])]) for row in coeff)
assert coef_error < 1e-12
audit = rows("shape_model_audit.csv")+rows("RCS_model_audit.csv")
assert all(row["rank"] == row["columns"] and int(row["design_df"]) == 32 and int(row["residual_df"]) == 33-int(row["rank"]) for row in audit)
replicate = rows("frozen_M2_replication.csv")
assert all(float(row["max_coef_vcov_difference"]) == 0 and int(row["rank"]) == 22 and int(row["residual_df"]) == 11 for row in replicate)
knots = rows("RCS_knots.csv")
knots_by = {(row["outcome"],row["exposure"],row["scenario"]):row for row in knots}
rcs_coeff = rows("RCS_coefficients.csv")
curve_rows = rows("RCS_curves.csv")
curve_error = 0.
curve_summary = []
def rcs_basis(x,k):
    t=lambda a:max(a,0.)**3
    return (t(x-k[0])-t(x-k[1])*(k[2]-k[0])/(k[2]-k[1])+t(x-k[2])*(k[1]-k[0])/(k[2]-k[1]))/(k[2]-k[0])**2
for key, row in knots_by.items():
    k=[float(row[name]) for name in ["knot10","knot50","knot90"]]
    assert k[0]<k[1]<k[2]
    current=[c for c in curve_rows if (c["outcome"],c["exposure"],c["scenario"])==key]
    assert len(current)==151
    co={c["term"]:float(c["estimate"]) for c in rcs_coeff if (c["outcome"],c["exposure"],c["scenario"])==key}
    for c in current:
        x=float(c["x"])
        predicted=(x-k[1])*co[key[1]]+(rcs_basis(x,k)-rcs_basis(k[1],k))*co["rcs_nonlinear"]
        curve_error=max(curve_error,abs(predicted-float(c["estimate"])))
        assert abs(float(c["reference"])-k[1])<1e-12
    if key[2]=="primary":
        curve_summary.append({"key":key,"at_p05":{s:current[0][s] for s in ["x","estimate","lower_95","upper_95"]},"at_p95":{s:current[-1][s] for s in ["x","estimate","lower_95","upper_95"]}})
assert curve_error<1e-12
for ex in ["daily_mims_z","peak60_mims_z"]:
    a=knots_by[("total_fat",ex,"primary")]
    b=knots_by[("trunk_fat",ex,"primary")]
    assert all(a[name]==b[name] for name in ["knot10","knot50","knot90","support05","support95"])
print(json.dumps({"split_summary":split_summary,"multiplicity_checks":checks,"max_F_p_error":f_error,"max_t_squared_vs_F_error":coef_error,"all_exported_models_full_rank":True,"all_exported_rank_df_consistent":True,"M2_exported_difference_exact_zero":True,"shape_coefficients":coeff,"max_RCS_curve_reconstruction_error":curve_error,"primary_RCS_knots_identical_across_outcomes":True,"primary_curve_endpoint_contrasts":curve_summary},ensure_ascii=False,indent=2))
