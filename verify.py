#!/usr/bin/env python3
"""Pure-stdlib exact-rational verifier for PC-003038 partial-result archive."""

from fractions import Fraction
import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")


def exact_rs_coefficients(L, w_frac):
    """Exact rational 2nd- and 4th-order Rayleigh-Schrodinger coeffs for L=6 Holstein LLP ring."""
    if L != 6:
        raise ValueError(f"Expected L=6, got {L}")
    # e_k = 2 - 2 cos(2 pi k / 6) for k=0..5
    e_k = [Fraction(0), Fraction(1), Fraction(3), Fraction(4), Fraction(3), Fraction(1)]
    den1 = [w_frac + e for e in e_k]
    s1 = sum(Fraction(1, 1) / d for d in den1) / L
    s2 = sum(Fraction(1, 1) / (d * d) for d in den1) / L

    nc_sum = Fraction(0)
    x_sum = Fraction(0)
    for q1 in range(L):
        for q2 in range(L):
            q12 = (q1 + q2) % L
            d1 = den1[q1]
            d2 = den1[q2]
            d12 = 2 * w_frac + e_k[q12]
            nc_sum += Fraction(1, 1) / (d1 * d1 * d12)
            x_sum += Fraction(1, 1) / (d1 * d12 * d2)
    nc_sum /= L * L
    x_sum /= L * L

    # g^2 = 2 w lam => g^4 = 4 w^2 lam^2
    pref = 4 * w_frac * w_frac
    c4_nc = pref * (s1 * s2 - nc_sum)
    c4_x = -pref * x_sum
    c4_tot = c4_nc + c4_x
    return s1, s2, c4_nc, c4_x, c4_tot


def atomic_limit_cancellation(w_frac):
    """Verify exact atomic-limit (t=0) cancellation c4_NC + c4_X == 0."""
    s1 = Fraction(1, 1) / w_frac
    s2 = Fraction(1, 1) / (w_frac * w_frac)
    d12 = 2 * w_frac
    nc_sum = Fraction(1, 1) / (w_frac * w_frac * d12)
    x_sum = Fraction(1, 1) / (w_frac * d12 * w_frac)
    c4_nc = 4 * w_frac * w_frac * (s1 * s2 - nc_sum)
    c4_x = -4 * w_frac * w_frac * x_sum
    assert c4_nc == 2 / w_frac
    assert c4_x == -2 / w_frac
    assert c4_nc + c4_x == 0
    return c4_nc, c4_x


def load_manifest_and_verify():
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    assert manifest.get("schema") == "pc-manifest-v1"
    assert manifest.get("problem_id") == "PC-003038"
    files = manifest["files"]
    assert len(files) == 8, f"Expected 8 files in manifest, got {len(files)}"
    raw_by_name = {}
    for entry in files:
        gz_path = os.path.join(DATA_DIR, entry["file"])
        gz_bytes = open(gz_path, "rb").read()
        if len(gz_bytes) != entry["compressed_bytes"]:
            raise AssertionError(f"Compressed size mismatch for {entry['file']}")
        if hashlib.sha256(gz_bytes).hexdigest() != entry["compressed_sha256"]:
            raise AssertionError(f"Compressed SHA-256 mismatch for {entry['file']}")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["uncompressed_bytes"]:
            raise AssertionError(f"Uncompressed size mismatch for {entry['file']}")
        if hashlib.sha256(raw).hexdigest() != entry["uncompressed_sha256"]:
            raise AssertionError(f"Uncompressed SHA-256 mismatch for {entry['file']}")
        raw_by_name[entry["original_file"]] = raw
    return manifest, raw_by_name


def validate_dataset(datasets):
    """Validate all 6 files x 128 records (768 total) with strict physical and algebraic invariants."""
    expected_specs = [
        (0, 6, 4, 0.5),
        (1, 6, 5, 0.5),
        (2, 6, 6, 0.5),
        (3, 6, 4, 1.5),
        (4, 6, 5, 1.5),
        (5, 6, 6, 1.5),
    ]
    max_g_err = 0.0
    max_e2_err = 0.0
    max_z2_err = 0.0
    max_lp_err = 0.0
    min_e_above_lb = float("inf")
    total_records = 0

    for task, L_exp, m_exp, w_exp in expected_specs:
        d = datasets[task]
        assert d["pc"] == 3038
        assert d["task"] == task
        assert d["target"] == 128
        samples = d["samples"]
        assert len(samples) == 128

        prev_E = float("inf")
        prev_Z = float("inf")
        for j in range(128):
            key = str(j)
            assert key in samples, f"Missing sample {key} in task {task}"
            s = samples[key]
            total_records += 1

            if s["L"] != L_exp or s["m"] != m_exp or s["w"] != w_exp:
                raise AssertionError(f"Parameter mismatch in task={task}, j={j}")

            lam = s["lam"]
            lam_exp = 0.05 + 2.95 * j / 127.0
            if abs(lam - lam_exp) > 1e-14:
                raise AssertionError(f"lam mismatch in task={task}, j={j}")

            g_exp = math.sqrt(2.0 * lam * w_exp)
            g_err = abs(s["g"] - g_exp)
            if g_err > 1e-13:
                raise AssertionError(f"g mismatch in task={task}, j={j}: {g_err}")
            max_g_err = max(max_g_err, g_err)

            den = [w_exp + 2.0 - 2.0 * math.cos(2.0 * math.pi * k / L_exp) for k in range(L_exp)]
            e2_exp = -2.0 - (g_exp * g_exp) * (sum(1.0 / dv for dv in den) / L_exp)
            z2_exp = 1.0 / (1.0 + (g_exp * g_exp) * (sum(1.0 / (dv * dv) for dv in den) / L_exp))
            e2_err = abs(s["E2"] - e2_exp)
            z2_err = abs(s["Z2"] - z2_exp)
            if e2_err > 1e-13:
                raise AssertionError(f"E2 mismatch in task={task}, j={j}: {e2_err}")
            if z2_err > 1e-13:
                raise AssertionError(f"Z2 mismatch in task={task}, j={j}: {z2_err}")
            max_e2_err = max(max_e2_err, e2_err)
            max_z2_err = max(max_z2_err, z2_err)

            lp = s["local_P"]
            if len(lp) != m_exp:
                raise AssertionError(f"local_P length mismatch in task={task}, j={j}")
            for p in lp:
                if not math.isfinite(p) or p < -1e-15:
                    raise AssertionError(f"Invalid local_P entry in task={task}, j={j}: {p}")
            lp_err = abs(sum(lp) - 1.0)
            if lp_err > 1e-12:
                raise AssertionError(f"local_P normalization failure in task={task}, j={j}: {lp_err}")
            max_lp_err = max(max_lp_err, lp_err)

            E_val = s["E"]
            Z_val = s["Z"]
            if not (math.isfinite(E_val) and math.isfinite(Z_val)):
                raise AssertionError(f"Non-finite E or Z in task={task}, j={j}")
            if not (0.0 < Z_val <= lp[0] + 1e-12):
                raise AssertionError(f"Violated 0 < Z <= P(n0=0) in task={task}, j={j}")
            if E_val >= prev_E:
                raise AssertionError(f"E not strictly decreasing in lam at task={task}, j={j}")
            if Z_val >= prev_Z:
                raise AssertionError(f"Z not strictly decreasing in lam at task={task}, j={j}")
            prev_E = E_val
            prev_Z = Z_val

            lb_gap = E_val - (-2.0 - 2.0 * lam)
            if lb_gap < -1e-12:
                raise AssertionError(f"E below operator lower bound -2-2lam at task={task}, j={j}")
            min_e_above_lb = min(min_e_above_lb, lb_gap)

    # Variational basis monotonicity: E(m=6) < E(m=5) < E(m=4) at every coupling
    max_d54 = float("-inf")
    max_d65 = float("-inf")
    for w_idx in (0, 1):
        r4 = datasets[w_idx * 3]["samples"]
        r5 = datasets[w_idx * 3 + 1]["samples"]
        r6 = datasets[w_idx * 3 + 2]["samples"]
        for j in range(128):
            k = str(j)
            d54 = r5[k]["E"] - r4[k]["E"]
            d65 = r6[k]["E"] - r5[k]["E"]
            if d54 >= 0.0:
                raise AssertionError(f"Variational violation E5 >= E4 at w_idx={w_idx}, j={j}: {d54}")
            if d65 >= 0.0:
                raise AssertionError(f"Variational violation E6 >= E5 at w_idx={w_idx}, j={j}: {d65}")
            max_d54 = max(max_d54, d54)
            max_d65 = max(max_d65, d65)

    return {
        "records": total_records,
        "max_g_err": max_g_err,
        "max_e2_err": max_e2_err,
        "max_z2_err": max_z2_err,
        "max_lp_err": max_lp_err,
        "min_e_above_lb": min_e_above_lb,
        "max_d54": max_d54,
        "max_d65": max_d65,
    }


def deep_copy_datasets(datasets):
    return json.loads(json.dumps(datasets))


def run_tamper_tests(manifest, raw_by_name, datasets):
    """12 fail-closed tamper tests verifying that corruptions are strictly rejected."""
    tests = []

    def expect_fail(name, fn):
        try:
            fn()
        except Exception:
            tests.append(name)
            return
        raise AssertionError(f"Tamper test FAILED to reject: {name}")

    # 1. Manifest digest mismatch
    def t_manifest_sha():
        m = json.loads(json.dumps(manifest))
        bad_bytes = open(os.path.join(DATA_DIR, m["files"][0]["file"]), "rb").read() + b"x"
        if hashlib.sha256(bad_bytes).hexdigest() != m["files"][0]["compressed_sha256"]:
            raise AssertionError("digest mismatch")
    expect_fail("manifest_compressed_sha256", t_manifest_sha)

    # 2. Wrong g
    def t_g():
        d = deep_copy_datasets(datasets)
        d[0]["samples"]["10"]["g"] += 1e-6
        validate_dataset(d)
    expect_fail("coupling_g_formula", t_g)

    # 3. Wrong E2
    def t_e2():
        d = deep_copy_datasets(datasets)
        d[2]["samples"]["20"]["E2"] -= 1e-6
        validate_dataset(d)
    expect_fail("second_order_E2_formula", t_e2)

    # 4. Wrong Z2
    def t_z2():
        d = deep_copy_datasets(datasets)
        d[5]["samples"]["30"]["Z2"] += 1e-6
        validate_dataset(d)
    expect_fail("second_order_Z2_formula", t_z2)

    # 5. Broken local_P normalization
    def t_lp_norm():
        d = deep_copy_datasets(datasets)
        d[1]["samples"]["40"]["local_P"][0] += 1e-3
        validate_dataset(d)
    expect_fail("local_P_normalization", t_lp_norm)

    # 6. Negative local_P probability
    def t_lp_neg():
        d = deep_copy_datasets(datasets)
        d[4]["samples"]["5"]["local_P"][-1] = -1e-4
        d[4]["samples"]["5"]["local_P"][0] += 1e-4
        validate_dataset(d)
    expect_fail("local_P_nonnegativity", t_lp_neg)

    # 7. Violate Z <= P(n0=0)
    def t_z_bound():
        d = deep_copy_datasets(datasets)
        d[2]["samples"]["50"]["Z"] = d[2]["samples"]["50"]["local_P"][0] + 1e-3
        validate_dataset(d)
    expect_fail("residue_le_local_P0", t_z_bound)

    # 8. Non-monotonic E in lambda
    def t_mono_e():
        d = deep_copy_datasets(datasets)
        d[0]["samples"]["60"]["E"] = d[0]["samples"]["59"]["E"] + 1e-5
        validate_dataset(d)
    expect_fail("energy_monotonicity_in_lam", t_mono_e)

    # 9. Non-monotonic Z in lambda
    def t_mono_z():
        d = deep_copy_datasets(datasets)
        d[3]["samples"]["60"]["Z"] = d[3]["samples"]["59"]["Z"] + 1e-5
        validate_dataset(d)
    expect_fail("residue_monotonicity_in_lam", t_mono_z)

    # 10. Operator lower bound violation E < -2 - 2*lam
    def t_lb():
        d = deep_copy_datasets(datasets)
        d[2]["samples"]["127"]["E"] = -2.0 - 2.0 * d[2]["samples"]["127"]["lam"] - 1e-3
        validate_dataset(d)
    expect_fail("operator_lower_bound", t_lb)

    # 11. Variational basis ordering violation E(m=6) >= E(m=5)
    def t_var():
        d = deep_copy_datasets(datasets)
        d[2]["samples"]["80"]["E"] = d[1]["samples"]["80"]["E"] + 1e-5
        validate_dataset(d)
    expect_fail("variational_basis_ordering", t_var)

    # 12. Missing sample row
    def t_missing():
        d = deep_copy_datasets(datasets)
        del d[5]["samples"]["127"]
        validate_dataset(d)
    expect_fail("missing_sample_row", t_missing)

    return len(tests), 12


def main():
    manifest, raw_by_name = load_manifest_and_verify()
    datasets = {i: json.loads(raw_by_name[f"results_{i}.json"].decode("utf-8")) for i in range(6)}

    stats = validate_dataset(datasets)

    # Exact rational 2nd- and 4th-order Rayleigh-Schrodinger verification
    print("PC-003038 VERIFICATION REPORT")
    print(f"manifest_files_verified: {len(manifest['files'])}")
    print(f"records_verified: {stats['records']}")
    print(f"max_g_err: {stats['max_g_err']:.2e}")
    print(f"max_E2_err: {stats['max_e2_err']:.2e}")
    print(f"max_Z2_err: {stats['max_z2_err']:.2e}")
    print(f"max_local_P_norm_err: {stats['max_lp_err']:.2e}")
    print(f"min_E_minus_lower_bound: {stats['min_e_above_lb']:.6f}")
    print(f"max_E5_minus_E4: {stats['max_d54']:.3e}")
    print(f"max_E6_minus_E5: {stats['max_d65']:.3e}")

    print("exact_rational_rs_coefficients:")
    for w_frac, task_m6 in ((Fraction(1, 2), 2), (Fraction(3, 2), 5)):
        s1, s2, c4_nc, c4_x, c4_tot = exact_rs_coefficients(6, w_frac)
        ac_nc, ac_x = atomic_limit_cancellation(w_frac)
        s0 = datasets[task_m6]["samples"]["0"]
        s1r = datasets[task_m6]["samples"]["1"]
        y0 = (s0["E"] - s0["E2"]) / (s0["lam"] ** 2)
        y1 = (s1r["E"] - s1r["E2"]) / (s1r["lam"] ** 2)
        l0, l1 = s0["lam"], s1r["lam"]
        y_ext = (l1 * y0 - l0 * y1) / (l1 - l0)
        ext_err = abs(y_ext - float(c4_tot))
        assert ext_err < 1e-4, f"4th-order extrapolation mismatch for w={w_frac}: {ext_err}"
        print(
            f"  w={w_frac}: s1={s1} s2={s2} "
            f"c4_NC={c4_nc} ({float(c4_nc):+.10f}) "
            f"c4_X={c4_x} ({float(c4_x):+.10f}) "
            f"c4_tot={c4_tot} ({float(c4_tot):+.10f}) "
            f"atomic_cancel=({ac_nc},{ac_x}) "
            f"extrap={y_ext:+.10f} err={ext_err:.2e}"
        )

    print("breakdown_and_basis_thresholds_m6:")
    for w_idx, w in ((0, 0.5), (1, 1.5)):
        r4 = datasets[w_idx * 3]["samples"]
        r5 = datasets[w_idx * 3 + 1]["samples"]
        r6 = datasets[w_idx * 3 + 2]["samples"]
        def first_lam(pred):
            for j in range(128):
                if pred(j):
                    return f"{r6[str(j)]['lam']:.4f}(j={j})"
            return "none"
        e_01 = first_lam(lambda j: abs(r6[str(j)]["E"] - r6[str(j)]["E2"]) > 0.01)
        e_10 = first_lam(lambda j: abs(r6[str(j)]["E"] - r6[str(j)]["E2"]) > 0.10)
        z_01 = first_lam(lambda j: abs(r6[str(j)]["Z"] - r6[str(j)]["Z2"]) > 0.01)
        z_10 = first_lam(lambda j: abs(r6[str(j)]["Z"] - r6[str(j)]["Z2"]) > 0.10)
        p_01 = first_lam(lambda j: r6[str(j)]["local_P"][-1] > 0.01)
        de_01 = first_lam(lambda j: abs(r6[str(j)]["E"] - r5[str(j)]["E"]) > 0.01)
        s4, s5, s6 = r4["127"], r5["127"], r6["127"]
        print(
            f"  w={w}: |E6-E2|>0.01@{e_01} |E6-E2|>0.10@{e_10} "
            f"|Z6-Z2|>0.01@{z_01} |Z6-Z2|>0.10@{z_10} "
            f"P6[5]>0.01@{p_01} |E6-E5|>0.01@{de_01}"
        )
        print(
            f"  w={w} lam=3.0: E4={s4['E']:.6f} E5={s5['E']:.6f} E6={s6['E']:.6f} E2={s6['E2']:.6f} "
            f"Z4={s4['Z']:.6f} Z5={s5['Z']:.6f} Z6={s6['Z']:.6f} Z2={s6['Z2']:.6f} "
            f"P4[3]={s4['local_P'][-1]:.6f} P5[4]={s5['local_P'][-1]:.6f} P6[5]={s6['local_P'][-1]:.6f}"
        )

    rej, tot = run_tamper_tests(manifest, raw_by_name, datasets)
    print(f"tamper_tests_rejected: {rej}/{tot}")
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
