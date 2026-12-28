#!/usr/bin/env python3
"""28-case real math, physics, code, and manifest tamper suite for PC-1993.

Each test clones the repository into a temporary directory, injects a realistic
mathematical, physical, code, or integrity corruption, and verifies that the
corresponding verification script rejects it (nonzero exit code).

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions remain active.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

import json
import pathlib
import shutil
import subprocess
import sys
import tempfile


def run_cmd(cmd: list, cwd: pathlib.Path, env_extra=None) -> int:
    import os
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env_extra:
        env.update(env_extra)
    p = subprocess.run(cmd, cwd=str(cwd), env=env, capture_output=True, text=True)
    return p.returncode


def main() -> None:
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    cases = []

    def clone_to(tmp: pathlib.Path) -> pathlib.Path:
        dst = tmp / "repo"
        shutil.copytree(
            repo_root,
            dst,
            ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "*.pyo"),
        )
        return dst

    def test_case(name: str, mutate_fn, cmd: list) -> None:
        with tempfile.TemporaryDirectory() as td:
            dst = clone_to(pathlib.Path(td))
            mutate_fn(dst)
            rc = run_cmd(cmd, dst)
            assert rc != 0, f"Tamper test NOT rejected: {name} (exit=0)"
            cases.append(name)

    def edit_json(path: pathlib.Path, fn) -> None:
        d = json.loads(path.read_text(encoding="utf-8"))
        fn(d)
        path.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    def edit_text(path: pathlib.Path, old: str, new: str) -> None:
        t = path.read_text(encoding="utf-8")
        assert old in t, f"Target string not found in {path}: {old!r}"
        path.write_text(t.replace(old, new, 1), encoding="utf-8")

    py = sys.executable

    # Manifest integrity tampers (5 cases)
    test_case("M01_manifest_corrupt_sha256",
              lambda r: edit_json(r / "manifest.json", lambda d: d["files"]["README.md"].__setitem__("sha256", "0" * 64)),
              [py, "-B", "src/build_manifest.py", "--verify"])
    test_case("M02_manifest_extra_file",
              lambda r: (r / "data" / "sneaky.json").write_text("{}\n", encoding="utf-8"),
              [py, "-B", "src/build_manifest.py", "--verify"])
    test_case("M03_manifest_missing_file",
              lambda r: (r / "data" / "symbolic_proofs.json").unlink(),
              [py, "-B", "src/build_manifest.py", "--verify"])
    test_case("M04_manifest_bad_file_count",
              lambda r: edit_json(r / "manifest.json", lambda d: d.__setitem__("file_count", d["file_count"] + 1)),
              [py, "-B", "src/build_manifest.py", "--verify"])
    test_case("M05_manifest_tampered_license_byte",
              lambda r: (r / "LICENSE").write_text((r / "LICENSE").read_text(encoding="utf-8") + " ", encoding="utf-8"),
              [py, "-B", "src/build_manifest.py", "--verify"])

    # SymPy symbolic math tampers (5 cases)
    test_case("S01_sym_omega1_c00_wrong",
              lambda r: edit_json(r / "data" / "symbolic_proofs.json", lambda d: d["checks"][9]["detail"]["terms"]["c0_c0"].__setitem__("exact", "1/3")),
              [py, "-B", "src/exact_symbolic_proofs.py", "--verify"])
    test_case("S02_sym_mjm_power_corr_code_flip",
              lambda r: edit_text(r / "src/exact_symbolic_proofs.py", "1 - 6 * mh**4 - 8 * mh**6", "1 - 2 * mh**2 - 6 * mh**4"),
              [py, "-B", "src/exact_symbolic_proofs.py", "--verify"])
    test_case("S03_sym_s10_sign_bug",
              lambda r: edit_text(r / "src/exact_symbolic_proofs.py", "CF * (sp.pi**2 / 3 - 16 * sp.pi**2 / 12)", "CF * (sp.pi**2 / 3 + 16 * sp.pi**2 / 12)"),
              [py, "-B", "src/exact_symbolic_proofs.py", "--verify"])
    test_case("S04_sym_decoupling_c2_wrong",
              lambda r: edit_text(r / "src/exact_symbolic_proofs.py", "c2_dec = sp.Rational(11, 72)", "c2_dec = sp.Rational(13, 72)"),
              [py, "-B", "src/exact_symbolic_proofs.py", "--verify"])
    test_case("S05_sym_hqet_hyperfine_factor_wrong",
              lambda r: edit_text(r / "src/exact_symbolic_proofs.py", "(mBs_hqet - mB_hqet) - 2 * lam2b / mb", "(mBs_hqet - mB_hqet) - 4 * lam2b / mb"),
              [py, "-B", "src/exact_symbolic_proofs.py", "--verify"])

    # 80-dps mpmath / 50-digit Arb mass-scheme tampers (10 cases)
    test_case("A01_mass_N12_nl5_corrupted",
              lambda r: edit_json(r / "data" / "mass_scheme_results.json", lambda d: d["renormalon_sum_rule_1704_01580"]["5"]["O4"].__setitem__("mid", 0.777)),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A02_mass_mbar_run1_corrupted",
              lambda r: edit_json(r / "data" / "mass_scheme_results.json", lambda d: d["pc1993_mass_scheme_translations"][3].__setitem__("m_bar_t_GeV", 170.0)),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A03_mass_beta0_wrong_nf_coeff",
              lambda r: edit_text(r / "src/arb_mass_schemes.py", "b0 = mp.mpf(11) - mp.mpf(2) / 3 * n", "b0 = mp.mpf(11) - mp.mpf(1) / 3 * n"),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A04_mass_a1_wrong",
              lambda r: edit_text(r / "src/arb_mass_schemes.py", "zm1 = -CF", "zm1 = -2 * CF"),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A05_mass_m1s_wrong_c10",
              lambda r: edit_text(r / "src/arb_mass_schemes.py", '"c10": mp.mpf("-2.09440")', '"c10": mp.mpf("-1.09440")'),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A06_cms_fsr_misclassified_as_recoil",
              lambda r: edit_json(r / "data" / "mass_scheme_results.json", lambda d: (d["pc1993_mass_scheme_translations"][5]["step_A_MSR_calibration"].__setitem__("fsr_theory_GeV", 0.0), d["pc1993_mass_scheme_translations"][5]["step_A_MSR_calibration"].__setitem__("recoil_variation_GeV", 0.11))),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A07_pp_0p5_question_prematurely_closed",
              lambda r: edit_json(r / "data" / "mass_scheme_results.json", lambda d: d["pc1993_mass_scheme_translations"][3]["combined_MC_to_MSbar"].__setitem__("question_below_0p5_GeV", "NO")),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A08_pp_unconditional_flag_corrupted",
              lambda r: edit_json(r / "data" / "mass_scheme_results.json", lambda d: d["pc1993_mass_scheme_translations"][3].__setitem__("conditional_on_assumed_ee_offset", False)),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A09_atlas_pp_softdrop_offset_corrupted",
              lambda r: edit_json(r / "data" / "mass_scheme_results.json", lambda d: d["atlas_pp_softdrop_2021_034_calibration"].__setitem__("offset_GeV", 0.03)),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("A10_atlas_pp_table1_down_corrupted",
              lambda r: edit_json(r / "data" / "mass_scheme_results.json", lambda d: d["atlas_pp_softdrop_2021_034_calibration"]["table1_breakdown_MeV"].__setitem__("total_dn_pub_MeV", 250.0)),
              [py, "-B", "src/arb_mass_schemes.py", "--verify"])

    # Archive audit tampers (3 cases)
    test_case("L01_archive_row_count_wrong",
              lambda r: edit_json(r / "data" / "legacy_archive_summary.json", lambda d: d.__setitem__("total_rows", 16384)),
              [py, "-B", "src/audit_archive.py", "--verify"])
    test_case("L02_archive_baseline_bias_zeroed",
              lambda r: edit_json(r / "data" / "legacy_archive_summary.json", lambda d: d["tasks"][0].__setitem__("a_mean_GeV", 0.0)),
              [py, "-B", "src/audit_archive.py", "--verify"])
    test_case("L03_archive_neg_baseline_altered",
              lambda r: edit_json(r / "data" / "legacy_archive_summary.json", lambda d: d.__setitem__("total_neg_baseline_rows", 0)),
              [py, "-B", "src/audit_archive.py", "--verify"])

    # Primary-source audit tampers (2 cases)
    test_case("P01_audit_hide_discrepancy",
              lambda r: edit_json(r / "data" / "primary_source_audit.json", lambda d: d.__setitem__("discrepancy_ids", [])),
              [py, "-B", "src/audit_primary_sources.py", "--verify"])
    test_case("P02_audit_fake_pass_count",
              lambda r: edit_json(r / "data" / "primary_source_audit.json", lambda d: d.__setitem__("checked_by_calculation_passing", 13)),
              [py, "-B", "src/audit_primary_sources.py", "--verify"])

    # C++17 & python3 -O / PYTHONOPTIMIZE refusal tampers (3 cases)
    test_case("C01_cpp17_zeta3_corrupted",
              lambda r: edit_text(r / "src/top_mass_crosscheck.cpp", "kZeta3 = 1.202056903159594285399738161511449991", "kZeta3 = 1.250000000000000000000000000000000000"),
              ["bash", "-c", f"g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/top_mass_crosscheck.cpp -o src/top_mass_crosscheck && {py} -B src/arb_mass_schemes.py --verify"])
    test_case("O01_python_O_must_refuse",
              lambda r: None,
              [py, "-O", "-B", "src/arb_mass_schemes.py", "--verify"])
    test_case("O02_pythonoptimize_must_refuse",
              lambda r: None,
              ["env", "PYTHONOPTIMIZE=1", py, "-B", "src/arb_mass_schemes.py", "--verify"])

    print(f"TAMPER_TESTS_REJECTED={len(cases)}/{len(cases)}")


if __name__ == "__main__":
    main()
