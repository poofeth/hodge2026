#!/usr/bin/env python3
"""make_receipt.py: the summary receipt receipts/wave3e_multiatom_and_qlift_receipt.json.

Collects the recorded results of every part of the thread, the verdicts of the last quick and full
verifier runs, and SHA-256 digests of the data, the scripts and the C++ sources, so that the
receipt pins the exact artefacts the report describes.  Paths are relative to the thread folder.
"""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def load(name):
    path = DATA / f"{name}.json"
    return json.loads(path.read_text()) if path.exists() else None


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pencil_row(tag, rec_name):
    rec = load(rec_name)
    if rec is None:
        return None
    return {"fixture": tag, "status": rec.get("status"), "hessian_rank": rec.get("hessian_rank"),
            "nprime_dim": rec.get("nprime_dim"), "block_dims": rec.get("block_dims"),
            "kernel": rec.get("kernel"), "matched": (rec.get("score") or {}).get("matched"),
            "bijection": (rec.get("score") or {}).get("bijection"),
            "filter": rec.get("filter"), "wall_seconds": rec.get("wall_seconds")}


def main():
    out = {"thread": ROOT.name, "date": "2027-01-02", "model": "Claude Opus 5.6",
           "fields": {"multi_atom": 251, "lift_primes": [65521, 65519, 65497],
                      "lift_check_prime": 65479}}
    fixtures = {}
    for tag in ("inc17_cycle", "inc18_hub3", "inc19_hub6", "inc20_bilin", "inc21_bilin8",
                "inc22_alpha", "inc22b_alpha", "pfaff_single", "pfaff_plane"):
        inst = load(tag)
        if inst is None:
            continue
        m = inst["meta"]
        fixtures[tag] = {k: m.get(k) for k in (
            "planes", "atoms", "incidences", "predicted_codim6", "measured_codim6",
            "common_degree6_dim", "hessian_rank", "atom_class_rank", "triple_points",
            "codim_IZ6_pfaffian", "single_atom_ranks", "pfaffian_ratio", "containment")
            if m.get(k) is not None}
    out["fixtures"] = fixtures
    out["task1_pencil"] = [r for r in (
        pencil_row(t, f"{t}_w3e_pencil") for t in ("inc17_cycle", "inc18_hub3", "inc19_hub6",
                                                  "inc20_bilin", "inc21_bilin8")) if r]
    out["task1_nonadditive_deg1"] = [r for r in (
        pencil_row(t, f"{t}_w3e_deg1_g40") for t in ("inc22_alpha", "inc22b_alpha")) if r]
    split = load("inc22_alpha_w3e_pencil")
    if split:
        out["task1_pencil_on_inc22_alpha"] = {"status": split.get("status"),
                                             "nprime_dim": split.get("nprime_dim")}
    out["task1_alpha_law"] = load("w3e_alpha_waste")
    out["task1_inc23_obstruction"] = load("w3e_inc23_obstruction")
    out["task1_sequential_bound"] = {str(k): {"needed": 28 * k - 461, **{
        f"max_{d}": sum(min(i, d) for i in range(k)) for d in (7, 8, 9)}} for k in (20, 21, 22, 23)}
    out["task2_phase_law"] = load("w3e_phase_law")
    out["task2_cliff_inc20_bilin"] = load("inc20_bilin_w3e_cliff")
    lll = load("qk122_lll")
    if lll:
        m = lll["meta"]
        out["task3_lll_fixture"] = {k: m.get(k) for k in (
            "seed", "rref_height_bits", "rref_primes", "saturation", "lll_max_entries",
            "product_part_dim", "chosen_lll_index", "F_max_abs_coeff", "F_coeff_bits", "F_terms",
            "product_members_smooth_at_251", "smooth_primes", "weights_planted",
            "P_target_coeff_bits")}
    ql = load("qk122_lll_w3e_qlift")
    if ql:
        out["task3_qlift"] = {k: ql.get(k) for k in (
            "status", "primes", "check_prime", "labels_agree_across_primes",
            "check_prime_agrees_all", "mf_identity_over_Q", "weights_over_Q",
            "weights_equal_planted", "class_identity_over_Q", "kernel_acceptance",
            "recovered_nets_equal_planted_as_sets", "wall_seconds")}
    out["task4_pfaffian_blind_two_atom"] = pencil_row("pfaff_plane", "pfaff_plane_w3e_pencil")
    out["task4_pfaffian_graded"] = load("w3e_pfaffian_graded")
    out["closed_form_correction_measured"] = load("w3e_ci_rank_check")
    out["rank_filter_inside_nprime_K4"] = load("inc20_bilin_w3e_cliff_rankfilter")
    for mode in ("quick", "full"):
        path = ROOT / "receipts" / f"verify_{mode}_last_run.json"
        if path.exists():
            v = json.loads(path.read_text())
            out[f"verifier_{mode}"] = {"checks": v["checks"], "passed": v["passed"],
                                       "seconds": v["seconds"],
                                       "verdicts": [{"name": r["name"], "tag": r["tag"],
                                                     "ok": r["ok"], "seconds": r["seconds"]}
                                                    for r in v["results"]]}
    digests = {}
    for sub in ("data", "scripts", "src"):
        for path in sorted((ROOT / sub).glob("*")):
            if path.is_file() and path.suffix in (".json", ".py", ".cpp"):
                digests[f"{sub}/{path.name}"] = sha(path)
    for name in ("verify_wave3e_multiatom_and_qlift.py", "REPORT.md"):
        if (ROOT / name).exists():
            digests[name] = sha(ROOT / name)
    out["sha256"] = digests
    (ROOT / "receipts").mkdir(exist_ok=True)
    (ROOT / "receipts" / "wave3e_multiatom_and_qlift_receipt.json").write_text(
        json.dumps(out, default=str, indent=1))
    print("receipt written with", len(digests), "digests")


if __name__ == "__main__":
    main()
