#!/usr/bin/env python3
"""w6classes.py: Kapustin-Li classes, normal forms, spans and the residue pairing for planted surfaces on an
x_5-even sextic fourfold X = V(F) over F_p (Wave 3c, Task 2).  Standalone inside this thread directory: uses only
lib/hlib.py, lib/resmf.py and the C++ binaries built from src/.

  ideal_rep(F, gens, p)          exact ideal membership of the sextic F in (gens) with cofactors
  kernel_eval(...)               independent C++ kernel check of an MF block against a target class
  kl_classes / normal_forms      hlab kl, hlab nf
  socle_table(p, F)              the socle functional phi : S_24 -> R(F)_24 = F_p on all degree-24 monomials, from
                                 bin/w6_socle24 (src/hlab.cpp with degree 24 kept; built on demand)
  gram(...)                      residue pairing phi(P_i P_j) of classes given by their normal forms in R(F)_12
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from hlib import (KERNEL, check_mf, mf_block_json, mon_index, monomials, pdeg, pmul, rank_mod, rref, run_hlab,  # noqa: E402
                  to_json_poly, vec_of)

SOCLE_SRC = ROOT / ".build_cache" / "w6_socle24.cpp"
SOCLE_BIN = ROOT / ".build_cache" / "w6_socle24"


def ideal_rep(F, gens, p, deg=6):
    """cofactors v_i with F = sum v_i gens_i, or None if F is not in the ideal (exact linear algebra in degree deg)"""
    cols, labels = [], []
    for i, gi in enumerate(gens):
        d = pdeg(gi)
        for m in monomials(deg - d):
            cols.append(vec_of(pmul(gi, {m: 1}, p), deg, p))
            labels.append((i, m))
    A = np.array(cols, dtype=np.int64).T
    b = vec_of(F, deg, p)
    aug = np.hstack([A, b.reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    nc = A.shape[1]
    if nc in piv:
        return None
    x = np.zeros(nc, dtype=np.int64)
    for i, c in enumerate(piv):
        x[c] = R[i, nc]
    v = [dict() for _ in gens]
    for val, (i, m) in zip(x, labels):
        if val % p:
            v[i][m] = int(val) % p
    return v


def kernel_eval(p, F, A, B, P_target, tag):
    """blind_mf_eval_kernel --eval: checks the block and compares its KL class with P_target mod Jac(F)_12"""
    chal = {"challenges": [{"challenge_id": tag, "p": p, "F_monomials": to_json_poly(F), "P_target_monomials": P_target}]}
    sol = {"blocks": [mf_block_json(A, B)]}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fc, tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fs:
        json.dump(chal, fc)
        json.dump(sol, fs)
        cpath, spath = fc.name, fs.name
    try:
        out = subprocess.run([str(KERNEL), "--eval", cpath, tag, spath], capture_output=True, text=True, timeout=3600)
        try:
            return json.loads(out.stdout)
        except Exception:  # noqa: BLE001
            return {"status": "FAIL", "raw": out.stdout[:500], "err": out.stderr[:500]}
    finally:
        os.unlink(cpath)
        os.unlink(spath)


def kl_classes(p, F, blocks):
    """blocks: dict name -> (A, B).  Returns dict name -> P_KL monomial list (hlab kl)."""
    classes = {}
    for name, (A, B) in blocks.items():
        res = run_hlab("kl", p, {"F_monomials": to_json_poly(F), "blocks": [mf_block_json(A, B)]})
        assert res.get("status") == "OK", res
        classes[name] = res["P_KL_monomials"]
    return classes


def normal_forms(p, F, classes):
    """normal forms in R(F)_12 (hlab nf).  Returns (basis12, dict name -> np vector, x5-even indices, x5-odd indices)"""
    names = list(classes)
    nf = run_hlab("nf", p, {"F_monomials": to_json_poly(F), "maxdeg": 18, "polys": [{"deg": 12, "monomials": classes[n]} for n in names]})
    assert nf.get("status") == "OK", nf
    basis12 = [tuple(m) for m in nf["basis"]["12"]]
    vecs = {n: np.array(x, dtype=np.int64) for n, x in zip(names, nf["nf"])}
    even_idx = [i for i, m in enumerate(basis12) if m[5] % 2 == 0]
    odd_idx = [i for i, m in enumerate(basis12) if m[5] % 2 == 1]
    return basis12, vecs, even_idx, odd_idx


def span_rank(vecs, names, p):
    if not names:
        return 0
    return int(rank_mod(np.array([vecs[n] for n in names], dtype=np.int64), p))


# ---------------------------------------------------------------------------------------------------------
# socle functional in degree 24 and the residue pairing
# ---------------------------------------------------------------------------------------------------------
def ensure_socle_bin():
    """bin/w6_socle24 = src/hlab.cpp with degree 24 kept and a `socle` mode that dumps the degree-24 normal form
    column.  src/w6_socle24.cpp is generated from src/hlab.cpp by two literal substitutions (checked)."""
    hsrc = ROOT / "src" / "hlab.cpp"
    if not SOCLE_SRC.exists() or SOCLE_SRC.stat().st_mtime < hsrc.stat().st_mtime:
        s = hsrc.read_text()
        a = "std::set<int> keep = {6, 12, 18};"
        assert s.count(a) == 1
        s = s.replace(a, "std::set<int> keep = {6, 12, 18, 24};")
        b = "        if (mode == \"nf\") {"
        assert s.count(b) == 1
        add = (
            "        if (mode == \"socle\") {\n"
            "            // w6_socle24: dump the normal form column of degree 24 (R_24 is one dimensional for smooth F)\n"
            "            if (outp.empty()) throw std::runtime_error(\"socle needs output path\");\n"
            "            if (!sm) throw std::runtime_error(\"F is not certified smooth; refusing socle dump\");\n"
            "            const auto& B24 = T.basis.at(24);\n"
            "            if (B24.size() != 1) throw std::runtime_error(\"R_24 is not one dimensional\");\n"
            "            const auto& C24 = T.C.at(24);\n"
            "            std::ofstream bout(outp, std::ios::binary);\n"
            "            int32_t hdr[4] = {static_cast<int32_t>(p), static_cast<int32_t>(cache.bases[24].mons.size()), 1, 24};\n"
            "            bout.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));\n"
            "            bout.write(reinterpret_cast<const char*>(C24.data()), C24.size() * sizeof(uint16_t));\n"
            "            js << \",\\\"socle_monomial\\\":\";\n"
            "            print_mon(js, cache.bases[24].mons[B24[0]]);\n"
            "            auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();\n"
            "            std::cout << js.str() << \",\\\"elapsed_ms\\\":\" << ms << \"}\\n\";\n"
            "            return 0;\n"
            "        }\n\n")
        s = s.replace(b, add + b)
        s = s.replace("// hlab.cpp:", "// w6_socle24.cpp (generated from hlab.cpp by lib/w6classes.py: degree 24 kept, socle mode added)\n// hlab.cpp:", 1)
        SOCLE_SRC.parent.mkdir(parents=True, exist_ok=True); SOCLE_SRC.write_text(s)
    if not SOCLE_BIN.exists() or SOCLE_BIN.stat().st_mtime < SOCLE_SRC.stat().st_mtime:
        SOCLE_BIN.parent.mkdir(parents=True, exist_ok=True)
        cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
        subprocess.run([cxx, "-O3", "-std=c++20", "-pthread", str(SOCLE_SRC), "-o", str(SOCLE_BIN)], check=True)
    return SOCLE_BIN


def socle_table(p, F, timeout=3600):
    """phi[m] for every degree-24 monomial m (hlib.monomials(24) order): coordinate of m in R(F)_24 = F_p"""
    binp = ensure_socle_bin()
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump({"F_monomials": to_json_poly(F), "maxdeg": 25}, fh)
        path = fh.name
    outp = path + ".bin"
    try:
        proc = subprocess.run([str(binp), "socle", str(p), path, outp], capture_output=True, text=True, timeout=timeout)
        res = json.loads(proc.stdout.strip())
        assert res.get("status") == "OK", res
        raw = Path(outp).read_bytes()
        hdr = np.frombuffer(raw[:16], dtype=np.int32)
        assert int(hdr[0]) == p and int(hdr[2]) == 1 and int(hdr[3]) == 24
        phi = np.frombuffer(raw[16:16 + 2 * int(hdr[1])], dtype=np.uint16).astype(np.int64)
        assert phi.shape[0] == len(monomials(24))
        return phi, res
    finally:
        os.unlink(path)
        if os.path.exists(outp):
            os.unlink(outp)


def pairing_matrix_on_basis(basis12, idx, phi, p):
    """G[a][b] = phi(m_a m_b) for the R(F)_12 basis monomials with indices idx (for example the x_5-odd ones)"""
    mi = mon_index(24)
    sub = [basis12[i] for i in idx]
    n = len(sub)
    G = np.zeros((n, n), dtype=np.int64)
    for a in range(n):
        ma = sub[a]
        for b in range(a, n):
            mb = sub[b]
            G[a, b] = G[b, a] = phi[mi[(ma[0] + mb[0], ma[1] + mb[1], ma[2] + mb[2], ma[3] + mb[3], ma[4] + mb[4], ma[5] + mb[5])]]
    return G % p


def gram(vecs, names, idx, Gmon, p):
    """Gram matrix of the classes `names` (normal form vectors restricted to the basis indices idx) for the
    residue pairing matrix Gmon on those basis monomials"""
    V = np.array([[int(vecs[n][i]) for i in idx] for n in names], dtype=object)
    Gm = Gmon.astype(object)
    out = V.dot(Gm).dot(V.T)
    return np.array([[int(x) % p for x in row] for row in out], dtype=np.int64)
