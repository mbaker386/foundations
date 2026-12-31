"""Regression suite: foundation.py vs the Macaulay2 foundations package.

Parses the ground-truth file produced by extract.m2 and, for each matroid:
  1. computes the foundation in Python and compares unit group invariants,
     epsilon triviality, hexagon count, and hexagon types with M2;
  2. re-imports the M2 foundation presentation as a Python Pasture and checks
     that it is isomorphic (as a pasture) to the Python-computed foundation,
     using the exact morphism algorithm;
  3. compares |Mor(F_M, T)| for the reference targets T with M2's counts.
"""

import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import time, math
import foundation as fd

GT_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "m2_ground_truth.txt")

BUILDERS = {
    "U24": lambda: fd.uniform_matroid(2, 4),
    "U25": lambda: fd.uniform_matroid(2, 5),
    "U26": lambda: fd.uniform_matroid(2, 6),
    "U36": lambda: fd.uniform_matroid(3, 6),
    "U37": lambda: fd.uniform_matroid(3, 7),
    "fano": fd.fano_matroid,
    "nonfano": fd.nonfano_matroid,
    "pappus": fd.pappus_matroid,
    "nonpappus": fd.nonpappus_matroid,
    "vamos": fd.vamos_matroid,
    "T8": fd.t8_matroid,
    "betsyRoss": fd.betsy_ross_matroid,
    "AG23": fd.ag23_matroid,
    "T11": lambda: fd.elliptic_matroid(11),
    "T13": lambda: fd.elliptic_matroid(13),
}

TARGETS = {
    "GF2": lambda: fd.gf(2),
    "GF3": lambda: fd.gf(3),
    "GF4": lambda: fd.gf(4),
    "GF5": lambda: fd.gf(5),
    "GF7": lambda: fd.gf(7),
    "GF8": lambda: fd.gf(8),
    "S": fd.sign,
    "K": fd.krasner,
    "D": fd.dyadic,
    "H": fd.hexagonal,
    "U": fd.near_regular,
}


def parse_gt(path):
    data = {}
    for line in open(path):
        if not line.startswith("GT "):
            continue
        parts = line.split()
        name, key = parts[1], parts[2]
        rec = data.setdefault(name, {"hexpairs": []})
        if key == "unitgroup":
            # e.g. "GT U24 unitgroup 2 free 2"
            i = parts.index("free")
            rec["torsion"] = [int(x) for x in parts[3:i]]
            rec["free"] = int(parts[i + 1])
        elif key == "epsilon_trivial":
            rec["eps_trivial"] = parts[3] == "true"
        elif key == "hexagons":
            rec["hexagons"] = int(parts[3])
        elif key == "hextypes":
            txt = line.split("hextypes", 1)[1]
            rec["hextypes"] = {k: int(txt.split(k + " => ")[1].split(",")[0].split("}")[0]) for k in ("F3", "D", "H", "U")}
        elif key == "presmatrix":
            rows, cols = int(parts[3]), int(parts[4])
            ents = [int(x) for x in parts[5:]]
            rec["presmatrix"] = (rows, cols, ents)
        elif key == "epsvec":
            rec["epsvec"] = [int(x) for x in parts[3:]]
        elif key == "hexpair":
            vals = [int(x) for x in parts[3:]]
            n = len(vals) // 2
            rec["hexpairs"].append((vals[:n], vals[n:]))
        elif key.startswith("mor_"):
            rec.setdefault("mor", {})[key[4:]] = None if parts[3] == "FAIL" else int(parts[3])
        elif key == "foundation_time":
            rec["m2_time"] = int(parts[3])
    return data


def import_m2_pasture(rec, name):
    rows, cols, ents = rec["presmatrix"]
    A_rows = [ents[i * cols:(i + 1) * cols] for i in range(rows)]
    if cols == 0:
        A_rows = [[] for _ in range(rows)]
    G = fd.SmithCokernelGroup(A_rows)
    eps = G.project_word(rec["epsvec"])
    reps = [(G.project_word(u), G.project_word(v)) for (u, v) in rec["hexpairs"]]
    return fd.Pasture(
        name=f"M2:{name}",
        torsion_moduli=tuple(G.torsion_moduli),
        free_basis_names=tuple(f"z{i+1}" for i in range(G.free_rank)),
        epsilon=eps,
        representative_pairs=tuple(reps),
    )


def run(names=None, skip_iso=(), skip_mor=(), mor_only_targets=None):
    gt = parse_gt(GT_FILE)
    results = []
    for name, rec in gt.items():
        if names and name not in names:
            continue
        if name not in BUILDERS or "hexagons" not in rec:
            print(f"[{name}] skipped (incomplete ground truth or no builder)")
            continue
        M = BUILDERS[name]()
        t0 = time.time()
        F = fd.foundation(M)
        CF = F.canonical()
        t1 = time.time()
        P = fd.Pasture.from_foundation(CF, name=f"py:{name}")
        checks = {}
        checks["unitgroup"] = (sorted(P.torsion_moduli) == sorted(rec["torsion"])) and (P.free_rank == rec["free"])
        eps_trivial_py = (P.epsilon == P.one())
        checks["epsilon"] = (eps_trivial_py == rec["eps_trivial"])
        checks["hexagons"] = (len(P.hexagons) == rec["hexagons"])
        ht = P.hex_types()
        checks["hextypes"] = (ht == rec["hextypes"])
        iso_ok = None
        if name not in skip_iso and "presmatrix" in rec:
            Pm2 = import_m2_pasture(rec, name)
            t2 = time.time()
            iso_ok = fd.are_isomorphic(P, Pm2)
            checks["iso_with_m2"] = iso_ok
        mor_ok = {}
        if name not in skip_mor and "mor" in rec:
            for tgt, cnt in rec["mor"].items():
                if cnt is None:
                    continue
                if mor_only_targets and tgt not in mor_only_targets:
                    continue
                Q = TARGETS[tgt]()
                got = len(fd.morphisms(P, Q))
                mor_ok[tgt] = (got == cnt, got, cnt)
        ok = all(v for v in checks.values() if v is not None) and all(v[0] for v in mor_ok.values())
        status = "PASS" if ok else "FAIL"
        print(f"[{name}] {status}  py_time={t1-t0:.1f}s  " + " ".join(f"{k}={'OK' if v else 'X' if v is not None else '-'}" for k, v in checks.items()))
        if mor_ok:
            bad = {k: v for k, v in mor_ok.items() if not v[0]}
            line = "  mor counts: " + " ".join(f"{k}:{v[1]}{'==' if v[0] else '!='}{v[2]}" for k, v in sorted(mor_ok.items()))
            print(line)
        results.append((name, ok))
    print()
    npass = sum(1 for _, ok in results if ok)
    print(f"TOTAL: {npass}/{len(results)} pass")
    return results


if __name__ == "__main__":
    names = set(sys.argv[1:]) or None
    sys.exit(not all(ok for _name, ok in run(names)))
