"""Small hand-traceable bootstrap & majority-rule consensus walkthrough for M4.

Demonstrates step-by-step:
1) A 5-sequence (A-E, 20 nt) toy alignment matching the team's shared test fixture,
   with B = 4 bootstrap replicates (seed = 42) so every column draw, p-distance,
   clade/split count, and majority-rule (>50%) consensus step can be traced by hand.
2) An explicit polytomy example where two competing branches tie at 50% (2/4) and
   collapse into a multifurcation under strict majority-rule (>50%).
"""

from __future__ import annotations

from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.bootstrap.m4_bootstrap import (
    build_majority_rule_consensus,
    count_branch_support,
    extract_branches,
)
from src.bootstrap.m4_tree_builders import build_tree

TOY_AE_20NT = {
    "A": "ACGTACGTACGTAAAAAAAA",
    "B": "ACGTACGTACGTAAAAAAAT",
    "C": "ACGTACGTACGTCCCCCCCC",
    "D": "ACGTACGTACGTCCCCCCCG",
    "E": "TTTTTTTTTTTTTTTTTTTT",
}


def main() -> None:
    print("=== VI DU CHAY TAY M4: Bo thu A-E (20 nt), B = 4, seed = 42 ===\n")
    orig_u = build_tree(TOY_AE_20NT, "upgma")
    orig_n = build_tree(TOY_AE_20NT, "nj")
    _, orig_clades = extract_branches(orig_u, "upgma")
    _, orig_splits = extract_branches(orig_n, "nj")

    print("Cay goc UPGMA:", orig_u)
    print("  Clades goc:", [sorted(c) for c in sorted(orig_clades, key=lambda x: (len(x), sorted(x)))])
    print("Cay goc NJ   :", orig_n)
    print("  Splits goc:", [sorted(s) for s in sorted(orig_splits, key=lambda x: (len(x), sorted(x)))])

    rng = random.Random(42)
    boots_u, boots_n = [], []
    print("\n--- Lay mau lai cot (B = 4, co hoan lai, L = 20) ---")
    for b in range(1, 5):
        cols = rng.choices(range(20), k=20)
        rep = {k: "".join(v[i] for i in cols) for k, v in TOY_AE_20NT.items()}
        tu = build_tree(rep, "upgma")
        tn = build_tree(rep, "nj")
        boots_u.append(tu)
        boots_n.append(tn)
        _, cu = extract_branches(tu, "upgma")
        _, sn = extract_branches(tn, "nj")
        print(f"Replicate b={b}: cols={cols}")
        print(f"  UPGMA clades: {[sorted(c) for c in sorted(cu, key=lambda x: (len(x), sorted(x)))]}")
        print(f"  NJ splits   : {[sorted(s) for s in sorted(sn, key=lambda x: (len(x), sorted(x)))]}")

    print("\n--- Dem tan suat nhanh & Cay dong thuan Majority-Rule (>50%) ---")
    sup_u = count_branch_support(orig_u, boots_u, "upgma")
    cons_u, kept_u = build_majority_rule_consensus(boots_u, "upgma")
    print("UPGMA support:")
    for r in sup_u:
        print(f"  Clade {sorted(r.branch)}: {r.count}/{r.B} = {r.support:.2f} (in_consensus={r.in_consensus})")
    print("UPGMA consensus (>50%):", cons_u)

    sup_n = count_branch_support(orig_n, boots_n, "nj")
    cons_n, kept_n = build_majority_rule_consensus(boots_n, "nj")
    print("NJ support:")
    for r in sup_n:
        print(f"  Split {sorted(r.branch)}: {r.count}/{r.B} = {r.support:.2f} (in_consensus={r.in_consensus})")
    print("NJ consensus (>50%):", cons_n)

    print("\n=== VI DU POLYTOMY (Nhanh dung 50% bi loai theo nguong > 50%) ===")
    poly_trees = [
        "((A,B),((C,D),E));",
        "((A,B),((C,D),E));",
        "((A,B),((C,E),D));",
        "(A,(B,((C,E),D)));",
    ]
    cons_p, kept_p = build_majority_rule_consensus(poly_trees, "upgma", threshold=0.5)
    print("4 cay bootstrap:")
    for i, t in enumerate(poly_trees, 1):
        print(f"  T{i}: {t}")
    print("Clades duoc giu (>50%):", {tuple(sorted(k)): v for k, v in kept_p.items()})
    print("Cay dong thuan (polytomy o {C,D,E}):", cons_p)


if __name__ == "__main__":
    main()
