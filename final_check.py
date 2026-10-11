import csv, re
AA=set("ACDEFGHIKLMNPQRSTVWY")
ok=True
for path in ["submission_round2_v3_minimal.csv","submission_round2_v3.csv"]:
    rows=list(csv.DictReader(open(path)))
    names=[r["name"] for r in rows]; seqs=[r["sequence"] for r in rows]
    print(f"\n== {path}: {len(rows)} rows")
    print("  unique names:", len(set(names))==len(names), "| unique seqs:", len(set(seqs))==len(seqs))
    print("  <=20 designs:", len(rows)<=20)
    bad=[n for n,s in zip(names,seqs) if set(s)-AA or not (10<=len(s)<=250)]
    print("  all sequences valid AA and 10-250 aa:", not bad, bad)
    cls=set(r["molecule_class"] for r in rows)
    print("  molecule_class values:", cls, "allowed:", cls<= {"protein","nanobody","scfv","fab_kappa","fab_lambda"})
    L=[len(s) for s in seqs]
    print("  length range:", min(L), "-", max(L), "| Adaptyv category: minibinder(40-100) =", all(40<=x<=100 for x in L))
    print("  first 3 columns:", list(rows[0].keys())[:3])
