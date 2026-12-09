"""Re-run the Fig 2-4c mixed models with the random intercept on the inferred PERSON instead of the lesion ID; compare significance calls (q<0.05)."""
import pandas as pd, numpy as np
src = open("scripts/scratch/remake_fig2_3_4c.py").read()
head = src[:src.index("rows = []\nfor k, d in series.items():")]
body = src[src.index("rows = []\nfor k, d in series.items():"):src.index('S.to_csv(OUT + "fig2_3_4c_lmm.csv"')]
ns = {}; exec(head, ns)
exec(body, ns); base = ns["S"].copy()
p = pd.read_csv("results/robustness_det/inferred_person.csv", index_col=0)["person"].to_dict()
for k, d in ns["series"].items():
    d = d.copy(); d["patient"] = [str(p.get(x, x)) for x in d.patient.astype(str)]; ns["series"][k] = d
exec(body, ns); new = ns["S"].copy()
m = base.merge(new, on=["series", "contrast"], suffixes=("_id", "_person"))
flip = m[(m.q_id < .05) != (m.q_person < .05)]
print(f"tests {len(m)}; significant before {(m.q_id<.05).sum()}, after {(m.q_person<.05).sum()}; changed calls {len(flip)}")
print(flip[["series", "contrast", "q_id", "q_person"]].to_string(index=False) if len(flip) else "no significance call changed")
m.to_csv("results/robustness_det/person_level_lmm.csv", index=False)
