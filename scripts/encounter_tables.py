"""Cross-system checks and data tables from archived arrays."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scripts import budget_selection as budget


def save(directory, name, rows):
    with (directory / (name + ".csv")).open("x", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: f"{v:.9f}" if isinstance(v, (float,np.floating)) else v for k,v in row.items()})


def pla_stats(source):
    rows = []
    with np.load(source/"pla2g15_2d_dist_ang.npz",allow_pickle=False) as a:
        for run in ("DPG_md1","R22_md1","B23_md1","B23_md2"):
            key = "PLA2G15_" + run
            d, angle = a[key+"_dist"], a[key+"_ang"]
            idx = np.flatnonzero(d <= 3.5)
            ok = (angle >= 90) & (angle <= 120)
            for g in (1,2,5,10):
                parts = np.split(idx,np.flatnonzero(np.diff(idx) > g)+1)
                n = [int(ok[p].sum()) for p in parts if ok[p].any()]
                if sum(n) != ok[idx].sum():
                    raise ValueError("Missing PLA2G15 hits")
                rows.append(dict(run=run, gap_ns=g/10, frames=len(d), hits=sum(n),
                                 bouts=len(n),largest=max(n,default=0),fraction=max(n)/sum(n) if n else "",
                                 hits_in_time_order=" ".join(map(str,n))))
    return rows


def shell_stats(runs, split):
    total = np.zeros((2,4))
    for d,e in runs:
        for j,mask in enumerate((d <= split, d > split)):
            total[j] += [mask.mean(), e[mask].sum()/len(e), mask.sum(), mask.any()]
    if min(total[:,0]) <= 0:
        raise ValueError("Empty shell")
    return (total[0,0]/len(runs), *(total[:,1]/total[:,0]),
            *(int(n) for n in total[:,2]), *(int(n) for n in total[:,3]))


def split_scan(root):
    selected, extra = {}, {}
    for runset,name in ((selected,"3u7q_group_b_per_frame.npz"),(extra,"3u7q_extra_noexit_per_frame.npz")):
        with np.load(root/"results/phase2_audits"/name,allow_pickle=False) as a:
            for k in sorted(k[:-6] for k in a.files if k.endswith("_frame") and k.startswith(("V70A_","DM_"))):
                d, field = (a[k+s].astype(float) for s in ("_dist_A","_E_prot_eps4"))
                angle = np.stack([a[k+"_theta_O_deg"],a[k+"_theta_O1_deg"]])
                hit = (d <= 4.50) & ((angle >= 60) & (angle <= 120)).all(axis=0)
                runset[k] = d[hit],field[hit]
    rows=[]
    for cohort,runs in (("selected",selected),("expanded",{**selected,**extra})):
        v,dm = [[runs[k] for k in runs if k.startswith(p)] for p in ("V70A_", "DM_")]
        delta = np.mean([e.mean() for d,e in v]) - np.mean([e.mean() for d,e in dm])
        for cut in range(380,450,5):
            s=cut/100
            p,i,o,ni,no,vi,vo = shell_stats(v,s)
            q,j,u,nj,nu,di,do = shell_stats(dm,s)
            comp = (p-q)*(i-o+j-u)/2
            within = (p+q)*(i-j)/2 + (1-(p+q)/2)*(o-u)
            if abs(comp+within-delta)>1e-9:
                raise ValueError(f"Decomposition failed at {s}")
            rows.append(dict(cohort=cohort,split_A=s,V_inner=ni,V_outer=no,DM_inner=nj,DM_outer=nu,
                             V_runs_inner=vi,V_runs_outer=vo,DM_runs_inner=di,DM_runs_outer=do,
                             delta=delta,composition=comp,within=within,percent=100*comp/delta))
    return rows


def influence(root):
    runs = budget.read_runs(root,"3u7q_group_b_per_frame.npz")
    rows=[]
    for omit in (False,True):
        parts = {}
        for variant in ("V70A","DM"):
            frames, contacts = [], []
            for k,(_,idx,e) in runs.items():
                if not k.startswith(variant+"_"):
                    continue
                if omit and k=="V70A_data_md3":
                    keep = idx != idx[-1]
                    if len(e)!=159 or keep.sum()!=39 or len(np.unique(idx))!=3:
                        raise ValueError("Unexpected final contact")
                    idx,e = idx[keep],e[keep]
                frames.append(e)
                contacts.append(np.array([e[idx==b].mean() for b in np.unique(idx)]))
            parts[variant] = np.array([np.mean([v.mean() for v in arr]) for arr in (frames,contacts)]
                                     +[np.concatenate(arr).mean() for arr in (frames,contacts)])
        rows.append(dict(omit_final_contact=omit, **dict(zip(
            ("equal_run_frame","equal_run_bout","pooled_frame","pooled_bout"),parts["V70A"]-parts["DM"]))))
    return rows


def controls(source):
    data = json.loads((source/"audit_v23_blind_review.json").read_bytes())
    pet=[]
    for low in (85,90,95):
        for key in ("initial_solv_inpcrd","min1_rst7","min2_rst7"):
            steps=[x[key] for x in data["ispetase_stages"].values()]
            angles=[x["ang_OG_C09_O10_deg"] for x in steps]
            n=sum(low <= x["ang_OG_C09_O10_deg"] <= 120 and x["d_OG_C09_A"] <= 3.5 for x in steps)
            pet.append(dict(low_deg=low,stage=key,passing=n,total=len(steps),
                            min_angle=min(angles),max_angle=max(angles)))
    if [x["passing"] for x in pet] != [4,4,0,3,0,0,0,0,0]:
        raise ValueError("IsPETase geometry check failed")
    return pet

def added_tables(root,dest):
    source = root/"results/phase2_audits"
    pla,scan,impact,pet = pla_stats(source),split_scan(root),influence(root),controls(source)
    dest.mkdir(parents=True,exist_ok=True)
    for name,items in (("pla_encounters",pla),("shell_scan",scan),
                       ("final_contact",impact),("pet_angle",pet)):
        save(dest,name,items)
    budget.main(root,dest)
    def read(name):
        with (dest/name).open(encoding="utf8") as f:
            return list(csv.DictReader(f))
    means = read("budget_summary.csv")
    folds = read("budget_folds.csv")
    blocks = []
    def block(code,title,columns,rows,note):
        blocks.append((code,title,columns,rows,note))
    rows=[]
    for r in pla:
        rows.append([r["run"].replace("_md"," "), f'{r["gap_ns"]:.1f}',str(r["hits"]),
                     str(r["bouts"]), str(r["largest"]) if r["hits"] else "—",
                     f'{100*r["fraction"]:.2f}%' if r["hits"] else "—",
                     r["hits_in_time_order"].replace(" ",", ") or "—"])
    block("S7A","PLA2G15 contacts with at least one aligned frame at four gap thresholds.",
          ["Lipid and run","Gap (ns)","Hits","Contacts","Largest","Share","Hits per contact in time order"],rows,
          "A contact ends when Ser165 Oγ and the ester carbonyl carbon are more than 3.50 Å apart for 1, 2, 5 or 10 consecutive observations at 0.1 ns spacing. Only frames within 3.50 Å and 90–120° count as hits. Share is the fraction of hits in the largest contact. A zero-hit run has no conditional share. The first and last contacts are included. Contacts need not be independent binding events.")
    rows=[[str(low)+"°"]+[f'{x["passing"]}/4' for x in pet if x["low_deg"]==low] for low in (85,90,95)]
    block("S7B","IsPETase structures meeting the attack criterion during minimization.",
          ["Lower angle limit","Initial","After Min1","After Min2"],rows,
          "The upper limit was 120° and the distance cutoff was 3.50 Å throughout. Each entry counts structures among the four variants in Table S1C. The lower limit affects the initial count, but all angles were below 74° after Min2.")
    def signed(v):
        return f"{float(v):+.3f}".replace("-","−")
    for tag,label,size in [("selected","A","three runs per variant"),("expanded","B","four V70A and five DM runs")]:
        rows = []
        for r in scan:
            if r["cohort"] != tag:
                continue
            counts=[f'{r[k+"_inner"]} / {r[k+"_outer"]}' for k in ["V","DM","V_runs","DM_runs"]]
            rows.append([f'{r["split_A"]:.2f}',*counts,signed(r["composition"]),signed(r["within"]),
                         f'{r["percent"]:.1f}%'.replace("-","−")])
        block("S8"+label,"Dependence of the protein field decomposition on the shell boundary for "+size+".",
              ["Split (Å)","V hits in / out","DM hits in / out","V runs in / out","DM runs in / out","C (MV/cm)","W (MV/cm)","C / Δ"],rows,
              "V denotes V70A and DM denotes V70A/H195Q. All hits satisfy the dual-oxygen criterion within 4.50 Å. Hits share each trajectory’s weight equally before the split. Inner includes the boundary. Runs count contributing trajectories. The sum of the composition term C and the within-shell term W is "+("+1.2155" if tag=="selected" else "+0.3175")+" MV/cm for every split. Opposing terms can produce a negative ratio or a ratio above 100%. Sparse shells have limited support.")
    block("S8C","Influence of the final contact in V70A run 3 on field contrasts at a 0.5 ns gap.",
          ["Selected runs","Equal runs, frames","Equal runs, contacts","Pooled frames","Pooled contacts"],
          [[name]+[signed(x) for x in list(r.values())[1:]] for r,name in zip(impact,["All hits","Last contact omitted"])],
          "Entries are V70A minus DM in MV/cm. This contact supplied 120 of 159 hits and one of three qualifying contacts in run 3. Its weight changed from 25.2% to 11.1% across three equally weighted runs, compared with 45.6% to 5.9% after pooling. The omission is an influence check.")
    def values(r,cols):
        return [f"{float(r[k]):.3f}" for k in cols]
    metrics=["w1_"+m for m in budget.METHODS]
    labels={"selected":"Selected","expanded":"Expanded"}
    def summary_row(r):
        return [labels[r["cohort"]],r["budget"],r["scope"].replace("equal_variants","Both"),*values(r,metrics),
                signed(r["gain_vs_shells"]),*values(r,["mcse_gain"]),r["lower_w1_than_shells"]+"/"+r["folds"]]
    block("S9A","Fixed-budget selection against the aligned-frame field distribution of a held-out trajectory.",
          ["Cohort","k","Variant","Random","Run","Shell","Contact","Gain","MC SE","Improved"],
          [summary_row(r) for r in means if r["scope"]!="equal_folds"],
          "The four error columns give mean 1-Wasserstein distances (MV/cm). Smaller values indicate closer agreement. Run balances trajectories. Shell also balances inner and outer hits within runs. Contact cycles through distinct contacts within the same run and shell quotas. Gain is Shell minus Contact. Positive values favor Contact. MC SE describes only the Monte Carlo error of this paired difference. Improved counts held-out runs with a lower mean error under Contact. Both gives the two variants equal weight.")
    block("S9B","Mean number of distinct contacts represented in a sample of k structures.",
          ["Cohort","k","Random","Run","Shell","Contact"],
          [[labels[r["cohort"]],r["budget"],*values(r,["mean_bouts_"+m for m in budget.METHODS])]
           for r in means if r["scope"]=="equal_variants"],
          "A contact contributing hits in both shells is counted once. Each draw takes the first k unique frames of a randomized selection order that does not use the fields. The two budgets share the same initial six frames. No QM/MM energy was evaluated.")
    block("S9C","Errors by held-out trajectory for the four fixed-budget sampling rules.",
          ["Cohort","Held out","k","Pool n","Test n","Random","Run","Shell","Contact","Gain"],
          [[labels[r["cohort"]],r["held_out"].replace("_data_md"," ").replace("_extra_md"," ").split("_att")[0],
            r["budget"],r["train_hits"],r["test_hits"],*values(r,metrics),signed(r["gain_vs_shells"])] for r in folds],
          "A pool contains only other trajectories of the same variant. Test n counts aligned frames in the held-out run. Estimates are means over 1,000 paired draws per held-out run. Runs 4 and 6 denote the additional trajectories in Table S4C, Part 9. Cohorts overlap. Errors and gains are in MV/cm.")
    return blocks


def markdown(root, out=None):
    with TemporaryDirectory() as tmp:
        blocks=added_tables(root,Path(out or tmp))
    lines=[]
    for label,title,headers,rows,note in blocks:
        lines.extend(["","### Table "+label+". "+title,"","| "+" | ".join(headers)+" |",
                      "| "+" | ".join(["---"]*len(headers))+" |"])
        lines.extend("| "+" | ".join(row)+" |" for row in rows)
        lines.extend(["",note])
    return lines
