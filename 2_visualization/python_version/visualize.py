#!/usr/bin/env python3
"""Group 11 figures and tables (low vs high dissolved oxygen).

Run from anywhere:   python3 2_visualization/python_version/visualize.py
Reads  : ../1_pipeline/results/  and  data/phenotypes.txt (ResFinder class table)
Writes : figures/*.png  and  tables/*.csv
Needs  : pandas, numpy, matplotlib  (see requirements.txt)
"""
import glob, io, os, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")   # 2_visualization folder
RES = os.path.join(HERE, "..", "1_pipeline", "results")
FIG, TAB = os.path.join(HERE, "python_version", "figures"), os.path.join(HERE, "python_version", "tables")
os.makedirs(FIG, exist_ok=True); os.makedirs(TAB, exist_ok=True)

# Sample labels: matched to the SRA titles of BioProject PRJNA1333415 by read count.
SAMPLES = ["SRR35571890", "SRR35571891", "SRR35571892", "SRR35571893", "SRR35571894"]
COND = {"SRR35571890": "Low", "SRR35571891": "Low",
        "SRR35571892": "High", "SRR35571893": "High", "SRR35571894": "High"}
CL = {"Low": "#2a78d6", "High": "#eb6834"}
COLS = [CL[COND[s]] for s in SAMPLES]
SHADES = ["#104281", "#6fa8ea", "#eb6834", "#f2a077", "#b34a1a"]
LAB = {s: f"{COND[s]} O₂ ({s[-3:]})" for s in SAMPLES}
XL = [LAB[s].replace(" O₂", "\nO₂") for s in SAMPLES]
PAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#7a5af8", "#c24d86", "#bbbbb5"]

plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 300, "savefig.bbox": "tight"})

def save(fig, name):
    fig.savefig(os.path.join(FIG, name)); plt.close(fig)

def mapstat(path):
    lines = open(path).read().split("\n")
    h = [i for i, l in enumerate(lines) if l.startswith("# refSequence")][0]
    return pd.read_csv(io.StringIO("\n".join([lines[h][2:]] + lines[h + 1:])), sep="\t", quoting=3)

def clr_pca(counts, pseudo=0.5):
    """counts: samples x features. CLR (log, centre per sample), then PCA."""
    L = np.log(counts + pseudo)
    C = L.sub(L.mean(axis=1), axis=0)
    Z = C - C.mean(axis=0)
    U, d, _ = np.linalg.svd(Z, full_matrices=False)
    return U * d, 100 * d ** 2 / (d ** 2).sum()

def pca_plot(Z, var, title, name, group_label=True):
    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.scatter(Z[:, 0], Z[:, 1], s=110, c=COLS)
    for i, s in enumerate(SAMPLES[:2]):
        ax.annotate(LAB[s], Z[i, :2], textcoords="offset points", xytext=(7, 5), fontsize=11)
    ax.annotate("High O₂ (892, 893, 894)", Z[2:, :2].mean(axis=0), textcoords="offset points",
                xytext=(-60, 18), fontsize=11)
    ax.set_xlabel(f"PC1 ({var[0]:.0f}%)"); ax.set_ylabel(f"PC2 ({var[1]:.0f}%)")
    ax.set_title(title); ax.margins(0.25); save(fig, name)

# ---------------------------------------------------------------- read QC
qc = []
for s in SAMPLES:
    t = dict(l.split(":", 1) for l in open(f"{RES}/nanoplot/{s}/{s}_NanoStats.txt").read().split("\n")[1:9] if ":" in l)
    num = lambda k: float(t[k].strip().replace(",", ""))
    qc.append(dict(sample=s, oxygen=COND[s], reads=int(num("Number of reads")),
                   Gbp=round(num("Total bases") / 1e9, 1), N50=int(num("Read length N50")),
                   mean_Q=num("Mean read quality")))
qc = pd.DataFrame(qc)

# ---------------------------------------------------------------- bacterial rRNA (SILVA) = ALR denominator
rows, bac = [], {}
for s in SAMPLES:
    m = mapstat(f"{RES}/kma_silva/{s}/{s}.mapstat")
    tax = m.refSequence.str.split(" ", n=1).str[1].str.split(";")
    bac[s] = 0
    for tx, n in zip(tax, m.fragmentCount):
        if tx[0] in ("Bacteria", "Archaea"):
            rows.append((s, tx[0], tx[1], tx[5] if len(tx) > 5 else "NA", n))
        if tx[0] == "Bacteria":
            bac[s] += n
silva = pd.DataFrame(rows, columns=["s", "domain", "phylum", "genus", "n"])
bac = pd.Series(bac)

# ---------------------------------------------------------------- AMR (ResFinder)
pheno = pd.read_csv(os.path.join(HERE, "data", "phenotypes.txt"), sep="\t", usecols=[0, 1]).drop_duplicates()
pheno.columns = ["gene", "class"]; cls_of = pheno.set_index("gene")["class"]
amr = {s: mapstat(f"{RES}/kma_resfinder/{s}/{s}.mapstat").set_index("refSequence").fragmentCount for s in SAMPLES}
M = pd.DataFrame(amr).fillna(0).T.loc[SAMPLES]
C = M.T.groupby(lambda g: cls_of.get(g, "Unknown")).sum().T
M.to_csv(f"{TAB}/AMR_gene_counts.csv"); C.to_csv(f"{TAB}/AMR_class_counts.csv")
qc["AMR_genes"] = (M > 0).sum(axis=1).values
qc["AMR_fragments"] = M.sum(axis=1).astype(int).values
qc["bacterial_rRNA_fragments"] = bac.loc[SAMPLES].astype(int).values
qc["ALR_total"] = np.log(M.sum(axis=1) / bac.loc[SAMPLES]).values
qc.to_csv(f"{TAB}/sample_summary.csv", index=False)

fig, ax = plt.subplots(figsize=(7, 4.5))
b = ax.bar(XL, qc.ALR_total, color=COLS, width=0.6)
ax.bar_label(b, fmt="%.2f", padding=-18, color="white")
ax.set_ylabel("ALR: ln(AMR / bacterial rRNA)"); ax.set_title("Total AMR abundance"); save(fig, "AMR_ALR_total.png")

top = C.sum().sort_values(ascending=False).head(6).index
A = np.log((C[top] + 0.5).div(bac.loc[SAMPLES], axis=0))
fig, ax = plt.subplots(figsize=(9.5, 5)); w = 0.16
for i, s in enumerate(SAMPLES):
    ax.bar(np.arange(len(top)) + (i - 2) * w, A.loc[s], w, color=SHADES[i], label=LAB[s], edgecolor="white", lw=0.5)
ax.set_xticks(range(len(top))); ax.set_xticklabels([textwrap.fill(t, 16, break_long_words=False) for t in top], fontsize=10)
ax.set_ylabel("ALR: ln(class / bacterial rRNA)"); ax.set_title("AMR abundance by antibiotic class")
ax.legend(frameon=False, fontsize=10, bbox_to_anchor=(1, 1)); save(fig, "AMR_ALR_by_class.png")

Z, v = clr_pca(M); pca_plot(Z, v, "AMR genes, CLR + PCA", "AMR_CLR_PCA.png")

# ---------------------------------------------------------------- microbes (KMA + SILVA)
Ph = silva.groupby(["phylum", "s"]).n.sum().unstack(fill_value=0)[SAMPLES]
Pp = 100 * Ph / Ph.sum(); tp = Pp.mean(axis=1).sort_values(ascending=False).head(8).index
T = Pp.loc[tp].copy(); T.loc["Other"] = 100 - T.sum(); T.to_csv(f"{TAB}/silva_phyla_percent.csv")
fig, ax = plt.subplots(figsize=(8.5, 5)); bot = np.zeros(5)
for (nm, r), c in zip(T.iterrows(), PAL):
    ax.bar(XL, r.values, bottom=bot, label=nm, color=c, edgecolor="white", lw=1.5, width=0.65); bot += r.values
ax.set_ylabel("% of 16S/18S/23S rRNA fragments"); ax.set_title("Phyla (KMA + SILVA)")
ax.legend(bbox_to_anchor=(1, 1), frameon=False, fontsize=10); save(fig, "SILVA_phyla.png")

named = silva[~silva.genus.str.contains("uncultured|unidentified|metagenome|NA$", regex=True)]
Ge = named.groupby(["genus", "s"]).n.sum().unstack(fill_value=0)[SAMPLES]
Ge.to_csv(f"{TAB}/silva_genus_counts.csv")
Gp = 100 * Ge / Ge.sum(); tg = Gp.mean(axis=1).sort_values(ascending=False).head(12).index
fig, ax = plt.subplots(figsize=(8.5, 5)); y = np.arange(len(tg))
for i, s in enumerate(SAMPLES):
    ax.barh(y + (i - 2) * 0.16, Gp.loc[tg, s].values[::-1], 0.16, color=SHADES[i], label=LAB[s])
ax.set_yticks(y); ax.set_yticklabels(tg[::-1], fontsize=10)
ax.set_xlabel("% of named-genus fragments"); ax.set_title("Top 12 genera (KMA + SILVA)"); ax.legend(frameon=False, fontsize=9)
save(fig, "SILVA_top_genera.png")
Z, v = clr_pca(Ge.T.loc[SAMPLES]); pca_plot(Z, v, "Genus composition, CLR + PCA", "SILVA_genus_CLR_PCA.png")

# ---------------------------------------------------------------- microbes (Kraken2, phylum)
ph = {}
for s in SAMPLES:
    k = pd.read_csv(f"{RES}/kraken2/{s}_kraken2.report", sep="\t", header=None, names=["pct", "clade", "direct", "rank", "tax", "name"])
    k["name"] = k["name"].str.strip(); root = k[k["name"] == "root"].clade.iloc[0]
    ph[s] = 100 * k[k["rank"] == "P"].set_index("name").clade / root
K = pd.DataFrame(ph).fillna(0)[SAMPLES]; tk = K.mean(axis=1).sort_values(ascending=False).head(6).index
K2 = K.loc[tk].copy(); K2.loc["Other / no phylum"] = 100 - K2.sum(); K2.to_csv(f"{TAB}/kraken2_phyla_percent.csv")
fig, ax = plt.subplots(figsize=(8.5, 5)); bot = np.zeros(5)
for (nm, r), c in zip(K2.iterrows(), PAL):
    ax.bar(XL, r.values, bottom=bot, label=nm, color=c, edgecolor="white", lw=1.5, width=0.65); bot += r.values
ax.set_ylabel("% of classified reads"); ax.set_title("Phyla (Kraken2, minikraken2)")
ax.legend(bbox_to_anchor=(1, 1), frameon=False, fontsize=10); save(fig, "Kraken2_phyla.png")

# ---------------------------------------------------------------- bin quality (CheckM2)
q = pd.read_csv(f"{RES}/checkm/quality_report.tsv", sep="\t")
q["sample"] = q.Name.str[:11]; q["oxygen"] = q["sample"].map(COND)
cmp_, con = q.Completeness, q.Contamination
q["quality"] = np.select([(cmp_ > 90) & (con < 5), (cmp_ >= 50) & (con < 10)], ["High", "Medium"], "Low")
B = pd.crosstab(q["sample"], q.quality).loc[SAMPLES, ["High", "Medium", "Low"]]; B.to_csv(f"{TAB}/bins_per_sample.csv")
fig, ax = plt.subplots(figsize=(7.5, 4.8)); bot = np.zeros(5)
for k, co in zip(B.columns, ["#104281", "#2a78d6", "#9ec5f4"]):
    ax.bar(XL, B[k], bottom=bot, label=f"{k} quality", color=co, edgecolor="white", width=0.65); bot += B[k]
for i, t in enumerate(bot): ax.text(i, t + 15, int(t), ha="center")
ax.set_ylabel("Number of bins"); ax.set_title("Bin quality (CheckM2)"); ax.legend(frameon=False); save(fig, "bins_quality.png")
fig, ax = plt.subplots(figsize=(6.5, 5))
for k in ("High", "Low"):
    d = q[q.oxygen == k]; ax.scatter(d.Completeness, d.Contamination, s=6, alpha=0.45, color=CL[k], label=f"{k} O₂ (n={len(d)})")
ax.axvline(90, color="#555", lw=0.8, ls="--"); ax.axhline(5, color="#555", lw=0.8, ls="--")
ax.set_xlabel("Completeness (%)"); ax.set_ylabel("Contamination (%)"); ax.set_ylim(0, 30)
ax.legend(frameon=False, markerscale=3); ax.set_title("CheckM2 bin quality"); save(fig, "bins_completeness_vs_contamination.png")

# ---------------------------------------------------------------- genomes: GTDB-Tk names, novelty, overlap (dRep)
g = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob(f"{RES}/gtdbtk/classify/*summary.tsv")])
g["genome"] = g.user_genome + ".fa"
tx = g.classification.str.split(";", expand=True); tx.columns = list("dpcofgs"); g = pd.concat([g.reset_index(drop=True), tx.reset_index(drop=True)], axis=1)
cdb = pd.read_csv(f"{RES}/drep/data_tables/Cdb.csv"); cdb["oxygen"] = cdb.genome.str[:11].map(COND)
cl = cdb.groupby("secondary_cluster").oxygen.agg(lambda x: "Both" if x.nunique() > 1 else x.iloc[0])
wdb = pd.read_csv(f"{RES}/drep/data_tables/Wdb.csv").rename(columns={"cluster": "secondary_cluster"})
g = g.merge(wdb[["genome", "secondary_cluster"]], on="genome", how="left"); g["found_in"] = g.secondary_cluster.map(cl)
g["phylum"] = g.p.str[3:].fillna(""); g["genus"] = g.g.str[3:].fillna(""); g["species"] = g.s.str[3:].fillna("")  # unclassified genomes have no ranks
g["name_level"] = np.where(g.species != "", "Named species", np.where(g.genus != "", "Novel species candidate", "Novel genus or higher candidate"))
g = g.merge(q[["Name", "Completeness", "Contamination", "quality"]], left_on=g.user_genome, right_on="Name", how="left").drop(columns="Name")
g.to_csv(f"{TAB}/genomes_gtdb.csv", index=False)

ov = pd.crosstab(g.phylum, g.found_in).reindex(columns=["Low", "Both", "High"], fill_value=0)
ov["n"] = ov.sum(axis=1); ov = ov.sort_values("n", ascending=False).head(10); ov.to_csv(f"{TAB}/overlap_by_phylum.csv")
fig, ax = plt.subplots(figsize=(8.5, 5)); bot = np.zeros(len(ov))
for k, c, lb in zip(["Low", "Both", "High"], [CL["Low"], "#7a5af8", CL["High"]], ["Low O₂ only", "Both", "High O₂ only"]):
    ax.barh(ov.index[::-1], ov[k][::-1], left=bot, color=c, label=lb, edgecolor="white"); bot += ov[k][::-1].values
ax.set_xlabel("Genome clusters (species level, 95% ANI)"); ax.set_title("Phyla: clusters found in Low, High or both")
ax.legend(frameon=False); save(fig, "genomes_overlap_by_phylum.png")

nv = pd.crosstab(g.found_in, g.name_level).reindex(["Low", "Both", "High"]).fillna(0); nv.to_csv(f"{TAB}/novelty_by_overlap.csv")
fig, ax = plt.subplots(figsize=(7.5, 4.5)); bot = np.zeros(3)
for k, c in zip(["Named species", "Novel species candidate", "Novel genus or higher candidate"], ["#1baf7a", "#eda100", "#c24d86"]):
    ax.bar(["Low O₂ only", "Both", "High O₂ only"], nv[k].values, bottom=bot, color=c, label=k, edgecolor="white", width=0.6); bot += nv[k].values
ax.set_ylabel("Genome clusters"); ax.set_title("Named vs novel (GTDB-Tk)"); ax.legend(frameon=False, fontsize=10); save(fig, "genomes_named_vs_novel.png")

print(qc.to_string(index=False)); print(B); print(nv)
print("clusters:", len(g), "| archaea:", int((g.d == "d__Archaea").sum()), "| phyla:", g.phylum[g.phylum != ""].nunique(), "| found_in:", g.found_in.value_counts().to_dict())
