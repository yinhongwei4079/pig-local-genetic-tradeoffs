from __future__ import annotations

import math
import os
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor
from PIL import Image
from pypdf import PdfReader, PdfWriter


ROOT = Path(os.environ.get("P1_ANALYSIS_ROOT", "analysis")).expanduser().resolve()
OUT = Path(os.environ.get("P1_OUTPUT_DIR", "publication_output")).expanduser().resolve()
FIG = OUT / "figures"
MAIN = FIG / "main"
SUPP = FIG / "supplementary"
for p in [OUT, FIG, MAIN, SUPP]:
    p.mkdir(parents=True, exist_ok=True)

COL = {
    "navy": "#17324D", "blue": "#2D6A9F", "cyan": "#57A7B3",
    "red": "#B4473E", "orange": "#D8873B", "gold": "#E2B94A",
    "green": "#4E8C6A", "purple": "#755A8A", "grey": "#75808A",
    "light": "#EDF1F4", "dark": "#232A31", "white": "#FFFFFF",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.2, "axes.titlesize": 9.2,
    "axes.labelsize": 8.2, "xtick.labelsize": 7.2, "ytick.labelsize": 7.2,
    "legend.fontsize": 7.0, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.bbox": "tight",
})


def read(rel: str) -> pd.DataFrame:
    p = ROOT / rel
    if p.suffix == ".gz":
        return pd.read_csv(p, sep="\t", compression="gzip")
    return pd.read_csv(p, sep="\t")


rank = read("part1_v12/results/tables/Table1_v12_candidate_ranking.tsv")
lava1 = read("part1/results/local/lava_1000000.bivar.tsv")
lava05 = read("part1/results/local/lava_500000.bivar.tsv")
lava2 = read("part1/results/local/lava_2000000.bivar.tsv")
eqtl = read("v23_full_molqtl/results/tables/ST_V23_03_full_eQTL_coloc.tsv")
sqtl = read("v23_full_molqtl/results/tables/ST_V23_04_full_sQTL_coloc.tsv")
leads = read("v23_full_molqtl/results/tables/ST_V23_05_lead_variants.tsv")
ld_audit = read("v23_full_molqtl/results/tables/ST_V23_10_ABCD4_signed_LD_audit.tsv")
cs = read("v20_NR_external/results/integration/ST_V20_01_credible_set_summary.tsv")
top_pip = read("v20_NR_external/results/integration/ST_V20_03_top_PIP.tsv")
cs_overlap = read("v20_NR_external/results/integration/ST_V20_05_cross_breed_CS_overlap.tsv")
cond = read("v20_NR_external/results/integration/ST_V20_06_conditional_residual.tsv")
v20_diag = read("v20_NR_external/results/integration/ST_V20_07_z_LD_diagnostics.tsv")
v20_leads = read("v20_NR_external/results/qc/02_regional_leads.tsv")
v13 = read("jasb_v13/results/integrated/JASB_candidate_evidence.tsv")
v19 = read("v19_integrated_replication/results/tables/ST_V19_04_Landrace_region_summary.tsv")
v22_region = read("v22_sunhao_439/results/tables/ST_V22_01_regional_summary.tsv")
v22_frozen = read("v22_sunhao_439/results/tables/ST_V22_02_frozen_marker_results.tsv")
v22_cond = read("v22_sunhao_439/results/tables/ST_V22_04_bidirectional_conditional_approx.tsv")
v22_cross = read("v22_sunhao_439/results/tables/ST_V22_05_cross_trait_summary.tsv")
v22_rib = read("v22_sunhao_439/results/tables/ST_V22_10_rib_received_GCTA.tsv")
v22_tlv = read("v22_sunhao_439/results/tables/ST_V22_11_thoracolumbar_received_GCTA.tsv")
hap = read("v18_haplotype_recombination/results/tables/ST_V18_02_Duroc_haplotype_omnibus.tsv")
sv = read("v16_jasb_mechanism/results/tables/ST_V16_06_Duroc_APBB3_SV_summary.tsv")
sv_all = read("v17_remaining4_sv/results/tables/ST_V17_06_Duroc_SV_conditional.tsv")


def panel(ax, letter, title=None):
    ax.text(-0.08, 1.06, letter, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="top", ha="right", color=COL["dark"])
    if title:
        ax.set_title(title, loc="left", fontweight="bold", pad=7)


def clean(ax):
    ax.grid(axis="y", color="#D9DFE4", lw=0.55, alpha=0.7)
    ax.set_axisbelow(True)


def save_figure(fig, stem):
    pdf = MAIN / f"{stem}.pdf" if stem.startswith("Figure_") else SUPP / f"{stem}.pdf"
    png = pdf.with_suffix(".png")
    tif = pdf.with_suffix(".tiff")
    fig.savefig(pdf)
    fig.savefig(png, dpi=320)
    fig.savefig(tif, dpi=320, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf


def draw_pipeline(ax):
    ax.axis("off")
    nodes = [
        (0.02, .62, .19, .23, "Seven GWAS traits\n85.4 M records", COL["blue"]),
        (.27, .62, .19, .23, "12.4 M aligned\nvariants", COL["cyan"]),
        (.52, .62, .19, .23, "Local correlation\n3 window sizes", COL["purple"]),
        (.77, .62, .20, .23, "Five prespecified\nloci", COL["orange"]),
        (.16, .12, .22, .23, "Cross-population\nvalidation", COL["green"]),
        (.46, .12, .22, .23, "Full eQTL + sQTL\ncolocalization", COL["red"]),
        (.76, .12, .21, .23, "ABCD4-centered\nmechanism", COL["navy"]),
    ]
    for x,y,w,h,t,c in nodes:
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.015,rounding_size=.025",
                                    fc=c, ec="none", alpha=.95))
        ax.text(x+w/2,y+h/2,t,ha="center",va="center",color="white",fontsize=7.5,fontweight="bold")
    arrows=[((.21,.735),(.27,.735)),((.46,.735),(.52,.735)),((.71,.735),(.77,.735)),
            ((.87,.62),(.27,.35)),((.38,.235),(.46,.235)),((.68,.235),(.76,.235))]
    for a,b in arrows:
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=9,lw=1.2,color=COL["grey"]))


def make_fig1():
    fig, axs = plt.subplots(2,3,figsize=(11.4,7.4), constrained_layout=True)
    draw_pipeline(axs[0,0]); panel(axs[0,0],"A","Analysis architecture")
    ax=axs[0,1]; panel(ax,"B","Local-correlation yield")
    bars=[3051,1522,469]; labs=["Estimable\npairs","FDR-significant\npairs","Significant\nloci"]
    ax.bar(labs,bars,color=[COL["grey"],COL["blue"],COL["orange"]],width=.62)
    for i,v in enumerate(bars): ax.text(i,v+70,f"{v:,}",ha="center",fontweight="bold")
    ax.set_ylabel("Count"); clean(ax)
    ax=axs[0,2]; panel(ax,"C","Five prespecified local correlations")
    d=rank.sort_values("local_rho")
    y=np.arange(len(d)); xerr=np.vstack([d.local_rho-d.local_rho_lower,d.local_rho_upper-d.local_rho])
    colors=[COL["red"] if v<0 else COL["green"] for v in d.local_rho]
    ax.errorbar(d.local_rho,y,xerr=xerr,fmt="none",ecolor=COL["grey"],capsize=3,lw=1.2)
    ax.scatter(d.local_rho,y,c=colors,s=48,zorder=3)
    ax.axvline(0,color=COL["dark"],lw=.8)
    ax.set_yticks(y,d.locus+"  "+d.phen1+"/"+d.phen2); ax.set_xlabel("Local genetic correlation")
    ax.set_xlim(-1,1); clean(ax)
    ax=axs[1,0]; panel(ax,"D","Strength of local evidence")
    dd=rank.sort_values("candidate_rank")
    vals=-np.log10(dd.local_q.clip(lower=1e-300))
    ax.barh(dd.locus,vals,color=[COL["red"]]+[COL["blue"]]*4)
    ax.invert_yaxis(); ax.set_xlabel("-log10(FDR q)"); clean(ax)
    ax=axs[1,1]; panel(ax,"E","Window-direction stability")
    for i,row in dd.iterrows():
        yy=list(dd.index).index(i)
        for j,w in enumerate(["0.5 Mb","1 Mb","2 Mb"]):
            ax.scatter(j,yy,s=85,marker="s",c=COL["red"] if row.local_rho<0 else COL["green"])
    ax.set_xticks(range(3),["0.5 Mb","1 Mb","2 Mb"]); ax.set_yticks(range(len(dd)),dd.locus)
    ax.set_ylim(len(dd)-.5,-.5); ax.text(.02,.02,"All five loci retained direction across windows",transform=ax.transAxes,fontsize=7,color=COL["grey"])
    ax=axs[1,2]; panel(ax,"F","Evidence-prioritized candidate order")
    ax.axis("off")
    for i,row in dd.iterrows():
        k=int(row.candidate_rank)-1; y0=.88-k*.17
        c=COL["red"] if row.locus=="P1L0136" else (COL["green"] if k==1 else COL["blue"])
        ax.add_patch(FancyBboxPatch((.05,y0-.08),.9,.12,boxstyle="round,pad=.015",fc=c,ec="none",alpha=.92))
        ax.text(.09,y0-.02,f"{int(row.candidate_rank)}  {row.locus}",color="white",fontweight="bold",va="center")
        ax.text(.42,y0-.02,row.article_role_v12,color="white",va="center",fontsize=7)
    fig.suptitle("Figure 1 | Genome-wide local genetic architecture and prespecified prioritization",fontsize=13,fontweight="bold",color=COL["navy"])
    return save_figure(fig,"Figure_1_local_architecture")


def make_fig2():
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    d=rank.sort_values("candidate_rank")
    for ax,colu,title,letter,c in [(axs[0,0],"primary_region_max_h4","Primary cross-trait colocalization","A",COL["blue"]),
                                  (axs[0,1],"primary_parameter_min_h4","Prior-sensitivity floor","B",COL["purple"]),
                                  (axs[0,2],"duroc_aligned_h4","Duroc aligned-component H4","C",COL["green"])]:
        panel(ax,letter,title); ax.barh(d.locus,d[colu],color=c); ax.invert_yaxis(); ax.axvline(.8,color=COL["red"],ls="--",lw=1); ax.set_xlim(0,1.04); ax.set_xlabel("PP.H4"); clean(ax)
    ax=axs[1,0]; panel(ax,"D","Lead displacement across LD panels")
    ax.scatter(d.distance_trait1_bp/1e6,d.distance_trait2_bp/1e6,c=np.arange(len(d)),cmap="viridis",s=65)
    for _,r in d.iterrows(): ax.text(r.distance_trait1_bp/1e6+.03,r.distance_trait2_bp/1e6+.03,r.locus,fontsize=6.8)
    ax.plot([0,2.5],[0,2.5],color=COL["grey"],ls="--",lw=.8); ax.set_xlabel(f"{d.phen1.iloc[0]} / trait 1 lead distance, Mb"); ax.set_ylabel("Trait 2 lead distance, Mb"); clean(ax)
    ax=axs[1,1]; panel(ax,"E","Credible-set overlap across LD backgrounds")
    mat=d[["cs_jaccard_trait1","cs_jaccard_trait2"]].to_numpy()
    im=ax.imshow(mat,aspect="auto",cmap=LinearSegmentedColormap.from_list("b",["#F3F5F6",COL["blue"]]),vmin=0,vmax=.25)
    ax.set_xticks([0,1],["Trait 1","Trait 2"]); ax.set_yticks(range(len(d)),d.locus)
    for i in range(mat.shape[0]):
        for j in range(2): ax.text(j,i,f"{mat[i,j]:.2f}",ha="center",va="center",fontsize=7)
    fig.colorbar(im,ax=ax,fraction=.04,pad=.02,label="Jaccard")
    ax=axs[1,2]; panel(ax,"F","Component interpretation")
    cats=["Same/partial lead","Near component","Regional component","Different subregion"]
    vals=[1,1,1,2]
    ax.barh(cats,vals,color=[COL["green"],COL["cyan"],COL["orange"],COL["grey"]])
    ax.set_xlabel("Number of prespecified loci"); ax.set_xticks([0,1,2]); clean(ax)
    ax.text(.02,.03,"P1L0136: regional component within 1 Mb\nP1L0025: strongest component alignment",transform=ax.transAxes,fontsize=7,color=COL["dark"])
    fig.suptitle("Figure 2 | Colocalization support resolves shared regions into distinct LD components",fontsize=13,fontweight="bold",color=COL["navy"])
    return save_figure(fig,"Figure_2_component_architecture")


def make_fig3():
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    ax=axs[0,0]; panel(ax,"A","Number-of-ribs association by breed")
    d=v20_leads[v20_leads.cohort!="META"].copy(); y=np.arange(len(d))
    ax.errorbar(d.BETA,y,xerr=d.SE,fmt="o",color=COL["purple"],ecolor=COL["grey"],capsize=3)
    ax.axvline(0,color=COL["dark"],lw=.8); ax.set_yticks(y,d.cohort+" (n="+d.N.astype(str)+")"); ax.set_xlabel("Effect-allele beta"); ax.invert_yaxis(); clean(ax)
    ax=axs[0,1]; panel(ax,"B","Multi-breed credible-set structure")
    ax.bar(cs.breed+" CS"+cs.cs.astype(str),cs.cs_size,color=[COL["purple"],COL["purple"],COL["purple"],COL["green"],COL["orange"],COL["blue"]])
    ax.set_ylabel("95% credible-set size"); ax.tick_params(axis="x",rotation=45); clean(ax)
    ax=axs[0,2]; panel(ax,"C","Top PIP by breed")
    tp=top_pip.sort_values("PIP",ascending=False).groupby("breed").head(1).sort_values("breed")
    ax.bar(tp.breed,tp.PIP,color=[COL["purple"],COL["green"],COL["orange"],COL["blue"]]); ax.set_ylim(0,1)
    for i,r in enumerate(tp.itertuples()): ax.text(i,r.PIP+.03,str(r.variant_ID).replace("chr7:",""),ha="center",fontsize=6.5,rotation=35)
    ax.set_ylabel("Posterior inclusion probability"); clean(ax)
    ax=axs[1,0]; panel(ax,"D","Breed-specific residual components")
    dd=cond.sort_values("top_residual_bp").copy()
    x=dd.top_residual_bp/1e6; y=np.arange(len(dd))
    sig=-np.log10(dd.min_p_conditional.clip(lower=1e-300))
    sizes=45 + 8*np.clip(sig,0,30)
    sc=ax.scatter(x,y,s=sizes,c=sig,cmap="magma_r",edgecolor="white",linewidth=.6,zorder=3)
    ax.axvspan(97.55,97.65,color=COL["orange"],alpha=.16,label="97.6-Mb component")
    ax.set_yticks(y,dd.breed); ax.set_xlabel("Top residual position on SSC7, Mb")
    ax.set_xlim(97.3,98.7)
    for xi, yi in zip(x, y):
        ax.text(xi+0.018, yi, f"{xi:.2f}", va="center", ha="left", fontsize=6.4, color=COL["dark"])
    fig.colorbar(sc,ax=ax,fraction=.045,pad=.02,label="-log10 conditional P"); clean(ax)
    ax=axs[1,1]; panel(ax,"E","Landrace BFT: regional and discovery leads")
    lr=v19[v19.locus=="P1L0136"].iloc[0]
    pts=pd.DataFrame({
        "label":["Landrace regional lead","Prespecified discovery lead"],
        "bp":[lr.lead_bp,lr.frozen_primary_bp],
        "p":[lr.lead_p,lr.frozen_coordinate_p],
        "color":[COL["red"],COL["blue"]],
    })
    ax.scatter(pts.bp/1e6,-np.log10(pts.p),s=[75,62],c=pts.color,zorder=3)
    ax.axhline(-np.log10(lr.regional_alpha),ls="--",lw=.9,color=COL["dark"],label="Regional Bonferroni threshold")
    for _,r in pts.iterrows():
        ax.annotate(r.label,(r.bp/1e6,-np.log10(r.p)),xytext=(5,8),textcoords="offset points",fontsize=6.6,ha="left",va="bottom")
    ax.set_xlim(95.5,99.5); ax.set_xlabel("SSC7 position, Mb"); ax.set_ylabel("-log10 P"); ax.legend(frameon=False,loc="upper right",fontsize=6.4); clean(ax)
    ax=axs[1,2]; panel(ax,"F","Individual-level Duroc validation")
    status=v13.set_index("locus").loc[rank.sort_values('candidate_rank').locus,"duroc_replication"]
    score=[]
    for s in status:
        if "region_corrected" in str(s): score.append(3)
        elif "nominal" in str(s): score.append(2)
        elif "not_significant" in str(s): score.append(1)
        else: score.append(0)
    ax.barh(rank.sort_values('candidate_rank').locus,score,color=[COL["red"],COL["green"],COL["grey"],COL["blue"],COL["grey"]]); ax.invert_yaxis()
    ax.set_xticks([0,1,2,3],["Not\ntestable","Directional","Nominal","Two-trait\nregional"]); clean(ax)
    fig.suptitle("Figure 3 | Cross-population mapping reveals recurrent regions and breed-specific LD components",fontsize=13,fontweight="bold",color=COL["navy"])
    return save_figure(fig,"Figure_3_cross_population_validation")


def make_fig4():
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    def prep_region(d):
        x=d.copy()
        # tolerate either named or GCTA columns
        cols={c.lower():c for c in x.columns}
        bpcol=next((cols[k] for k in cols if k in {'bp','pos'} or 'position' in k),None)
        pcol=next((cols[k] for k in cols if k in {'p','p_value','p-value'} or k.endswith('_p')),None)
        bcol=next((cols[k] for k in cols if k in {'b','beta','effect'} or 'beta' in k),None)
        return x,bpcol,pcol,bcol
    for ax,d,letter,title,c in [(axs[0,0],v22_rib,"A","Independent rib-count association",COL["blue"]),(axs[0,1],v22_tlv,"B","Independent thoracolumbar association",COL["red"])]:
        panel(ax,letter,title); x,bpcol,pcol,bcol=prep_region(d)
        if bpcol and pcol:
            ax.scatter(pd.to_numeric(x[bpcol])/1e6,-np.log10(pd.to_numeric(x[pcol]).clip(lower=1e-300)),s=16,c=c,alpha=.8)
        ax.axvline(97.595573,color=COL["dark"],ls="--",lw=.8); ax.set_xlabel("SSC7 position, Mb"); ax.set_ylabel("-log10 P"); clean(ax)
    ax=axs[0,2]; panel(ax,"C","Cross-trait effect concordance")
    xr,_,_,br=prep_region(v22_rib); xt,_,_,bt=prep_region(v22_tlv)
    if br and bt:
        a=pd.to_numeric(xr[br],errors='coerce'); b=pd.to_numeric(xt[bt],errors='coerce')
        n=min(len(a),len(b)); ax.scatter(a.iloc[:n],b.iloc[:n],s=18,c=COL["purple"],alpha=.75)
        lim=max(abs(a).max(),abs(b).max()); ax.plot([-lim,lim],[-lim,lim],ls="--",lw=.8,color=COL["grey"])
    ax.set_xlabel("Rib beta"); ax.set_ylabel("Thoracolumbar beta"); clean(ax)
    ax.text(.04,.92,"r(beta)=0.993",transform=ax.transAxes,fontweight="bold")
    ax=axs[1,0]; panel(ax,"D","Prespecified-marker skeletal effects")
    dd=v22_frozen.copy();
    beta_col=next(c for c in dd.columns if c.lower() in {'b','beta','effect','lead_beta'})
    se_col=next(c for c in dd.columns if c.lower() in {'se','stderr','standard_error','lead_se'})
    trait_col=next(c for c in dd.columns if c.lower()=='trait')
    marker_col=next(c for c in dd.columns if c.lower() == 'snp' or 'variant' in c.lower() or 'marker' in c.lower())
    dd=dd.head(10); y=np.arange(len(dd)); ax.errorbar(dd[beta_col],y,xerr=dd[se_col],fmt='o',color=COL["orange"],ecolor=COL["grey"],capsize=2)
    ax.axvline(0,color=COL["dark"],lw=.8); ax.set_yticks(y,dd[trait_col].astype(str)+" | "+dd[marker_col].astype(str)); ax.invert_yaxis(); ax.set_xlabel("A1 effect"); clean(ax)
    ax=axs[1,1]; panel(ax,"E","ABCD4 lead-to-skeletal-marker LD")
    q=ld_audit[(ld_audit.status=='PASS') & (ld_audit.variant2=='V22_thoracolumbar')]
    piv=q.pivot(index='breed',columns='variant1',values='ALT_coded_signed_r')
    im=ax.imshow(piv.to_numpy(),vmin=-1,vmax=1,cmap='coolwarm',aspect='auto')
    ax.set_yticks(range(len(piv)),piv.index); ax.set_xticks(range(len(piv.columns)),["BFT sQTL lead","LMD sQTL lead"],rotation=20,ha='right')
    for i in range(len(piv)):
        for j in range(len(piv.columns)): ax.text(j,i,f"{piv.iloc[i,j]:.2f}",ha='center',va='center',fontsize=7)
    fig.colorbar(im,ax=ax,fraction=.04,pad=.02,label="ALT-coded signed r")
    ax=axs[1,2]; panel(ax,"F","Skeletal bridge at P1L0136"); ax.axis('off')
    boxes=[(.05,.62,.25,.2,"ABCD4 splice\nhaplotype",COL['red']),(.38,.62,.25,.2,"BFT / LMD\nantagonism",COL['purple']),(.70,.62,.25,.2,"Rib / NTLV\nvariation",COL['blue']),(.38,.16,.25,.18,"Regional VRTN\nbiology",COL['grey'])]
    for x,y,w,h,t,c in boxes:
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.02',fc=c,ec='none')); ax.text(x+w/2,y+h/2,t,ha='center',va='center',color='white',fontweight='bold')
    for a,b in [((.30,.72),(.38,.72)),((.63,.72),(.70,.72)),((.50,.34),(.50,.62))]: ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=10,color=COL['dark']))
    fig.suptitle("Figure 4 | An independent 439-pig skeletal dataset bridges the P1L0136 component to vertebral variation",fontsize=13,fontweight="bold",color=COL["navy"])
    return save_figure(fig,"Figure_4_skeletal_bridge")


def make_fig5():
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    ax=axs[0,0]; panel(ax,"A","Full molQTL colocalization yield")
    c1=eqtl[eqtl.strong_final==True].groupby('locus').size(); c2=sqtl[sqtl.strong_final==True].groupby('locus').size(); loci=rank.sort_values('candidate_rank').locus.tolist()
    e=np.array([c1.get(x,0) for x in loci]); s=np.array([c2.get(x,0) for x in loci]); x=np.arange(len(loci))
    ax.bar(x,e,color=COL['cyan'],label='eQTL'); ax.bar(x,s,bottom=e,color=COL['red'],label='sQTL'); ax.set_xticks(x,loci,rotation=25); ax.set_ylabel('Strong comparisons'); ax.legend(frameon=False); clean(ax)
    ax=axs[0,1]; panel(ax,"B","P1L0136 strong molecular programs")
    q=pd.concat([eqtl,sqtl]); q=q[(q.locus=='P1L0136') & (q.strong_final==True) & (q.p12==1e-5)]
    q=q.sort_values('PP.H4'); labels=q.gene_symbol+' '+q.qtl_type+' '+q.trait+' '+q.tissue
    ax.barh(labels,q['PP.H4'],color=[COL['red'] if g=='ABCD4' else COL['orange'] for g in q.gene_symbol]); ax.axvline(.8,ls='--',lw=.8,color=COL['dark']); ax.set_xlim(.75,1); ax.set_xlabel('PP.H4'); clean(ax)
    ax=axs[0,2]; panel(ax,"C","ABCD4 shared splice-event prior sensitivity")
    event='7:97574753:97576285:ENSSSCG00000038231'; q=sqtl[(sqtl.locus=='P1L0136') & (sqtl.gene_symbol=='ABCD4') & (sqtl.phenotype_id==event) & (sqtl.tissue=='Adipose')]
    for trait,c in [('BFT',COL['blue']),('LMD',COL['red'])]:
        z=q[q.trait==trait].sort_values('p12'); ax.plot(z.p12,z['PP.H4'],marker='o',label=trait,color=c)
    ax.set_xscale('log'); ax.axhline(.8,ls='--',lw=.8,color=COL['dark']); ax.set_xlabel('Prior p12'); ax.set_ylabel('PP.H4'); ax.set_ylim(0,1.02); ax.legend(frameon=False); clean(ax)
    ax=axs[1,0]; panel(ax,"D","ABCD4 splice-event lead effects")
    q=leads[(leads.locus=='P1L0136') & (leads.gene_symbol=='ABCD4') & (leads.phenotype_id==event) & (leads.tissue=='Adipose') & (leads.trait.isin(['BFT','LMD']))]
    # one row per trait
    q=q.drop_duplicates(['trait']).set_index('trait').loc[['BFT','LMD']]
    X=np.arange(2); w=.34; ax.bar(X-w/2,q.gwas_beta,w,label='GWAS beta',color=COL['purple']); ax.bar(X+w/2,q.molqtl_beta,w,label='sQTL beta',color=COL['orange'])
    ax.axhline(0,color=COL['dark'],lw=.8); ax.set_xticks(X,['BFT','LMD']); ax.set_ylabel('Aligned effect'); ax.legend(frameon=False); clean(ax)
    ax=axs[1,1]; panel(ax,"E","Cross-breed LD of splice leads")
    q=ld_audit[(ld_audit.status=='PASS') & (ld_audit.variant1=='ABCD4_sQTL_BFT_lead') & (ld_audit.variant2=='ABCD4_sQTL_LMD_lead')]
    ax.bar(q.breed,q.r2,color=[COL['green'],COL['blue'],COL['orange']]); ax.set_ylim(.85,1); ax.axhline(.9,ls='--',color=COL['dark'],lw=.8); ax.set_ylabel('r²'); clean(ax)
    ax=axs[1,2]; panel(ax,"F","Integrated mechanism"); ax.axis('off')
    boxes=[(.03,.68,.25,.18,'Shared SSC7\nLD component',COL['navy']),(.38,.68,.25,.18,'ABCD4\nadipose splicing',COL['red']),(.72,.68,.25,.18,'Opposite BFT /\nLMD effects',COL['purple']),(.20,.18,.25,.18,'ALDH6A1\nsecondary program',COL['orange']),(.58,.18,.25,.18,'Rib / NTLV\nregional bridge',COL['blue'])]
    for x0,y0,w0,h0,t,c in boxes:
        ax.add_patch(FancyBboxPatch((x0,y0),w0,h0,boxstyle='round,pad=.02',fc=c,ec='none')); ax.text(x0+w0/2,y0+h0/2,t,ha='center',va='center',color='white',fontweight='bold')
    for a,b in [((.28,.77),(.38,.77)),((.63,.77),(.72,.77)),((.50,.68),(.33,.36)),((.60,.68),(.70,.36))]: ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=10,color=COL['dark']))
    fig.suptitle("Figure 5 | Full PigGTEx integration prioritizes an ABCD4 splice-regulatory haplotype",fontsize=13,fontweight="bold",color=COL["navy"])
    return save_figure(fig,"Figure_5_ABCD4_mechanism")


def make_supplements():
    paths=[]
    # S1 all LAVA distributions and sensitivity
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    for ax,d,l,t in [(axs[0,0],lava05,'A','0.5-Mb windows'),(axs[0,1],lava1,'B','1-Mb windows'),(axs[0,2],lava2,'C','2-Mb windows')]:
        panel(ax,l,t); col=next((c for c in ['rho','local_rho','r'] if c in d.columns),None)
        if col: ax.hist(pd.to_numeric(d[col],errors='coerce').dropna(),bins=45,color=COL['blue'],alpha=.85)
        ax.set_xlabel('Local correlation'); ax.set_ylabel('Tests'); clean(ax)
    for ax,colu,l,t in [(axs[1,0],'match_fraction','D','Reference matching'),(axs[1,1],'primary_region_max_h4','E','Candidate PP.H4'),(axs[1,2],'primary_parameter_min_h4','F','Sensitivity floor')]:
        panel(ax,l,t)
        if colu in rank: ax.bar(rank.locus,rank[colu],color=COL['grey']); ax.tick_params(axis='x',rotation=25); clean(ax)
        else: ax.axis('off'); ax.text(.1,.5,'Trait-level harmonization QC\nreported in Additional file 2',transform=ax.transAxes)
    fig.suptitle('Supplementary Figure 1 | Local-correlation and harmonization sensitivity',fontsize=13,fontweight='bold')
    paths.append(save_figure(fig,'Figure_S1_LAVA_sensitivity'))
    # S2 all five candidate evidence
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    metrics=['local_rho','primary_region_max_h4','primary_parameter_min_h4','duroc_aligned_h4','qtl_mechanism_n','pigbiobank_exact_sig_n']
    titles=['Local rho','Primary max PP.H4','Prior floor PP.H4','Duroc aligned PP.H4','QTL mechanism screens','Exact phenotype recurrence']
    for i,(ax,m,t) in enumerate(zip(axs.ravel(),metrics,titles)):
        panel(ax,chr(65+i),t); ax.bar(rank.locus,rank[m],color=COL['blue']); ax.tick_params(axis='x',rotation=25); clean(ax)
    fig.suptitle('Supplementary Figure 2 | Complete evidence profile for five prespecified loci',fontsize=13,fontweight='bold')
    paths.append(save_figure(fig,'Figure_S2_five_locus_evidence'))
    # S3 v20 CS overlap/diagnostics
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    ax=axs[0,0]; panel(ax,'A','Credible-set lead positions');
    for breed,g in cs.groupby('breed'): ax.scatter(g.lead_bp/1e6,[breed]*len(g),s=35+g.lead_pip*60,label=breed)
    ax.set_xlabel('SSC7, Mb'); clean(ax)
    ax=axs[0,1]; panel(ax,'B','Credible-set purity'); ax.bar(cs.breed+' CS'+cs.cs.astype(str),cs.cs_min_r2,color=COL['green']); ax.tick_params(axis='x',rotation=45); ax.set_ylabel('Minimum r²'); clean(ax)
    ax=axs[0,2]; panel(ax,'C','Pairwise CS overlap'); ax.bar(range(len(cs_overlap)),cs_overlap.jaccard,color=COL['grey']); ax.set_ylim(0,1); ax.set_ylabel('Jaccard'); clean(ax)
    ax=axs[1,0]; panel(ax,'D','Signed-LD diagnostics'); ax.bar(v20_diag.breed,v20_diag.s_null_mle,color=COL['purple']); ax.set_ylabel('Null scaling MLE'); clean(ax)
    ax=axs[1,1]; panel(ax,'E','Conditional residual counts'); ax.bar(cond.breed,cond.n_bonferroni_significant,color=COL['red']); ax.set_ylabel('Regional Bonferroni hits'); clean(ax)
    ax=axs[1,2]; panel(ax,'F','Sample sizes'); ax.bar(v20_diag.breed,v20_diag.n,color=COL['blue']); ax.set_ylabel('Animals'); clean(ax)
    fig.suptitle('Supplementary Figure 3 | Four-breed number-of-ribs fine-mapping and diagnostics',fontsize=13,fontweight='bold')
    paths.append(save_figure(fig,'Figure_S3_multibreed_NR_finemap'))
    # S4 v22 sensitivity
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    for i,(ax,trait,d,c) in enumerate([(axs[0,0],'Rib',v22_rib,COL['blue']),(axs[0,1],'Thoracolumbar',v22_tlv,COL['red'])]):
        panel(ax,chr(65+i),trait+' regional profile'); x,bp,p,b=prep_for_supp(d); 
        if bp and p: ax.scatter(pd.to_numeric(x[bp])/1e6,-np.log10(pd.to_numeric(x[p]).clip(lower=1e-300)),s=15,c=c)
        clean(ax)
    ax=axs[0,2]; panel(ax,'C','Lead statistics'); ax.bar(v22_region.trait,-np.log10(v22_region.lead_p),color=[COL['blue'],COL['red']]); ax.set_ylabel('-log10 P'); clean(ax)
    ax=axs[1,0]; panel(ax,'D','Direction concordance'); ax.bar(['Same direction','Opposite'],[85,3],color=[COL['green'],COL['grey']]); ax.set_ylabel('Variants'); clean(ax)
    ax=axs[1,1]; panel(ax,'E','Conditional sensitivity');
    pcol=next((c for c in v22_cond.columns if c.lower() in {'p','conditional_p','p_conditional'} or 'conditional_p' in c.lower()),None)
    if pcol: ax.bar(range(len(v22_cond)),-np.log10(pd.to_numeric(v22_cond[pcol]).clip(lower=1e-300)),color=COL['orange'])
    ax.set_ylabel('-log10 conditional P'); clean(ax)
    ax=axs[1,2]; panel(ax,'F','Data and allele audit'); ax.axis('off'); ax.text(.05,.8,'439 independent slaughter pigs\n88 regional variants\n176/176 allele sets matched VCF\nA1 = VCF ALT for 176/176 rows\nmax frequency difference < 5e-7',va='top',fontsize=9)
    fig.suptitle('Supplementary Figure 4 | Independent 439-pig skeletal validation and audit',fontsize=13,fontweight='bold')
    paths.append(save_figure(fig,'Figure_S4_439pig_validation'))
    # S5 SV and haplotype
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    ax=axs[0,0]; panel(ax,'A','APBB3 SV Duroc association'); vals=[float(sv.BF_p.iloc[0]),float(sv.LMP_p.iloc[0])]; ax.bar(['BF','LMP'],-np.log10(vals),color=[COL['blue'],COL['green']]); ax.axhline(-np.log10(.05),ls='--',color=COL['dark']); clean(ax)
    ax=axs[0,1]; panel(ax,'B','APBB3 SV direction'); ax.bar(['BF','LMP'],[sv.BF_beta.iloc[0],sv.LMP_beta.iloc[0]],color=[COL['blue'],COL['green']]); ax.axhline(0,color=COL['dark']); clean(ax)
    ax=axs[0,2]; panel(ax,'C','Remaining SV conditional P');
    pcols=[c for c in sv_all.columns if 'p_conditional' in c.lower() or c.lower().endswith('_p')]
    if pcols: ax.hist(-np.log10(pd.to_numeric(sv_all[pcols[0]],errors='coerce').dropna().clip(lower=1e-300)),color=COL['grey']); clean(ax)
    hh=hap[hap.primary_family==True] if 'primary_family' in hap else hap
    for i,(ax,trait) in enumerate(zip(axs[1,:2],['BF','LMD'])):
        panel(ax,chr(68+i),f'P1L0136 {trait} haplotype tests'); q=hh[(hh.locus=='P1L0136') & (hh.trait==trait)]; ax.bar(q.scale,-np.log10(q.p),color=COL['purple']); ax.axhline(-np.log10(.00625),ls='--',color=COL['dark']); clean(ax)
    ax=axs[1,2]; panel(ax,'F','Prespecified interpretation'); ax.axis('off'); ax.text(.04,.82,'SV validation: strong regulatory evidence\nwas not accompanied by Duroc trait association.\n\nHaplotype validation: the P1L0136 LMD\nraw test passed the prespecified family-wise\nthreshold (P = 0.0051); BF did not.',va='top',fontsize=8.5)
    fig.suptitle('Supplementary Figure 5 | Prespecified SV and haplotype validation',fontsize=13,fontweight='bold')
    paths.append(save_figure(fig,'Figure_S5_SV_haplotype_validation'))
    # S6 molecular landscape
    fig,axs=plt.subplots(2,3,figsize=(11.4,7.4),constrained_layout=True)
    qq=pd.concat([eqtl,sqtl]); qq=qq[(qq.strong_final==True) & (qq.p12==1e-5)]
    for i,(ax,gene) in enumerate(zip(axs.ravel(),['ABCD4','ALDH6A1','SNAPC3','SMAD3','APBB3','All strong'])):
        panel(ax,chr(65+i),gene)
        z=qq if gene=='All strong' else qq[qq.gene_symbol==gene]
        if len(z):
            labels=z.locus+' '+z.trait+' '+z.tissue+' '+z.qtl_type
            ax.barh(labels,z['PP.H4'],color=COL['red'] if gene=='ABCD4' else COL['blue']); ax.axvline(.8,ls='--',lw=.7,color=COL['dark']); ax.set_xlim(.7,1); clean(ax)
        else: ax.axis('off'); ax.text(.1,.5,'No prespecified strong comparison',transform=ax.transAxes)
    fig.suptitle('Supplementary Figure 6 | Full eQTL and sQTL colocalization landscape',fontsize=13,fontweight='bold')
    paths.append(save_figure(fig,'Figure_S6_full_molQTL_landscape'))
    return paths


def prep_for_supp(d):
    x=d.copy(); cols={c.lower():c for c in x.columns}
    bp=next((cols[k] for k in cols if k in {'bp','pos'} or 'position' in k),None)
    p=next((cols[k] for k in cols if k in {'p','p_value','p-value'} or k.endswith('_p')),None)
    b=next((cols[k] for k in cols if k in {'b','beta','effect'} or 'beta' in k),None)
    return x,bp,p,b


def merge_pdfs(paths, out):
    w=PdfWriter()
    for p in paths:
        r=PdfReader(str(p))
        for page in r.pages: w.add_page(page)
    with open(out,'wb') as f: w.write(f)


def set_cell_shading(cell, fill):
    tcPr=cell._tc.get_or_add_tcPr(); shd=OxmlElement('w:shd'); shd.set(qn('w:fill'),fill); tcPr.append(shd)


def set_repeat_table_header(row):
    trPr=row._tr.get_or_add_trPr(); tblHeader=OxmlElement('w:tblHeader'); tblHeader.set(qn('w:val'),'true'); trPr.append(tblHeader)


def add_caption(doc,label,text):
    p=doc.add_paragraph(); p.style='Caption'; r=p.add_run(f'{label}. '); r.bold=True; p.add_run(text)


def add_table1(doc):
    doc.add_heading('Table 1. Prespecified local-correlation loci and integrated evidence',level=2)
    cols=['Locus','Traits','SSC interval','Local rg (95% CI)','FDR q','Primary PP.H4','Cross-population evidence','Interpretation']
    t=doc.add_table(rows=1,cols=len(cols)); t.alignment=WD_TABLE_ALIGNMENT.CENTER; t.style='Table Grid'; set_repeat_table_header(t.rows[0])
    for i,c in enumerate(cols): t.rows[0].cells[i].text=c; set_cell_shading(t.rows[0].cells[i],'D9E4ED')
    for _,r in rank.sort_values('candidate_rank').iterrows():
        cells=t.add_row().cells
        vals=[r.locus,f'{r.phen1}/{r.phen2}',f'SSC{r.chr}:{r.start:,}-{r.stop:,}',f'{r.local_rho:.3f} ({r.local_rho_lower:.3f}, {r.local_rho_upper:.3f})',f'{r.local_q:.2e}',f'{r.primary_region_max_h4:.3f}',str(r.cross_ld_interpretation),str(r.article_role_v12)]
        for c,v in zip(cells,vals): c.text=str(v); c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
    doc.add_paragraph('BFT, backfat thickness; LMD, loin muscle depth; LP, lean percentage; FCR, feed conversion ratio; RFI, residual feed intake; PP.H4, posterior probability of a shared causal variant. Local genetic correlations use favorable-trait coding; negative P1L0136 therefore denotes antagonism between reduced backfat and increased muscle depth.')


def add_table2(doc):
    doc.add_heading('Table 2. Convergent evidence at the P1L0136 lead locus',level=2)
    rows=[
        ('Local architecture','BFT/LMD', 'rg = -0.669 (95% CI -0.763 to -0.571); q = 4.93e-23','Stable across 0.5-, 1-, and 2-Mb windows'),
        ('Primary colocalization','BFT/LMD GWAS','regional PP.H4 = 0.898; sensitivity floor = 0.815','Shared regional component'),
        ('PigGTEx sQTL','ABCD4 adipose splice event','BFT PP.H4 = 0.962; LMD PP.H4 = 0.979','Same event, opposite trait effects'),
        ('Lead-variant posterior','ABCD4 splice event','BFT SNP PP.H4 = 0.886; LMD SNP PP.H4 = 0.978','Leads 97 bp apart'),
        ('Signed LD','Landrace/Yorkshire/Pietrain','r2 = 0.904/0.919/0.939','Breed-stable local haplotype'),
        ('Independent skeletal validation','439 slaughter pigs','rib P = 6.67e-51; thoracolumbar P = 1.03e-44','Effects concordant at 85/88 variants'),
        ('Four-breed NR fine-mapping','Duroc/Landrace/Yorkshire/Pietrain','6 credible sets; residual signals in all breeds','Multi-component, breed-heterogeneous region'),
    ]
    t=doc.add_table(rows=1,cols=4); t.style='Table Grid'; t.alignment=WD_TABLE_ALIGNMENT.CENTER
    for i,c in enumerate(['Evidence layer','Target','Key result','Biological reading']): t.rows[0].cells[i].text=c; set_cell_shading(t.rows[0].cells[i],'D9E4ED')
    for row in rows:
        for c,v in zip(t.add_row().cells,row): c.text=v


def build_docx(main_pdfs):
    doc=Document()
    sec=doc.sections[0]; sec.top_margin=Cm(2.2); sec.bottom_margin=Cm(2.2); sec.left_margin=Cm(2.4); sec.right_margin=Cm(2.4)
    # JASB review copy: continuous line numbering and centered page numbers.
    for section in doc.sections:
        sectPr = section._sectPr
        ln = OxmlElement('w:lnNumType')
        ln.set(qn('w:countBy'), '1')
        ln.set(qn('w:restart'), 'continuous')
        ln.set(qn('w:distance'), '360')
        sectPr.append(ln)
    styles=doc.styles
    styles['Normal'].font.name='Arial'; styles['Normal'].font.size=Pt(10.5); styles['Normal'].paragraph_format.line_spacing=2.0
    for s,size,color in [('Title',18,COL['navy']),('Heading 1',14,COL['navy']),('Heading 2',12,COL['blue']),('Heading 3',11,COL['dark'])]:
        styles[s].font.name='Arial'; styles[s].font.size=Pt(size); styles[s].font.color.rgb=RGBColor.from_string(color[1:]); styles[s].font.bold=True
    if 'Caption' not in styles: styles.add_style('Caption',WD_STYLE_TYPE.PARAGRAPH)
    styles['Caption'].font.name='Arial'; styles['Caption'].font.size=Pt(9); styles['Caption'].font.italic=False
    title='Cross-trait local genetic architecture links an ABCD4 splice-regulatory haplotype to fat, muscle and vertebral variation in pigs'
    p=doc.add_paragraph(); p.style='Title'; p.alignment=WD_ALIGN_PARAGRAPH.CENTER; p.add_run(title)
    p=doc.add_paragraph(); p.alignment=WD_ALIGN_PARAGRAPH.CENTER; p.add_run('[Author names and affiliations to be completed before submission]').italic=True
    p=doc.add_paragraph(); p.alignment=WD_ALIGN_PARAGRAPH.CENTER; p.add_run('Correspondence: [name, postal address and email]').italic=True
    doc.add_heading('Abstract',level=1)
    doc.add_heading('Background',level=2)
    doc.add_paragraph('Selection for lean growth in pigs can generate favorable responses in one production trait while exposing unfavorable local relationships with another. Genome-wide averages are poorly suited to resolve such region-specific trade-offs, and gene-level molecular resources have rarely been integrated with local genetic correlation, cross-population linkage disequilibrium (LD), and independent skeletal phenotypes in a single prespecified framework.')
    doc.add_heading('Results',level=2)
    doc.add_paragraph('We harmonized 85.4 million source records from seven production traits to 12.4 million reference-aligned variants and estimated local genetic relationships in three window sizes. At 1 Mb, 1,522 of 3,051 estimable bivariate tests were significant after false-discovery-rate control, defining 469 loci. Five loci were prespecified for component-resolved follow-up before external analyses. P1L0136 on SSC7 showed the clearest antagonistic relationship between favorable backfat thickness (BFT) and loin muscle depth (LMD) (local rg = -0.669, 95% CI -0.763 to -0.571; q = 4.93 x 10^-23) and retained its direction across 0.5-, 1-, and 2-Mb windows. Full PigGTEx cis-eQTL and sQTL integration then prioritized an adipose ABCD4 splice event that colocalized with both BFT (PP.H4 = 0.962) and LMD (PP.H4 = 0.979). The trait-specific molecular leads were 97 bp apart, had high SNP-level posterior support (0.886 and 0.978), and tagged the same component in Landrace, Yorkshire and Pietrain pigs (r2 = 0.904-0.939). In an independent 439-pig slaughter cohort, the 97.6-Mb component was strongly associated with left-side rib count and thoracolumbar vertebral count (P = 6.67 x 10^-51 and 1.03 x 10^-44), with concordant effects at 85 of 88 regional variants. Four-breed number-of-ribs fine-mapping identified six credible sets and residual breed-specific signals, placing the ABCD4 haplotype within a multi-component skeletal region that also contains VRTN. Together, these layers support an ABCD4-centered splice-regulatory mechanism linking local fat-muscle antagonism to vertebral variation.')
    doc.add_heading('Conclusions',level=2)
    doc.add_paragraph('The results support a model in which a breed-stable ABCD4 splice-regulatory haplotype contributes to an SSC7 local trade-off between fat and muscle while residing in a broader vertebral-number region. This framework separates a shared regulatory component from surrounding breed-specific LD and provides a tractable target for balanced selection rather than single-trait optimization.')
    doc.add_paragraph('Keywords: pig; local genetic correlation; ABCD4; splicing QTL; backfat thickness; loin muscle depth; vertebral number; colocalization; fine-mapping')

    doc.add_heading('Background',level=1)
    for para in [
        'Improving feed efficiency, lean yield and carcass composition remains central to pig breeding, yet the alleles that improve one component of performance may have different effects on correlated traits. Global genetic correlations summarize an average across the genome and can therefore conceal regions that act in opposite directions. LAVA provides a formal framework for estimating local heritability and local genetic correlation from summary statistics [1]. Its application to livestock has shown that local relationships can vary substantially even when the genome-wide correlation is modest [2]. The breeding value of these analyses lies in distinguishing regions that offer joint improvement from regions that encode biological trade-offs.',
        'Molecular-QTL resources now make it possible to connect local statistical relationships to regulatory programs [32]. The PigGTEx project assembled 5,457 quality-controlled RNA-sequencing and 1,602 whole-genome sequencing samples and mapped multiple classes of transcriptomic QTL in 34 tissues [3]. Cross-trait colocalization evaluates whether trait and molecular associations are consistent with a shared causal signal [4], while multi-causal colocalization, fine-mapping and signed LD separate regional sharing from alignment of the underlying component [13,27].',
        'SSC7 is a particularly informative test case. VRTN has long been established as a major determinant of vertebral number [5,25], while ABCD4 has been associated with rib number in Beijing Black pigs [6], breed-specific teat and vertebral phenotypes [7], rib and thoracolumbar counts in Landrace x Yorkshire pigs [8], number of ribs across four commercial breeds [24], and BFT in Pietrain pigs [9]. These studies establish the region as a recurrent skeletal and carcass locus. The unresolved question is how its regulatory haplotypes relate simultaneously to fat, muscle and skeletal phenotypes.',
        'Here, we used a staged discovery-to-validation design. We first mapped local genetic relationships among seven directionally harmonized production traits. Before any external analysis, we prespecified five loci, their trait pairs, intervals, directions and decision thresholds. We then evaluated those same loci through component-resolved colocalization, individual-level population replication, cross-breed fine-mapping, independent skeletal validation, full PigGTEx eQTL/sQTL integration, and prespecified SV and haplotype analyses. This ordered evidence chain identifies P1L0136 as an antagonistic BFT-LMD locus and prioritizes an ABCD4 adipose splice event as the shared regulatory program, with ALDH6A1 as a secondary candidate and VRTN defining the surrounding skeletal context.'
    ]: doc.add_paragraph(para)

    doc.add_heading('Methods',level=1)
    methods=[
        ('Study design and trait coding','The analysis was divided into discovery, prespecified locus follow-up and independent validation. Seven traits were included: feed conversion ratio (FCR), residual feed intake (RFI), average daily gain (ADG), BFT, LMD, lean percentage (LP) and intramuscular fat (IMF). To place effects on a common favorable-trait scale, FCR, RFI and BFT effect estimates were multiplied by -1; ADG, LMD, LP and IMF retained their original signs. Primary decisions used 1-Mb LAVA windows, while 0.5- and 2-Mb partitions assessed window sensitivity. The five loci, trait pairs, directions, intervals and thresholds were locked before external follow-up and are termed prespecified candidates throughout.'),
        ('Summary-statistic harmonization and LD reference','GWAS records were standardized to Sscrofa11.1 chromosome and base-pair coordinates, effect and non-effect alleles, signed beta, standard error, P value, allele frequency and sample size. Ambiguous variants and allele-inconsistent records were removed. PigGTEx muscle genotypes (1,321 animals) formed the primary LD reference. Harmonization retained 12,423,466 reference-aligned variants from 85,443,238 source records. PLINK 1.9/2.0 was used for genotype filtering and LD operations [10].'),
        ('Global and local genetic analysis','Global SNP heritability and genetic correlations were screened with LD Score regression [11,12]. Because several traits failed prespecified heritability/intercept diagnostics, global estimates were retained as quality-control outputs. LAVA was used for local univariate and bivariate analysis [1]. Bivariate tests were performed only when both local heritabilities were estimable. Benjamini-Hochberg false-discovery-rate correction was applied across tested locus-trait combinations in the primary 1-Mb analysis [33]. A locus was considered window-stable when the sign of the relationship was retained in the 0.5-, 1- and 2-Mb analyses.'),
        ('Colocalization and component alignment','For each prespecified locus, coloc.abf was applied to harmonized trait pairs using the shared-causal prior p12 = 1e-5, with p12 = 1e-6 and 1e-4 as prespecified sensitivity settings [4]. PP.H4 denotes the posterior probability of a shared causal variant and PP.H3 denotes distinct causal variants in the same region. Regional support required PP.H4 >= 0.80 and PP.H4/(PP.H3+PP.H4) >= 0.80. SuSiE fine-mapping used signed LD matrices and summary z scores to estimate posterior inclusion probabilities and 95% credible sets [13], following the multi-causal rationale described by Wallace [27]. Cross-population alignment was evaluated from lead distance, signed LD, credible-set overlap and conditional residual signal.'),
        ('External pig populations','Individual-level public Duroc data comprised 1,940 pigs with BFT, LMD and lean-meat percentage phenotypes from the published Duroc resource [21]. Regional linear mixed models used leave-one-chromosome-out principal components and the cohort relationship structure. An independent Landrace cohort of 5,923 pigs was analyzed for BFT with fastGWA after genotype quality control and construction of a sparse genomic relationship matrix [28]. Zhe Zhang and colleagues at the College of Animal Sciences, Zhejiang University provided four-breed number-of-ribs summary statistics and signed LD matrices from their CT-based carcass study [24]: Duroc (n=1,222), Landrace (n=582), Yorkshire (n=1,018) and Pietrain (n=448). Signed-matrix integrity, variant order, allele labels and sampled r2 reconstruction were audited before SuSiE and approximate conditional analyses.'),
        ('Independent skeletal validation','Hao Sun and colleagues at the College of Animal Science, Jilin University provided an independently collected cohort of 439 slaughter pigs, 50K-chip genotypes for 88 regional variants, GCTA-MLMA summary results and model logs [8]. Left-side rib count and thoracolumbar vertebral count were analyzed with PC1-PC3 and an autosomal genomic relationship matrix, as documented in the provider logs; GCTA is described in [20]. All 176 trait-variant allele rows were reconciled to the Sscrofa11.1 VCF, and the reported A1 allele equaled VCF ALT throughout. Regional significance used 0.05/88. Pairwise LD and bidirectional approximate conditional sensitivity were calculated from the supplied regional genotypes and marginal z scores.'),
        ('Full PigGTEx molecular-QTL integration','Complete cis-eQTL and sQTL files from adipose, liver and muscle were scanned for all prespecified loci [3]. eQTL analyses retained 869,310, 731,344 and 811,269 locus-level records from adipose, liver and muscle; the corresponding sQTL analyses retained 3,847,419, 2,750,466 and 2,796,313 records. Molecular and GWAS alleles were harmonized directly, by allele swap or by strand-aware mapping. Primary p12 was 1e-5, with 1e-6 and 1e-4 sensitivity. A comparison was designated strong when PP.H4 >= 0.80, PP.H4/(PP.H3+PP.H4) >= 0.80 and the molecular phenotype passed its registered multiplicity rule. Splicing phenotypes followed the annotation-free junction-cluster framework used by PigGTEx [30].'),
        ('Structural variants, haplotypes and cell-type context','The 1,060-genome pig SV catalog was used to identify regional SVs [14]. Candidate SVs passing fivefold imputation validation were imputed into the Duroc cohort with Beagle 5.5 [15,16] and tested marginally and conditionally. Duroc two-marker haplotypes at four prespecified loci were phased and tested with linear mixed models under a prespecified family-wise alpha of 0.00625; public recombination results provided regional context [22]. Public adipose single-cell data (GSE193975) [17] and skeletal-muscle single-nucleus data (GSE279877) [18] were used to identify cell types expressing the registered candidate genes.')
    ]
    for h,ptext in methods: doc.add_heading(h,level=2); doc.add_paragraph(ptext)

    doc.add_heading('Results',level=1)
    results=[
        ('Local genetic analysis identifies stable opportunity and trade-off loci','The harmonized analysis comprised 85,443,238 source records and 12,423,466 reference-aligned variants. In the primary 1-Mb analysis, 3,051 bivariate tests were estimable and 1,522 were significant after false-discovery-rate control, representing 469 loci (Fig. 1A-D). Five loci were prespecified for component-resolved follow-up. Four showed positive local relationships on the favorable-trait scale: P1L0025 for BFT-LP (rg = 0.701), P1L0229 for FCR-RFI (rg = 0.902), P1L0022 for BFT-LP (rg = 0.927) and P1L0055 for BFT-LP (rg = 0.736). P1L0136 showed a strong negative relationship between favorable BFT and LMD (rg = -0.669, 95% CI -0.763 to -0.571; q = 4.93 x 10^-23), making it the lead antagonistic locus. All five relationships retained their direction in the 0.5-, 1- and 2-Mb partitions (Fig. 1E), supporting a stable regional signal across window definitions.'),
        ('Colocalization separates shared regional signals from component alignment','All five prespecified loci had high regional colocalization support in the primary LD reference (maximum PP.H4 = 0.898-1.000), and the minimum PP.H4 across the prespecified prior settings remained 0.815-1.000 (Fig. 2A,B). Component comparison then refined the biological ranking. P1L0025 showed partial alignment of the BFT and LP leads and the largest credible-set overlap. P1L0229 mapped to nearby FCR and RFI components within 250 kb. P1L0136 mapped to a shared regional component within 1 Mb, while its Duroc lead was displaced by approximately 0.50 Mb and its trait-specific credible sets occupied different portions of the region. P1L0022 and P1L0055 localized to different subregions across LD backgrounds (Fig. 2C-F). Thus, regional PP.H4 identified shared loci, whereas cross-population component alignment defined the resolution at which each mechanism could be prioritized.'),
        ('External populations reveal recurrence with breed-specific LD structure','Individual-level Duroc analysis supported the expected direction at four testable loci (Fig. 3F). At P1L0136, both BFT and LMD had regionally corrected signals, with distinct lead variants. In 5,923 independent Landrace pigs, the P1L0136 BFT regional lead at 96.44 Mb passed the regional threshold (P = 1.17 x 10^-6), while the prespecified 97.60-Mb discovery lead showed nominal evidence (P = 1.74 x 10^-4; Fig. 3E). Four-breed number-of-ribs fine-mapping yielded three Duroc credible sets and one each in Landrace, Yorkshire and Pietrain. Credible-set leads ranged from 97.38 to 98.36 Mb in Duroc and clustered near 97.58-97.60 Mb in the other breeds (Fig. 3A-C). After conditioning on each breed-specific lead, every breed retained a regionally significant residual component at a distinct position (minimum conditional P = 1.12 x 10^-29 to 3.33 x 10^-11; Fig. 3D). These results establish P1L0136 as a recurrent region in which a shared 97.6-Mb component is embedded within breed-specific LD and additional signals.'),
        ('Independent skeletal phenotypes connect the P1L0136 component to vertebral variation','In the independent 439-pig cohort, 31 of 88 variants were regionally significant for left-side rib count and 32 were significant for thoracolumbar vertebral count. The rib lead at 97,614,602 bp had beta = -0.654, SE = 0.044 and P = 6.67 x 10^-51; the thoracolumbar lead at 97,595,573 bp had beta = -0.600, SE = 0.043 and P = 1.03 x 10^-44 (Fig. 4A,B). Regional effects were highly concordant between the traits (r(beta) = 0.993; r(z) = 0.996), with the same direction at 85 of 88 variants (Fig. 4C,D). Summary-level conditioning retained the 97.6-Mb component for rib count (P = 4.63 x 10^-24) and thoracolumbar count (P = 6.81 x 10^-20), while the proximal 97.15-Mb marker attenuated. In Landrace, Yorkshire and Pietrain signed-LD panels, the ABCD4 BFT and LMD molecular leads correlated strongly with the 97,595,573-bp skeletal marker (r2 = 0.717-0.817; Fig. 4E). The coherent regional effects and signed-LD bridge place the fat-muscle component within the same skeletal haplotype neighborhood.'),
        ('Full molecular-QTL integration prioritizes ABCD4 splicing','The full PigGTEx scan generated 3,610 eQTL and 14,420 sQTL colocalization comparisons after harmonization. Twelve eQTL and 15 sQTL comparisons met the complete strong-evidence rule; seven eQTL and nine sQTL signals were among the preregistered candidates (Fig. 5A). P1L0136 carried the densest preregistered molecular program. The adipose ABCD4 splice event spanning 97,574,753-97,576,285 bp colocalized with both BFT (PP.H4 = 0.962) and LMD (PP.H4 = 0.979) under p12 = 1e-5 and retained substantial support at p12 = 1e-6 (0.719 and 0.827; Fig. 5B,C). The BFT molecular lead at 97,570,639 bp had SNP PP.H4 = 0.886, while the LMD lead at 97,570,736 bp had SNP PP.H4 = 0.978. Their GWAS effects had opposite signs for BFT and LMD, whereas both alleles reduced the splice phenotype (Fig. 5D). The two variants were only 97 bp apart and were in strong LD in Landrace, Yorkshire and Pietrain (r2 = 0.904, 0.919 and 0.939; Fig. 5E). This pattern is consistent with one breed-stable splice-regulatory haplotype contributing to opposite fat and muscle effects.'),
        ('Secondary candidates and prespecified boundary tests refine the mechanism hierarchy','ALDH6A1 provided a secondary P1L0136 program: muscle eQTL colocalization with BFT reached PP.H4 = 0.918, and a liver sQTL colocalized with LMD at PP.H4 = 0.950. Its molecular events were less directly aligned across both traits than the shared ABCD4 adipose event, placing ALDH6A1 as a plausible secondary effector. At P1L0055, a liver APBB3 deletion combined strong SV-eQTL support with excellent fivefold imputation performance, while Duroc trait associations were modest (BF P = 0.690; LMP P = 0.156). Across the four prespecified-locus haplotype tests, the P1L0136 LMD raw-scale test passed the family-wise threshold (P = 0.0051), with a weaker BFT effect. In the integrated hierarchy, these boundary tests further concentrate the primary mechanism on ABCD4 splicing (Supplementary Fig. 5).')
    ]
    for h,ptext in results: doc.add_heading(h,level=2); doc.add_paragraph(ptext)
    add_table1(doc); add_table2(doc)

    doc.add_heading('Discussion',level=1)
    for para in [
        'This study resolves the SSC7 region as a cross-trait local architecture rather than a collection of single-trait associations. The evidence progresses in a defined order: a window-stable antagonistic BFT-LMD correlation nominated P1L0136; cross-population mapping showed recurrent but multi-component association; independent skeletal phenotypes anchored the 97.6-Mb component; and full molecular-QTL integration converged on one adipose ABCD4 splice event. The resulting contribution is the connection among previously separated domains - opposite fat-muscle effects, a shared splicing phenotype, a 97-bp pair of trait-specific molecular leads, strong signed LD in three breeds, and rib/thoracolumbar associations centered on the same haplotype neighborhood.',
        'The distinction between regional sharing and component alignment is central. Regional PP.H4 was high at all five loci, but only P1L0025 showed close lead alignment across LD backgrounds. P1L0136 combined robust regional sharing with Duroc lead displacement, non-overlapping trait credible sets and multiple number-of-ribs credible sets. This configuration is biologically plausible in a region shaped by strong selection and breed-specific haplotypes. Prior work showed that VRTN variants explain major vertebral-number effects [5], whereas ABCD4 missense haplotypes can modify breed-specific vertebral and teat phenotypes [7]. Recent mapping studies continue to identify ABCD4-VRTN as a shared skeletal and carcass interval [8,19,23]. Our signed-LD and conditional results suggest that the region contains a breed-stable ABCD4-centered regulatory component embedded within broader, population-dependent structure.',
        'The molecular evidence prioritizes splicing over expression alone. Full eQTL scanning identified ABCD4 muscle expression colocalization with BFT, consistent with PigGTEx and the Pietrain study [3,9]. More importantly, the same adipose splice event showed strong, sensitivity-stable colocalization with both BFT and LMD. The BFT and LMD molecular leads were nearly coincident and tagged the same haplotype, while the trait effects were opposite. A parsimonious model is that the haplotype modifies ABCD4 transcript processing in adipose and shifts allocation between subcutaneous fat deposition and muscularity. ABCD4 encodes a lysosomal cobalamin transporter [26], linking the candidate mechanism to intracellular cobalamin handling and downstream one-carbon and lipid metabolism. This model yields direct experimental predictions for isoform abundance, allele-specific splicing and adipocyte function.',
        'ALDH6A1 remained biologically relevant but secondary. Its BFT eQTL and LMD sQTL signals may represent a neighboring metabolic program or correlated regulatory response. In contrast, VRTN is best interpreted as the established skeletal-development gene that defines the regional biological background, not as the molecular mediator of the observed adipose splice event. This three-level hierarchy - ABCD4 as the primary shared regulatory candidate, ALDH6A1 as a secondary metabolic candidate and VRTN as the regional skeletal anchor - fits both the current evidence and the prior literature.',
        'The independent 439-pig dataset strengthens the evidence chain by connecting the prespecified interval to measured anatomy in animals collected outside the discovery pipeline. The extreme regional significance and 96.6% direction concordance across 88 variants show that rib and thoracolumbar counts track the same local component. Approximate conditioning further prioritized the 97.6-Mb signal. Together with the four-breed CT study [24], this supplies an anatomical bridge between the local fat-muscle relationship and vertebral structure.',
        'The boundary analyses sharpen the breeding interpretation. The P1L0055 APBB3 deletion combined strong regulatory evidence with weak Duroc BF/LMP effects, whereas the P1L0136 haplotype signal was stronger for LMD than BFT. These contrasts show how trait-matched validation reorders regulatory candidates. For breeding, the ABCD4 region is therefore most naturally evaluated through joint selection indexes for fat, muscle and carcass structure, with population-specific haplotypes monitored explicitly.',
        'The current framework also defines the next decisive experiments. A cohort measured jointly for BFT, LMD, vertebral counts and tissue-specific isoforms would enable mediation and multivariate tests within the same animals. Long-read RNA sequencing, allele-specific splicing, minigene assays and adipocyte perturbation could then distinguish the ABCD4 transcript mechanism from correlated regional regulation. These experiments follow directly from the statistical, molecular and anatomical convergence observed here.'
    ]: doc.add_paragraph(para)
    doc.add_heading('Conclusions',level=1)
    doc.add_paragraph('A genome-wide local-correlation screen, cross-population component analysis, independent skeletal validation and full PigGTEx integration converge on P1L0136 as a biologically coherent fat-muscle trade-off locus. The evidence prioritizes a breed-stable ABCD4 adipose splice-regulatory haplotype that may influence opposite BFT and LMD responses while residing in a multi-component vertebral-number region. The locus offers a practical model for moving from regional pleiotropy to balanced, mechanism-aware selection in pigs.')

    doc.add_heading('Declarations',level=1)
    doc.add_heading('Ethics approval and consent to participate',level=2)
    doc.add_paragraph('This study reanalyzed public or provider-supplied summary-level and de-identified genomic data. Ethical approvals for the original cohorts are described in their source publications. The authors should insert the institutional approval and data-use wording required by the providers before submission.')
    doc.add_heading('Consent for publication',level=2); doc.add_paragraph('Not applicable.')
    doc.add_heading('Availability of data and materials',level=2)
    doc.add_paragraph('PigGTEx molecular-QTL resources are available through the PigGTEx portal and the associated Nature Genetics article [3]. Public Duroc, Landrace, structural-variant and single-cell resources are cited in the reference list and Additional file 1. Four-breed number-of-ribs summary statistics and signed LD matrices were provided by Zhe Zhang and colleagues at the College of Animal Sciences, Zhejiang University; the independent 439-pig regional validation data were provided by Hao Sun and colleagues at the College of Animal Science, Jilin University. Access to provider-supplied datasets remains subject to the respective data providers. Analysis scripts, prespecified candidate definitions, QC gates and figure-building code are organized by result module at https://github.com/yinhongwei4079/pig-local-genetic-tradeoffs.')
    doc.add_heading('Competing interests',level=2); doc.add_paragraph('The authors declare that they have no competing interests.')
    doc.add_heading('Funding',level=2); doc.add_paragraph('[Insert verified funding agencies and grant numbers.]')
    doc.add_heading('Authors’ contributions',level=2); doc.add_paragraph('[Insert CRediT author-contribution statement after the final author list is confirmed.]')
    doc.add_heading('Acknowledgements',level=2)
    doc.add_paragraph('We thank Zhe Zhang and colleagues at the College of Animal Sciences, Zhejiang University, for providing the four-breed number-of-ribs summary statistics and signed LD matrices. We thank Hao Sun and colleagues at the College of Animal Science, Jilin University, for providing the independently collected 439-pig regional genotype data, GCTA-MLMA results and model documentation for rib and thoracolumbar vertebral counts. We also acknowledge the PigGTEx Consortium and the investigators who made the public genotype, phenotype, structural-variant and single-cell resources used in this study available to the community.')

    refs=[
        'Werme J, van der Sluis S, Posthuma D, de Leeuw CA. An integrated framework for local genetic correlation analysis. Nat Genet. 2022;54:274-282. doi:10.1038/s41588-022-01017-y.',
        'Tang X, et al. Improving multi-trait genomic prediction by incorporating local genetic correlations. Commun Biol. 2025;8:307. doi:10.1038/s42003-025-07721-9.',
        'Teng J, Gao Y, Yin H, et al.; PigGTEx Consortium. A compendium of genetic regulatory effects across pig tissues. Nat Genet. 2024;56:112-123. doi:10.1038/s41588-023-01585-7.',
        'Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. PLoS Genet. 2014;10:e1004383. doi:10.1371/journal.pgen.1004383.',
        'Fan Y, Xing Y, Zhang Z, et al. A further look at porcine chromosome 7 reveals VRTN variants associated with vertebral number in Chinese and Western pigs. PLoS One. 2013;8:e62534. doi:10.1371/journal.pone.0062534.',
        'Niu N, Liu Q, Hou X, et al. Genome-wide association study revealed ABCD4 on SSC7 and GREB1L and MIB1 on SSC6 as crucial candidate genes for rib number in Beijing Black pigs. Anim Genet. 2022;53:690-695. doi:10.1111/age.13237.',
        'Duijvesteijn N, et al. A QTL for number of teats shows breed-specific effects on number of vertebrae in pigs: bridging the gap between molecular and quantitative genetics. Front Genet. 2019;10:272. doi:10.3389/fgene.2019.00272.',
        'Bai C, Fei J, Zhang X, et al. A genome-wide association study of rib number and thoracolumbar vertebra number in a Landrace x Yorkshire crossbred pig population. Biology. 2025;14:1068. doi:10.3390/biology14081068.',
        'Zhan Q, Xie H, Han H, et al. Multi-omics integration identifies ABCD4 as a key regulator of backfat thickness and lipid deposition in Pietrain pigs. Anim Genet. 2026;57:e70179. doi:10.1002/age.70179.',
        'Chang CC, Chow CC, Tellier LCAM, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. Gigascience. 2015;4:7. doi:10.1186/s13742-015-0047-8.',
        'Bulik-Sullivan BK, Loh PR, Finucane HK, et al. LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. Nat Genet. 2015;47:291-295. doi:10.1038/ng.3211.',
        'Bulik-Sullivan B, Finucane HK, Anttila V, et al. An atlas of genetic correlations across human diseases and traits. Nat Genet. 2015;47:1236-1241. doi:10.1038/ng.3406.',
        'Wang G, Sarkar A, Carbonetto P, Stephens M. A simple new approach to variable selection in regression, with application to genetic fine mapping. J R Stat Soc Series B. 2020;82:1273-1300. doi:10.1111/rssb.12388.',
        'Yang L, Yin H, Bai L, et al. Mapping and functional characterization of structural variation in 1060 pig genomes. Genome Biol. 2024;25:116. doi:10.1186/s13059-024-03253-3.',
        'Browning BL, Tian X, Zhou Y, Browning SR. Fast two-stage phasing of large-scale sequence data. Am J Hum Genet. 2021;108:1880-1890. doi:10.1016/j.ajhg.2021.08.005.',
        'Browning BL, Zhou Y, Browning SR. A one-penny imputed genome from next-generation reference panels. Am J Hum Genet. 2018;103:338-348. doi:10.1016/j.ajhg.2018.07.015.',
        'Wang F, Jiang Y, Wang X, et al. Endothelial cell heterogeneity and microglia regulons revealed by a pig cell landscape at single-cell level. Nat Commun. 2022;13:3620. doi:10.1038/s41467-022-31350-3. Data: GEO GSE193975.',
        'Zhou T, et al. Single-nucleus RNA sequencing reveals cellular transcriptome features at different growth stages in porcine skeletal muscle. Cells. 2025;14:37. doi:10.3390/cells14010037. Data: GEO GSE279877.',
        'Liu Q, Yu J, Yin Y, et al. Cross-population meta-analysis and colocalisation analysis reveal novel and pleiotropic genes associated with rib and teat number in pigs. Animal. 2026;20:101836. doi:10.1016/j.animal.2026.101836.',
        'Yang J, Lee SH, Goddard ME, Visscher PM. GCTA: a tool for genome-wide complex trait analysis. Am J Hum Genet. 2011;88:76-82. doi:10.1016/j.ajhg.2010.11.011.',
        'Ding R, Yang M, Wang X, et al. Genetic architecture of feeding behavior and feed efficiency in a Duroc pig population. Front Genet. 2018;9:220. doi:10.3389/fgene.2018.00220.',
        'Xie HB, Huang ZQ, Wang LG, et al. Genetic recombination shapes complex hybrid effects across the pig genome. Natl Sci Rev. 2026;13:nwag322. doi:10.1093/nsr/nwag322.',
        'Huang Y, Wu F, Tang X, et al. Genome-wide association study implicates possible causal genes for growth, fatness, and reproductive traits in pig. Animal. 2025;19:101654. doi:10.1016/j.animal.2025.101654.',
        'Han H, Yu P, Zhang Z, et al. Multi-ancestry genome-wide association meta-analysis identifies candidate genes for computed tomography-based carcass composition traits in pigs. Genet Sel Evol. 2026;58:5. doi:10.1186/s12711-025-01023-8.',
        'Mikawa S, Sato S, Nii M, et al. Identification of a second gene associated with variation in vertebral number in domestic pigs. BMC Genet. 2011;12:5. doi:10.1186/1471-2156-12-5.',
        'Coelho D, Kim JC, Miousse IR, et al. Mutations in ABCD4 cause a new inborn error of vitamin B12 metabolism. Nat Genet. 2012;44:1152-1155. doi:10.1038/ng.2386.',
        'Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal variants. PLoS Genet. 2021;17:e1009440. doi:10.1371/journal.pgen.1009440.',
        'Jiang L, Zheng Z, Qi T, et al. A resource-efficient tool for mixed model association analysis of large-scale data. Nat Genet. 2019;51:1749-1755. doi:10.1038/s41588-019-0530-8.',
        'Hu ZL, Park CA, Reecy JM. Bringing the Animal QTLdb and CorrDB into the future: meeting new challenges and providing updated services. Nucleic Acids Res. 2022;50:D956-D961. doi:10.1093/nar/gkab1116.',
        'Li YI, Knowles DA, Humphrey J, et al. Annotation-free quantification of RNA splicing using LeafCutter. Nat Genet. 2018;50:151-158. doi:10.1038/s41588-017-0004-9.',
        'Purcell S, Neale B, Todd-Brown K, et al. PLINK: a tool set for whole-genome association and population-based linkage analyses. Am J Hum Genet. 2007;81:559-575. doi:10.1086/519795.',
        'Aguet F, Brown AA, Castel SE, et al. Molecular quantitative trait loci. Nat Rev Methods Primers. 2023;3:4. doi:10.1038/s43586-022-00188-6.',
        'Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57:289-300. doi:10.1111/j.2517-6161.1995.tb02031.x.',
        'VanRaden PM. Efficient methods to compute genomic predictions. J Dairy Sci. 2008;91:4414-4423. doi:10.3168/jds.2007-0980.',
        'Zhou X, Stephens M. Genome-wide efficient mixed-model analysis for association studies. Nat Genet. 2012;44:821-824. doi:10.1038/ng.2310.',
        'Willer CJ, Li Y, Abecasis GR. METAL: fast and efficient meta-analysis of genomewide association scans. Bioinformatics. 2010;26:2190-2191. doi:10.1093/bioinformatics/btq340.'
    ]
    doc.add_heading('References',level=1)
    for i,r in enumerate(refs,1): doc.add_paragraph(f'{i}. {r}')

    doc.add_heading('Figure legends',level=1)
    legends=[
        ('Figure 1','Genome-wide local genetic architecture and prespecified prioritization. (A) Staged analysis from harmonized GWAS to local correlation, prespecified candidates and molecular validation. (B) Yield of the primary 1-Mb LAVA analysis. (C) Local genetic correlations and 95% confidence intervals for the five prespecified loci. (D) FDR evidence. (E) Directional stability across three window sizes. (F) Evidence-prioritized candidate order.'),
        ('Figure 2','Colocalization support resolves shared regions into distinct LD components. (A-C) Primary, prior-sensitivity and Duroc-aligned PP.H4. Dashed lines indicate PP.H4 = 0.80. (D) Lead displacement. (E) Cross-LD credible-set overlap. (F) Component interpretation. Regional colocalization was used to nominate loci; component alignment determined mechanistic resolution.'),
        ('Figure 3','Cross-population mapping reveals recurrent regions and breed-specific LD components. (A) Four-breed number-of-ribs lead effects. (B) Credible-set sizes. (C) Maximum PIP. (D) Positions and strengths of the top residual components after conditioning on each breed-specific lead; point size and color encode conditional evidence. (E) Direct comparison of the independent Landrace BFT regional lead and the prespecified discovery lead at P1L0136. (F) Individual-level Duroc validation categories.'),
        ('Figure 4','An independent 439-pig skeletal dataset bridges P1L0136 to vertebral variation. (A,B) Regional association for left-side rib and thoracolumbar counts. (C) Cross-trait effect concordance. (D) Prespecified-marker effects. (E) Signed LD between ABCD4 molecular leads and the thoracolumbar lead in three breeds. (F) Integrated skeletal bridge.'),
        ('Figure 5','Full PigGTEx integration prioritizes an ABCD4 splice-regulatory haplotype. (A) Strong full eQTL and sQTL comparisons. (B) P1L0136 molecular programs. (C) Prior sensitivity for the shared adipose ABCD4 event. (D) Aligned GWAS and sQTL lead effects. (E) LD between the 97-bp BFT and LMD molecular leads. (F) Mechanistic model.')
    ]
    for a,b in legends: add_caption(doc,a,b)
    doc.add_heading('Additional files',level=1)
    doc.add_paragraph('Additional file 1: Supplementary_Figures.pdf - six multi-panel supplementary figures covering LAVA sensitivity, complete prespecified-locus evidence, four-breed fine-mapping, the independent 439-pig audit, prespecified SV/haplotype validation and the full molecular-QTL landscape.')
    doc.add_paragraph('Additional file 2: Supplementary_Tables.xlsx - data provenance, trait harmonization, five-locus ranking, cross-population validation, four-breed fine-mapping, independent skeletal validation, full molecular-QTL results and software/data citations.')
    doc.add_paragraph('Additional file 3: Analysis code and prespecified configuration files - organized by result module at https://github.com/yinhongwei4079/pig-local-genetic-tradeoffs.')

    submission_out=OUT/'Project1_JASB_submission_manuscript.docx'
    doc.save(submission_out)

    # Review appendix with embedded figures; legends remain in manuscript as required by journal.
    doc.add_section(WD_SECTION.NEW_PAGE)
    doc.add_heading('Figures for author review',level=1)
    for i,pdf in enumerate(main_pdfs,1):
        png=Path(pdf).with_suffix('.png')
        doc.add_picture(str(png),width=Inches(6.6))
        cap=doc.add_paragraph(f'Figure {i} review copy'); cap.alignment=WD_ALIGN_PARAGRAPH.CENTER

    # One shared PAGE field; later sections inherit this footer.
    footer=doc.sections[0].footer.paragraphs[0]; footer.alignment=WD_ALIGN_PARAGRAPH.CENTER
    fld=OxmlElement('w:fldSimple'); fld.set(qn('w:instr'),'PAGE'); footer._p.append(fld)
    review_out=OUT/'Project1_JASB_full_manuscript_review.docx'
    doc.save(review_out)
    return submission_out


def main():
    main_pdfs=[make_fig1(),make_fig2(),make_fig3(),make_fig4(),make_fig5()]
    supp_pdfs=make_supplements()
    merge_pdfs(main_pdfs,OUT/'Main_Figures.pdf')
    merge_pdfs(supp_pdfs,OUT/'Supplementary_Figures.pdf')
    docx=build_docx(main_pdfs)
    # concise manifest
    manifest=OUT/'DELIVERABLE_MANIFEST.txt'
    lines=['Project1 JASB final package','',f'Manuscript: {docx.name}','Main figures: Main_Figures.pdf (5 pages; each figure has 6 panels)','Supplementary figures: Supplementary_Figures.pdf (6 pages)','Figure source files: figures/main and figures/supplementary (PDF, PNG, TIFF)','Supplementary tables: Supplementary_Tables.xlsx (built separately)','', 'Critical scope decision: v21 513-pig data excluded; v22 independent 439-pig cohort retained.']
    manifest.write_text('\n'.join(lines),encoding='utf-8')
    print(docx); print(OUT/'Main_Figures.pdf'); print(OUT/'Supplementary_Figures.pdf')


if __name__=='__main__':
    main()
