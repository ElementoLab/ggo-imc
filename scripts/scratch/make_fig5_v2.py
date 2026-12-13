"""Fig. 5 v2 (deterministic k-means groups) + group-dependent panels. Panel b (microscopy) is cropped from the original figure image."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, warnings
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Patch, FancyArrowPatch
from matplotlib.colors import ListedColormap
from matplotlib import gridspec
from PIL import Image
from scipy import stats
import scipy.cluster.hierarchy as sch, sys
sys.path.insert(0,(_ROOT + "/scripts"))
from plot_params import *
warnings.filterwarnings("ignore"); R=(_ROOT + "/"); FIG=R+"manuscript/nc-v2/figures/"
plt.rcParams.update({"font.family":"Arial","font.size":9,"pdf.fonttype":42})
g=ad.read_h5ad(R+"results/patient_celltype_broad_density_group_det.h5ad"); obs=g.obs.copy(); obs["Group"]=obs.Group.astype(str)
a=ad.read_h5ad(R+"results/patient_celltype_broad_density.h5ad")
X=pd.DataFrame(a.X.toarray() if hasattr(a.X,"toarray") else a.X,index=a.obs_names,columns=a.var_names).reindex(obs.index)
Z=pd.DataFrame(stats.zscore(X.values,axis=0),index=X.index,columns=X.columns)
G=["Group1","Group2","Group3","Group4"]; N=obs.Group.value_counts().to_dict(); tot=len(obs)
GC=GROUP_COLORS; GT=GROUP_TEXT_COLORS; lab=lambda k,pct=True: f"G{k[-1]} (n={N[k]})"
HC=HISTOLOGY_COLORS
fig=plt.figure(figsize=(11,16.4)); fig.suppressComposite=True; gs=gridspec.GridSpec(4,1,height_ratios=[5.3,2.55,1.9,3.3],hspace=0.34,figure=fig)
# ---------------- a: heatmap
order=[]
for k in G:
    ids=obs.index[obs.Group==k]
    order+=list(ids[sch.leaves_list(sch.linkage(Z.loc[ids].values,"ward"))]) if len(ids)>2 else list(ids)
rows=[("B","B"),("CD8 T","CD8 T"),("CD4 T","CD4 T"),("T reg","T reg"),("NK","NK"),("Epi.-like","Epithelial-like"),("Epi.","Epithelial (RAGE+)"),("Epi. Prol.","Prol. epithelial"),
      ("Mesen.-like","Mesenchymal-like"),("Fib.","Fibroblast (αSMA+)"),("Endo.","Endothelial"),("Mast","Mast"),("Mono.","Monocyte"),("Mac.","Macrophage"),("Neut.","Neutrophil"),("PMN-MDSC","PMN-MDSC")]
tracks=[("Histology","pathology",HC),("Radiology","radio",RADIO_COLORS),("EGFR","EGFR",{"WT":MUT_WT,"MUT":MUT_COLORS["EGFR"]}),("KRAS","KRAS",{"WT":MUT_WT,"MUT":MUT_COLORS["KRAS"]}),
        ("RBM10","RBM10",{"WT":MUT_WT,"MUT":MUT_COLORS["RBM10"]}),("TP53","TP53",{"WT":MUT_WT,"MUT":MUT_COLORS["TP53"]}),("Smoking","Smoking Status",SMOKING_COLORS),
        ("Sex","Gender",SEX_COLORS),]
sub=gridspec.GridSpecFromSubplotSpec(2,2,subplot_spec=gs[0],height_ratios=[len(tracks),len(rows)],width_ratios=[40,3.2],hspace=0.02,wspace=0.03)
axT=fig.add_subplot(sub[0,0]); axH=fig.add_subplot(sub[1,0]); axC=fig.add_subplot(sub[1,1])
ordobs=obs.loc[order]
for i,(nm,col,cm) in enumerate(tracks):
    v=ordobs[col].astype(str).values; rgb=np.array([matplotlib.colors.to_rgb(cm.get(x,"#FFFFFF")) for x in v])[None]
    axT.imshow(np.repeat(rgb,1,0),extent=(0,len(order),len(tracks)-i-1,len(tracks)-i),aspect="auto",interpolation="nearest")
axT.set_xlim(0,len(order)); axT.set_ylim(0,len(tracks)); axT.set_yticks(np.arange(len(tracks))+.5); axT.set_yticklabels([t[0] for t in tracks][::-1],fontsize=8); axT.set_xticks([])
for s in axT.spines.values(): s.set_visible(False)
M=Z.loc[order,[r[0] for r in rows]].T.clip(-2,2)
im=axH.imshow(M.values,aspect="auto",cmap="bwr",vmin=-2,vmax=2,interpolation="nearest"); axH.set_yticks(range(len(rows))); axH.set_yticklabels([r[1] for r in rows],fontsize=8); axH.set_xticks([])
for s in axH.spines.values(): s.set_visible(False)
pos=0
for k in G:
    n=N[k]; axH.axvline(pos-.5,color="white",lw=2.5) if pos else None; axT.axvline(pos,color="white",lw=2.5) if pos else None
    axT.text(pos+n/2,len(tracks)+.25,(f"Group {k[-1]}\n(n={n}, {100*n/tot:.1f}%)" if k!="Group2" else f"Group 2\n(n={n}, {100*n/tot:.1f}%;\nexploratory)"),ha="center",va="bottom",color=GT[k],fontsize=10 if k!="Group2" else 8,fontweight="bold"); pos+=n
axC.axis("off"); cax=axC.inset_axes([0.15,0.55,0.25,0.4]); cb=fig.colorbar(im,cax=cax); cb.set_label("Relative density (z)",fontsize=7); cb.ax.tick_params(labelsize=7)
kw=dict(frameon=False,fontsize=7,title_fontsize=7,alignment="left",handlelength=1.2,columnspacing=1.0,handletextpad=.5)
Y=-0.045
l1=axH.legend(handles=[Patch(color=c,label=k) for k,c in HC.items()]+[Patch(color=c,label=k) for k,c in RADIO_COLORS.items()],loc="upper left",bbox_to_anchor=(0.0,Y),ncol=3,title="Histology / radiology",**kw); axH.add_artist(l1)
l2=axH.legend(handles=[Patch(color=c,label=g+" mut.") for g,c in MUT_COLORS.items()]+[Patch(color=MUT_WT,label="Wild-type"),Patch(facecolor="white",edgecolor="k",lw=.6,label="N/A (white)")],loc="upper left",bbox_to_anchor=(0.27,Y),ncol=3,title="Mutation tracks",**kw); axH.add_artist(l2)
l3=axH.legend(handles=[Patch(color=c,label=k.replace(" smokes","")) for k,c in SMOKING_COLORS.items()]+[Patch(color=SEX_COLORS["F"],label="Female"),Patch(color=SEX_COLORS["M"],label="Male")],loc="upper left",bbox_to_anchor=(0.72,Y),ncol=3,title="Smoking / sex",**kw)
# ---------------- b: microscopy crop from original figure
import os; DRV5=os.path.expanduser("~/Library/CloudStorage/GoogleDrive-jkim0810@gmail.com/My Drive/01. WCM/GGO/Manuscipt-figures/subfigures/Figure 5/Images/")
B5={"Group1":("G1_GGO385T_1_YellowaSMA_RedPanCytokeratin_WhiteCD15_MagentaCD20_CyanCD8a.tiff",["PanCK","\u03b1SMA","CD20","CD8a","CD15"]),
    "Group2":("G3_GGO133T_1_YellowaSMA_RedPanCytokeratin_WhiteCD15_MagentaCD20_CyanCD8a.tiff",["PanCK","\u03b1SMA","CD20","CD8a","CD15"]),   # GGO133 is in the current (k-means) Group 2
    "Group3":("G2_GGO177T_2_YellowaSMA_RedPanCytokeratin_MagentaCD20_CyanCD3.tiff",["PanCK","\u03b1SMA","CD20","CD3"]),   # GGO177 is in the current Group 3
    "Group4":("G4_GGO319T_2_YellowaSMA_RedPanCytokeratin_WhiteCD15_MagentaCD20_CyanCD8a.tiff",["PanCK","\u03b1SMA","CD20","CD8a","CD15"])}
KC={"PanCK":"#FF2020","\u03b1SMA":"#FFFF00","CD20":"#FF00FF","CD8a":"#00FFFF","CD3":"#00FFFF","CD15":"#FFFFFF"}
axB=fig.add_subplot(gs[1]); axB.axis("off"); SLOT=1360; HB=1360     # native pixels (1 px = 1 um), identical scale for all four images -> one true 200 um bar
axB.set_xlim(0,4*SLOT); axB.set_ylim(HB,0)
for i,k in enumerate(G):
    fn,chs=B5[k]; im_=Image.open(DRV5+fn).convert("RGB"); x0=i*SLOT; axB.add_patch(plt.Rectangle((x0+4,0),SLOT-8,HB,color="black",zorder=0))
    ox=x0+(SLOT-im_.size[0])/2; axB.imshow(im_,extent=(ox,ox+im_.size[0],im_.size[1],0),zorder=1,interpolation="lanczos"); axB.images[-1].set_gid(f"image_{k}")
    axB.add_patch(plt.Rectangle((x0+24,24),70,84,color=GC[k],ec="white",lw=1,zorder=4)); axB.text(x0+112,66,f"G{k[-1]}",color="white",fontsize=11,fontweight="bold",va="center",zorder=5)
    yy=150
    for c_ in chs: axB.text(x0+24,yy,c_,color=KC[c_],fontsize=6.3,va="top",zorder=5,bbox=dict(fc="black",ec="none",alpha=.55,pad=.8)); yy+=64
    xr=x0+SLOT-70; axB.plot([xr-200,xr],[HB-70,HB-70],color="white",lw=1.6,zorder=5,solid_capstyle="butt"); axB.text(xr-100,HB-85,"200 \u00b5m",color="white",fontsize=6.3,ha="center",va="bottom",zorder=5)
axB.set_xlim(0,4*SLOT); axB.set_ylim(HB,0)
# ---------------- c: process scores
ad_=ad.AnnData(Z.values.copy(),obs=obs[["Group"]].copy(),var=pd.DataFrame(index=Z.columns)); 
procs={"Epithelial":["Epi.","Epi. Prol.","Epi.-like"],"Mesenchymal":["Mesen.-like"],"Fibrosis":["Fib."],"Angiogenesis":["Endo."],"B&T":["B","CD4 T","CD8 T"],"Pan-immune":["CD4 T","CD8 T","Mac.","NK","T reg","Mast","Mono.","Neut.","PMN-MDSC"]}
S=pd.DataFrame(index=obs.index)
for n,gl in procs.items():
    S[n]=Z[gl].mean(axis=1).values  # mean z-scored density of member cell types (score_genes control-gene subtraction not estimable with 16 features)
S.insert(0,"EMP",S["Mesenchymal"]-S["Epithelial"]); S=S.apply(stats.zscore)
subc=gridspec.GridSpecFromSubplotSpec(1,7,subplot_spec=gs[2],wspace=0.5); cols=["EMP","Epithelial","Mesenchymal","Fibrosis","Angiogenesis","B&T","Pan-immune"]
for i,c in enumerate(cols):
    ax=fig.add_subplot(subc[i]); 
    for j,k in enumerate(G):
        v=S.loc[obs.Group==k,c].values
        if len(v)>=10:
            vp=ax.violinplot(v,positions=[j],widths=.85,showextrema=False); [b.set(facecolor=GC[k],edgecolor="k",alpha=.85,lw=.6) for b in vp["bodies"]]
            ax.boxplot(v,positions=[j],widths=.12,showfliers=False,patch_artist=True,boxprops=dict(facecolor="white"),medianprops=dict(color="k"),whiskerprops=dict(lw=.6),capprops=dict(lw=0))
        else: ax.scatter(np.full(len(v),j)+np.linspace(-.1,.1,len(v)),v,s=14,c=GC[k],edgecolor="k",lw=.5,zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels([f"G{k[-1]}\n{N[k]}" for k in G],fontsize=7); ax.set_ylabel(f"{c} score (z)",fontsize=8); ax.spines[["top","right"]].set_visible(False)
    allv=S[c].values; ax.set_ylim(allv.min()-.35,allv.max()+.35)
    kw=stats.kruskal(*[S.loc[obs.Group==k,c].values for k in ["Group1","Group3","Group4"]]).pvalue; ax.set_title("KW p, descriptive\n"+("<0.001" if kw<1e-3 else f"={kw:.3f}"),fontsize=6.5,pad=3)
# ---------------- d: ROI PCA ; e: conditional probability
sub2=gridspec.GridSpecFromSubplotSpec(1,2,subplot_spec=gs[3],width_ratios=[1,1.55],wspace=0.18)
pca=ad.read_h5ad(R+"results/roi_pca.h5ad"); sc.pp.scale(pca); sc.pp.pca(pca); P=pca.obsm["X_pca"].copy(); P[:,0]*=-1
var=pca.uns["pca"]["variance_ratio"]*100
tmp=pca.obs.merge(obs[["Group"]],left_on="GGO ID",right_index=True,how="left"); tmp["Group"]=tmp.Group.where(tmp.pathology!="N","N")
axD=fig.add_subplot(sub2[0]); cd={"N":STAGE_COLORS["N"],**GROUP_COLORS}
for k in ["N"]+G:
    m=(tmp.Group==k).values
    if m.sum()==0: continue
    axD.scatter(P[m,0],P[m,1],s=22,c=cd[k],edgecolor="k",lw=.3,alpha=.9,label=(f"Normal (n={m.sum()} ROIs)" if k=="N" else f"G{k[-1]} ({m.sum()} ROIs)"),zorder=2)
mu={}
for k in ["N"]+G:
    m=(tmp.Group==k).values
    if m.sum()<3: continue
    xy=P[m,:2]; mu[k]=xy.mean(0); ev,evec=np.linalg.eigh(np.cov(xy.T)); ang=np.degrees(np.arctan2(evec[1,1],evec[0,1]))
    axD.add_patch(Ellipse(mu[k],2*np.sqrt(ev[1]),2*np.sqrt(ev[0]),angle=ang,fc=cd[k],ec="none",alpha=.28,zorder=1))
for tgt,c in (("Group3",GC["Group3"]),("Group4",GC["Group4"])): axD.add_patch(FancyArrowPatch(mu["N"],mu[tgt],arrowstyle="->",mutation_scale=14,color=c,lw=1.6,zorder=4))
axD.set(xlabel=f"PC1 ({var[0]:.1f}%)",ylabel=f"PC2 ({var[1]:.1f}%)"); axD.legend(fontsize=7.5,frameon=False,title="Dots: ROIs; group = lesion-level assignment",title_fontsize=6.5,alignment="left",loc="upper left",bbox_to_anchor=(0,-.17),ncol=2,handletextpad=.2,columnspacing=.8); axD.spines[["top","right"]].set_visible(False)
subE=gridspec.GridSpecFromSubplotSpec(1,5,subplot_spec=sub2[1],wspace=0.12); hist=["AIS","MIA","IAC"]; pc=[HC[h] for h in hist]; rad=RADIO_ORDER
o2=obs[obs.radio.isin(rad)]
def draw(ax,df,title,color=None):
    empt=[]
    for i,r in enumerate(rad):
        d=df[df.radio==r]; n=len(d); b=0
        if n==0: empt.append(i); continue
        for h,c in zip(hist,pc):
            p=100*(d.pathology.astype(str)==h).mean(); ax.bar(i,p,bottom=b,color=c,width=.8,edgecolor="none"); b+=p
        ax.text(i,102,f"n={n}",ha="center",fontsize=6.5)
    if empt: ax.text(np.mean(empt),50,"no lesions",ha="center",va="center",fontsize=6.5,color="gray",rotation=90)
    ax.set_xticks(range(3)); ax.set_xticklabels(rad,fontsize=7); ax.set_ylim(0,112); ax.set_title(title,fontsize=8,pad=10,color="k"); ax.spines[["top","right"]].set_visible(False)
    if color: ax.plot([-.4,2.4],[111,111],color=color,lw=4,clip_on=False)
axs=[fig.add_subplot(subE[i]) for i in range(5)]
draw(axs[0],o2,"All lesions")
for ax,k in zip(axs[1:],G): draw(ax,o2[o2.Group==k],f"G{k[-1]} ({100*N[k]/tot:.1f}%)",GC[k]); ax.set_yticklabels([])
axs[0].set_ylabel("P(histology | radiology, group) (%)",fontsize=8)
axs[2].legend(handles=[Patch(color=c,label=h) for h,c in zip(hist,pc)],loc="upper center",bbox_to_anchor=(0.5,-0.12),ncol=3,frameon=False,fontsize=8)
fig.canvas.draw()
def letter(ax,t,dx=-0.075,dy=0.012):
    b=ax.get_position(); fig.text(b.x0+dx,b.y1+dy,t,fontsize=17,fontweight="bold")
letter(axT,"a",-0.085,0.032); letter(axB,"b",-0.03,0.004); letter(fig.axes[[i for i,x in enumerate(fig.axes) if x.get_ylabel().startswith("EMP")][0]],"c",-0.06,0.015); letter(axD,"d",-0.075,0.015); letter(axs[0],"e",-0.07,0.0)
fig.savefig(FIG+"fig5_v2.png",dpi=220,bbox_inches="tight"); fig.savefig(FIG+"fig5_v2.pdf",bbox_inches="tight",dpi=400); S.assign(Group=obs.Group).to_csv(R+"results/robustness/fig5_process_scores_det.csv"); print("done",N)
