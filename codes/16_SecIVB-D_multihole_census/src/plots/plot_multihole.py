"""Figures of the census of multi-hole two-level systems of the stripe glass (two plots that are not figures of the paper).

Purpose
    Draws two figures from small stored files: (1) one two-hole two-level system (charge in the two wells and the
    classical energies of the two orders of hopping), (2) the density of two-level systems of one, two and three
    holes against the level splitting at a wall hop of 1 meV, for the pseudopotential (label WB1) and Thomas-Fermi
    (label WT1).
    With --recount it rebuilds spectrum.csv from the block files of a run: the 16 files
    multi_summary_<set>q3*.npz written by src/stripes/multi_merge.py.
Inputs
    data/plots/two_hole_WB1q3_seed1_wall15.json, data/plots/spectrum.csv
    with --recount: data/stripes/multi_pool_1024_WB1_WT1_20261126-031919.json and the folder given by --archive
    (the folder "stripes" of a run, with results/<set>/multi_summary_*.npz)
Outputs
    output/plots/fig_multihole_pair_20261203-224736.pdf, output/plots/fig_multihole_spectra_20261203-224736.pdf
    with --recount: output/plots/spectrum.csv (copy it into a copy of data/plots to draw from it)
Usage
    python3 src/plots/plot_multihole.py [--recount --archive <folder stripes of a run>]
Authors: see the paper.
"""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]            # the folder of this package item
HERE = ROOT/"data"/"plots"                            # stored inputs
OUT = ROOT/"output"/"plots"                           # everything this script writes
OUT.mkdir(parents=True, exist_ok=True)
STAMP = "20261203-224736"
KB = 8.617333e-5  # eV/K, the value used in the production code
ARCHIVE = Path("stripes")  # the folder "stripes" of a run, given with --archive
PALETTE = ("#283e61", "#a23e23", "#16745c")
STYLE = {"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
         "axes.labelsize": 9, "axes.titlesize": 10, "legend.fontsize": 8,
         "pdf.fonttype": 42, "xtick.direction":"out", "ytick.direction":"out"}

def recount(root):
    summary=json.loads((ROOT/"data"/"stripes"/"multi_pool_1024_WB1_WT1_20261126-031919.json").read_text())
    with (OUT/"spectrum.csv").open("w",newline="") as out:
        writer=csv.writer(out)
        writer.writerow(["ensemble","holes","lower_K","upper_K","count","per_eV_per_Cu","block_SE_per_eV_per_Cu"])
        for name,record in summary.items():
            blocks=[]
            samples=[]
            for f in record["files"]:
                p=root/f.replace("multi_numbers_","multi_summary_").replace(".json",".npz")
                with np.load(p,allow_pickle=False) as d:
                    assert d["L"]==200 and len(d["seeds"])==128
                    samples.extend(d["seeds"].tolist())
                    edges=d["E_edges_K"]
                    start=np.flatnonzero(np.isclose(edges,.1))[0]
                    bins=edges[start:start+17:2]
                    assert np.isclose(bins[-1],10) and d["tw_meV"][1]==1
                    hist=d["q_hist_sum"]
                    # Underflow lives in column 0. All one-hole pairs enter;
                    # for groups with two or three holes every hole must move.
                    series=np.stack([hist[0,0,1],hist[1,2,1],hist[2,2,1]])
                    blocks.append(series[:,start+1:start+17].reshape(3,8,2).sum(axis=2))
            assert sorted(samples)==list(range(1,1025))
            b=np.stack(blocks)
            block_density=b/(np.diff(bins)*KB*40000*128)
            totals=b.sum(axis=0)
            density=block_density.mean(axis=0)
            se=block_density.std(axis=0,ddof=1)/np.sqrt(len(blocks))
            for n,key in enumerate(("one","two","three")):
                assert totals[n].sum()==record["quantum"]["tw_1_meV"][key]["count"]
                for k,count in enumerate(totals[n]):
                    writer.writerow([name,n+1,bins[k],bins[k+1],count,density[n,k],se[n,k]])

def plot_pair():
    d=json.loads((HERE/"two_hole_WB1q3_seed1_wall15.json").read_text())
    y=np.array(d["segment_y"])
    fig,(left,right)=plt.subplots(1,2,figsize=(7.0,2.5),layout="constrained",
                                  gridspec_kw={"width_ratios":[1.04,1]})
    for state,offset,col in (("A",-.16,PALETTE[0]),("B",.16,PALETTE[1])):
        profiles=d["profiles"]
        prob=np.add(profiles[f"well_{state}_hole1"],profiles[f"well_{state}_hole2"])
        assert abs(sum(prob)-2)<1e-9
        left.bar(y+offset,prob,width=.30,color=col,label=f"Well {state}")
    left.set(xlabel="Site along the wall, $y/a$",ylabel="Hole occupation",
             xticks=y,yticks=[0,.5,1],ylim=(0,1.12),title="(a)  Charge in the two wells")
    left.legend(frameon=False,loc="upper right")
    delta=d["classical_dominant_B_minus_A_meV"]
    for move,color in zip(d["one_hole_partial_moves"],(PALETTE[2],PALETTE[0])):
        mid=move["energy_above_dominant_A_meV"]
        right.plot([0,1,2],[0,mid,delta],color=color,lw=1.45,marker="o",ms=3.8)
        positions=", ".join(map(str,move["y_positions"]))
        right.annotate(f"({positions})  {mid:.1f}",(1,mid),xytext=(1,5),textcoords="offset points",
                       ha="center",color=color,fontsize=8)
    right.annotate("0.484",(2,delta),xytext=(-2,8),textcoords="offset points",ha="right",fontsize=8)
    right.set(xticks=[0,1,2],xticklabels=["(64, 66)","One hole\nmoved","(63, 65)"],
              ylabel="Classical energy above A (meV)",xlim=(-.13,2.13),ylim=(-1.8,40),
              title="(b)  Two orders of hopping")
    fig.savefig(OUT/f"fig_multihole_pair_{STAMP}.pdf")
    plt.close(fig)

def plot_spectra():
    with (HERE/"spectrum.csv").open() as f:
        rows=list(csv.DictReader(f))
    fig,axes=plt.subplots(1,2,figsize=(7.0,2.65),layout="constrained",sharex=True)
    for ax,name,title in zip(axes,("WB1","WT1"),("(a)  Coulomb pseudopotential","(b)  Thomas–Fermi")):
        for n,(col,marker,label) in enumerate(zip(PALETTE,("o","s","^"),("One hole","Two holes","Three holes")),1):
            items=[r for r in rows if r["ensemble"]==name and int(r["holes"])==n]
            x=np.sqrt([float(r["lower_K"])*float(r["upper_K"]) for r in items])
            val=[float(r["per_eV_per_Cu"]) for r in items]
            err=[float(r["block_SE_per_eV_per_Cu"]) for r in items]
            ax.errorbar(x,val,yerr=err,marker=marker,color=col,label=label,lw=1.2,
                        ms=4.0,capsize=2,elinewidth=.85)
        ax.set(xscale="log",xticks=[.1,.3,1,3,10],xticklabels=["0.1","0.3","1","3","10"],
               xlabel=r"Level splitting $E/k_{\rm B}$ (K)",xlim=(.09,11),title=title)
        ax.set_ylim(bottom=0)
        ax.grid(axis="y",color="#e0e0e0",lw=.55)
    axes[0].set_ylabel(r"Density (eV$^{-1}$ per Cu)")
    axes[0].legend(frameon=False,loc="upper left",handlelength=1.5)
    fig.savefig(OUT/f"fig_multihole_spectra_{STAMP}.pdf")
    plt.close(fig)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recount",action="store_true")
    parser.add_argument("--archive",type=Path,default=ARCHIVE)
    args=parser.parse_args()
    if args.recount:
        recount(args.archive)
    with plt.rc_context(STYLE):
        plot_pair()
        plot_spectra()
