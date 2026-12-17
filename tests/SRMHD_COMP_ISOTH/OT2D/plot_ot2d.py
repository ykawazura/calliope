"""Density maps and signed mass drifts for the SRMHD Orszag–Tang comparison."""

import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent



def density(ax, field, norm):
    n = field.shape[0]
    d = 2*np.pi/n
    periodic = np.pad(field[:,0,:].T,((0,1),(0,1)),mode="wrap")
    im = ax.imshow(periodic,cmap="magma",norm=norm,origin="lower",
                   extent=(-d/2,2*np.pi+d/2,-d/2,2*np.pi+d/2),
                   interpolation="nearest")
    coords = [0,np.pi,2*np.pi]
    labels = ["0",r"$\pi$",r"$2\pi$"]
    ax.set(xlim=(0,2*np.pi),ylim=(0,2*np.pi),aspect="equal")
    ax.set_xticks(coords,labels)
    ax.set_yticks(coords,labels)
    return im


def panel(ax, tag):
    ax.text(-0.065,1.045,tag,fontweight="bold",transform=ax.transAxes,ha="left",va="bottom")


def make(fields):
    mpl.rcParams.update({
        "font.size":9, "font.family":"sans-serif", "font.sans-serif":["DejaVu Sans"],
        "axes.titlesize":9, "axes.labelsize":9,
        "axes.linewidth":0.65, "pdf.fonttype":42, "svg.fonttype":"none",
        "legend.frameon":False, "xtick.direction":"out", "ytick.direction":"out",
        "xtick.major.size":2.5, "ytick.major.size":2.5,
        "path.simplify":False,
    })
    roles = ["log128","strang128"] + (["strang256"] if "strang256_time" in fields else [])
    titles = {"log128":"Log, 128²","strang128":"Strang, 128²","strang256":"Strang, 256²"}
    images = {(t,role):fields[f"{role}_T{t}_rho"] for role in roles for t in ("3","6")}
    norm = mpl.colors.Normalize(min(a.min() for a in images.values()),max(a.max() for a in images.values()))
    fig = plt.figure(figsize=(7.0,6.55))
    density_grid = fig.add_gridspec(2,len(roles),left=.13,right=.90,bottom=.355,top=.936,wspace=.18,hspace=.17)
    light = "#626874"
    colors = {"log128":"#30333b","legacy256":light,"strang128":"#6747a2","strang256":"#006b62"}
    style = {"log128":"-","legacy256":"--","strang128":"-","strang256":"--"}
    panels = []
    for row,t in enumerate(("3","6")):
        for col,role in enumerate(roles):
            ax = fig.add_subplot(density_grid[row,col])
            im = density(ax,images[t,role],norm)
            panel(ax,chr(97+len(panels)))
            panels.append(ax)
            if row == 0:
                ax.set_title(titles[role],pad=6)
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel(r"$x$",labelpad=0)
            if col:
                ax.tick_params(labelleft=False)
            else:
                ax.set_ylabel(r"$y$",labelpad=0)
                fig.text(.025,ax.get_position().y0+ax.get_position().height/2,
                         rf"$t_{{\rm p}}={t}$",rotation=90,rotation_mode="anchor",ha="center",va="center")
    cb = fig.add_axes([.926,.429,.017,.432],label="<colorbar density>")
    bar = fig.colorbar(im,cax=cb)
    bar.ax.set_title(r"$\rho$",pad=4)
    bar.ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(5))
    mass_grid = fig.add_gridspec(1,2,left=.13,right=.90,bottom=.087,top=.278,wspace=.33)
    for i,scale in enumerate((100,1e6)):
        ax = fig.add_subplot(mass_grid[0,i])
        panel(ax,chr(97+len(panels)))
        panels.append(ax)
        chosen = ["log128","legacy256",*roles[1:]] if i == 0 else roles[1:]
        for role in chosen:
            t,d = fields[f"{role}_time"],fields[f"{role}_mass"]
            assert np.all(np.diff(t)>0) and np.isfinite(d).all()
            ax.plot(t,scale*d,color=colors[role],ls=style[role],lw=1.15,
                    label="Log, 256² (archive)" if role == "legacy256" else titles[role])
        ax.set(xlim=(0,6),xticks=(0,1,2,3,4,5,6),xlabel=r"$t_{\rm p}$")
        ax.set_ylabel(r"$\Delta M/M_0$ (%)" if i == 0 else r"$10^6\,\Delta M/M_0$")
        ax.spines[["top","right"]].set_visible(False)
        ax.legend(loc="lower left" if i == 0 else "upper right",fontsize=7.5,ncols=1)
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(5))
    return fig,panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "figdata/density_and_mass.npz")
    parser.add_argument("--output", type=Path, default=HERE / "fig/srmhd_ot2d.pdf")
    args = parser.parse_args()
    with np.load(args.data, allow_pickle=False) as fields:
        fig, _ = make(fields)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
