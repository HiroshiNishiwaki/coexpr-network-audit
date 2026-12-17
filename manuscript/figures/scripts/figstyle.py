"""Shared style for Figs 1-6: colour-blind-safe colours, one font, one set of sizes, one way of saving."""
import os, matplotlib as mpl; mpl.use("Agg"); import matplotlib.pyplot as plt
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); SRC=os.path.join(HERE,"source_data")
BULK="#0072B2"; SC="#D55E00"; LEIDEN="#009E73"; HOTSPOT="#7A4FA3"; WGCNA="#595959"   # one colour per entity, in every figure
INK="#1A1A1A"; INK2="#595959"; GRID="#E3E3E3"; FILL="#F3F3F3"; MM=1/25.4; FULL=180*MM
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Liberation Sans","Helvetica"],"font.size":7,"axes.labelsize":7,"axes.titlesize":7,"xtick.labelsize":6.5,"ytick.labelsize":6.5,"legend.fontsize":6.5,
 "pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none","axes.linewidth":.6,"axes.edgecolor":INK2,"axes.labelcolor":INK,"text.color":INK,"xtick.color":INK2,"ytick.color":INK2,"xtick.labelcolor":INK,"ytick.labelcolor":INK,
 "xtick.major.width":.6,"ytick.major.width":.6,"xtick.major.size":2.5,"ytick.major.size":2.5,"axes.spines.top":False,"axes.spines.right":False,"axes.axisbelow":True,"legend.frameon":False})
def panel(fig,x,y,letter,title): fig.text(x,y,letter,fontsize=8,fontweight="bold",va="bottom",ha="left"); fig.text(x+.02,y,title,fontsize=7,va="bottom",ha="left")
def grid(ax,axis="y"): ax.grid(axis=axis,color=GRID,lw=.5); ax.tick_params(axis=axis,length=0)
def save(fig,name):
    for e,k in (("pdf",{}),("svg",{}),("png",{"dpi":300})): fig.savefig(os.path.join(HERE,f"{name}.{e}"),facecolor="white",**k)
