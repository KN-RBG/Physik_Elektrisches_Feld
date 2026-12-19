"""Potenzial, Äquipotenziallinien und Potenzialsonden – Kursstufe (1.10).
Python 3, NumPy, Matplotlib, Tkinter. --test: Modelltests.
Idealmodelle: homogenes Kondensatorfeld / Wasserwanne, Punktladungen im Vakuum.
"""
import math
import re
import sys
import tkinter as tk
from tkinter import ttk
from dataclasses import dataclass
from decimal import Decimal, ROUND_HALF_UP, InvalidOperation
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.colors import Normalize
from matplotlib.patches import Circle

K=8.9875517923e9
D=20. # cm
CUT=.85 # cm, only visualization / sampling exclusion
BLUE="#1765a3";RED="#c83d42";GREEN="#14804a";PURPLE="#8854a1";ORANGE="#d97727";INK="#344550";GRAY="#748894"
MODES=("Plattenkondensator / Flammensonde","Wasserwanne (Idealmodell)","Punktladungen")
PRESETS=("Einzelne Punktladung","Dipol","Gleichnamige Ladungen","Drei Punktladungen")
def fmt(x,n=2):
    if not math.isfinite(float(x)):return "—"
    if abs(x)<.5*10**(-n):x=0.
    return f"{x:.{n}f}".replace(".",",")
def tick(x):
    if not math.isfinite(float(x)):return "—"
    if abs(x)<1e-10:return "0"
    if abs(x)>=1e5 or abs(x)<.001:
        e=math.floor(math.log10(abs(x)))
        return fmt(x/10**e)+"·10"+str(e).translate(str.maketrans("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{x:.4g}".replace(".",",")
TICK=FuncFormatter(lambda x,_:tick(x))
def parse(raw,lo,hi):
    s=raw.strip()
    if not re.fullmatch(r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)",s):raise ValueError("Bitte eine Zahl eingeben.")
    try:
        v=Decimal(s.replace(",","."))
        if not v.is_finite() or not Decimal(str(lo))<=v<=Decimal(str(hi)):raise ValueError(f"Zulässig: {fmt(lo)} bis {fmt(hi)}.")
        return float(v.quantize(Decimal(".01"),rounding=ROUND_HALF_UP))
    except InvalidOperation as exc:raise ValueError("Ungültige Zahl.") from exc

@dataclass
class Model:
    mode:int=0
    preset:int=1
    voltage:float=4. # kV
    water:float=30. # V
    q1:float=4. # nC
    q2:float=-4.
    q3:float=3.
    rx:float=0.
    ry:float=0.
    ax:float=4.
    ay:float=-4.
    bx:float=10.
    by:float=3.
    two:bool=False
    flame:bool=True
    @property
    def U(self):return self.voltage*1000 if self.mode==0 else self.water
    @property
    def divisor(self):return 1000. if self.mode==0 else 1.
    @property
    def unit(self):return "kV" if self.mode==0 else "V"
    @property
    def R(self):return (self.rx,self.ry)
    @property
    def A(self):return (self.ax,self.ay)
    @property
    def B(self):return (self.bx,self.by)
    def charges(self):
        if self.preset==0:return [(10.,0.,self.q1)]
        if self.preset in (1,2):return [(6.,0.,self.q1),(14.,0.,self.q2)]
        return [(5.,-3.,self.q1),(15.,-3.,self.q2),(10.,5.,self.q3)]
    def raw(self,x,y):
        """Unshifted potential in V; field components in V/m.
        Plate: negative left, positive right. Point: reference infinity."""
        x,y=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float))
        if self.mode!=2:return self.U*x/D,np.full_like(x,-self.U/(D*.01)),np.zeros_like(x)
        p=np.zeros_like(x);ex=np.zeros_like(x);ey=np.zeros_like(y);mask=np.zeros_like(x,dtype=bool)
        for cx,cy,q in self.charges():
            if q==0:continue
            dx=(x-cx)*.01;dy=(y-cy)*.01;r=np.hypot(dx,dy)
            mask|=r<CUT*.01
            r=np.maximum(r,1e-12);f=K*q*1e-9
            p+=f/r;ex+=f*dx/r**3;ey+=f*dy/r**3
        return tuple(np.where(mask,np.nan,z) for z in (p,ex,ey))
    def ref(self):return float(self.raw(*self.R)[0])
    def phi(self,x,y):return self.raw(x,y)[0]-self.ref()
    def probe(self,pt):
        p,ex,ey=map(float,self.raw(*pt))
        return p-self.ref(),ex,ey
    def difference(self):
        # Difference independent of reference, even if R is masked.
        return float(self.raw(*self.B)[0]-self.raw(*self.A)[0]) if self.two else float(self.phi(*self.B))
    def reading(self,pt):
        if self.mode==0 and not self.flame and not (abs(pt[0])<1e-9 or abs(pt[0]-D)<1e-9):return math.nan
        return float(self.phi(*pt))
    def measured_difference(self):
        if self.mode==0 and not self.flame:
            if not math.isfinite(self.reading(self.B)) or (self.two and not math.isfinite(self.reading(self.A))):return math.nan
        return self.difference()

def prep(ax,title,xlabel="",ylabel=""):
    ax.clear();ax.set_title(title,loc="left",fontweight="bold",fontsize=11)
    ax.set_xlabel(xlabel);ax.set_ylabel(ylabel);ax.grid(alpha=.21)
    ax.xaxis.set_major_formatter(TICK);ax.yaxis.set_major_formatter(TICK)

def fieldmap(ax,m,show_equip=True,show_vectors=True,show_color=True):
    prep(ax,MODES[m.mode],r"$x$ / cm",r"$y$ / cm")
    ax.set_xlim(0,D);ax.set_ylim(-10,10);ax.set_aspect("equal",adjustable="box")
    xx,yy=np.meshgrid(np.linspace(0,D,181),np.linspace(-10,10,181))
    raw,_,_=m.raw(xx,yy);ref=m.ref();valid=math.isfinite(ref);v=(raw-ref)/m.divisor if valid else raw/m.divisor
    finite=v[np.isfinite(v)]
    if not finite.size:finite=np.array([0.])
    # symmetric color normalization about reference; clip extreme colors only,
    # contour values and probe readings remain physical.
    vmax=max(float(np.percentile(abs(finite),95)),.001)
    if show_color:ax.pcolormesh(xx,yy,np.ma.masked_invalid(v),cmap="coolwarm",norm=Normalize(-vmax,vmax,clip=True),shading="auto",alpha=.72,zorder=1,rasterized=True)
    lo,hi=np.percentile(finite,[3,97])
    if show_equip and hi-lo>1e-9:
        levels=MaxNLocator(nbins=8,steps=[1,2,2.5,5,10]).tick_values(lo,hi)
        levels=[z for z in levels if lo<z<hi and abs(z)>1e-10]
        if levels:
            cs=ax.contour(xx,yy,np.ma.masked_invalid(v),levels=levels,colors="#42586b",linewidths=.9,alpha=.85,zorder=3)
            ax.clabel(cs,inline=True,fontsize=7.5,fmt=lambda z:tick(z),inline_spacing=3)
        if lo<0<hi:ax.contour(xx,yy,np.ma.masked_invalid(v),levels=[0],colors=GREEN,linewidths=2,zorder=4)
    if show_vectors:
        xg,yg=np.meshgrid(np.linspace(.7,19.3,15),np.linspace(-9.3,9.3,15));_,ex,ey=m.raw(xg,yg);mag=np.hypot(ex,ey)
        validmag=mag[np.isfinite(mag)];scale=max(np.percentile(validmag,75),1e-12) if len(validmag) else 1.
        mult=.85/np.maximum(np.maximum(scale,mag),1e-12)
        mask=np.isfinite(mag)&(mag>1e-10)
        if np.any(mask):ax.quiver(xg[mask],yg[mask],(ex*mult)[mask],(ey*mult)[mask],angles="xy",scale_units="xy",scale=1,pivot="mid",color=BLUE,alpha=.65,width=.0035,zorder=5)
    if m.mode!=2:
        for x,c,s in [(0,BLUE,"−"),(D,RED,"+")]:
            if m.U==0:c=GRAY;s="0"
            ax.plot([x,x],[-9.8,9.8],lw=6,color=c,solid_capstyle="butt",zorder=6)
            for y in np.linspace(-9,9,7):ax.text(x+(.45 if x==0 else -.45),y,s,color=c,ha="center",va="center",fontsize=9,zorder=7)
    else:
        for i,(x,y,q) in enumerate(m.charges(),1):
            c=RED if q>0 else BLUE if q<0 else GRAY
            ax.add_patch(Circle((x,y),CUT,fc="white",ec=GRAY,ls=":",lw=1,zorder=6)) if q else None
            ax.add_patch(Circle((x,y),.45,fc=c,ec="white",lw=1,zorder=7))
            ax.text(x,y,"+" if q>0 else "−" if q<0 else "0",color="white",weight="bold",ha="center",va="center",zorder=8)
            ax.text(x,y-.95,f"Q{i}",ha="center",va="top",color=INK,fontsize=9,zorder=8,bbox=dict(fc="white",ec="none",alpha=.8,pad=.3))
    # Independent reference, probes; distinguish co-located points with label offsets.
    sensors=[("R",m.R,GREEN,"s"),("B",m.B,PURPLE,"o")]
    if m.two:sensors.insert(1,("A",m.A,ORANGE,"o"))
    for name,p,c,marker in sensors:
        ax.plot(*p,marker,ms=8,mfc="white",mec=c,mew=2,zorder=10,clip_on=False)
        shift=(-9,9) if name=="A" else (9,9) if name=="B" else (9,-12)
        if p[0]<5:shift=(9,shift[1])
        elif p[0]>15:shift=(-9,shift[1])
        if p[1]>8:shift=(shift[0],-12)
        pv=float(m.phi(*p))
        ax.annotate(name+"  "+(fmt(pv/m.divisor)+" "+m.unit if math.isfinite(pv) else "—")+(" (theor.)" if name!="R" and m.mode==0 and not m.flame and not math.isfinite(m.reading(p)) else ""),p,xytext=shift,textcoords="offset points",ha="left" if shift[0]>0 else "right",va="center",color=c,fontsize=9,weight="bold",zorder=12,
                    bbox=dict(fc="white",ec="none",alpha=.9,pad=1))
    # Small legend in title strip rather than overlay contour region.
    ax.text(.02,.015,("φ relativ zu R · " if valid else "R im Nahbereich: φ relativ zu ∞ · ")+m.unit,transform=ax.transAxes,
            fontsize=8,color=INK,zorder=12,bbox=dict(fc="white",ec="none",alpha=.86,pad=1.2))
    if m.mode==0 and not m.flame:
        ax.text(.5,.965,"Flamme aus – kein verlässlicher Messwert im Feld",transform=ax.transAxes,ha="center",va="top",fontsize=9,color=ORANGE,zorder=13,bbox=dict(fc="white",ec="none",alpha=.9,pad=1.2))

def profile(ax,m):
    prep(ax,"Potenzialverlauf entlang x",r"$x$ / cm",r"$\varphi$ / "+m.unit)
    xs=np.linspace(0,D,501);ref=m.ref();valid=math.isfinite(ref)
    if not valid:
        ax.text(.5,.5,"Bezugspunkt R im ausgeblendeten Nahbereich.\nBitte R verschieben.",ha="center",va="center",transform=ax.transAxes)
        ax.set_xlim(0,D);ax.set_yticks([]);return
    pb=m.phi(xs,m.by)/m.divisor
    ax.plot(xs,pb,color=PURPLE,lw=2,label=r"$y=y_B$ ("+fmt(m.by,1)+" cm)")
    if m.two and abs(m.ay-m.by)>1e-9:
        ax.plot(xs,m.phi(xs,m.ay)/m.divisor,color=ORANGE,lw=1.6,ls="--",label=r"$y=y_A$ ("+fmt(m.ay,1)+" cm)")
    ax.axhline(0,color=GREEN,lw=1,ls=":",label=r"$\varphi_R=0$")
    for p,c,n in [(m.B,PURPLE,"B")]+([(m.A,ORANGE,"A")] if m.two else []):
        v=float(m.phi(*p))/m.divisor
        if math.isfinite(v):
            ax.plot(p[0],v,"o",color=c,ms=7,zorder=7)
            ax.axvline(p[0],color=c,lw=.8,ls=":",alpha=.7)
    ax.set_xlim(0,D);ax.legend(fontsize=8,loc="best")
    vals=np.concatenate([np.asarray(pb).ravel(),np.asarray(m.phi(xs,m.ay)/m.divisor).ravel()] if m.two else [np.asarray(pb).ravel()])
    good=vals[np.isfinite(vals)]
    if good.size and np.ptp(good)<1e-9:
        pad=max(abs(float(good[0]))*.12,.1);ax.set_ylim(good[0]-pad,good[0]+pad)

def potential_bars(ax,m):
    prep(ax,"Potenziale und Spannungsdifferenz","",r"$\varphi$ / "+m.unit)
    ref=m.ref();a=float(m.phi(*m.A))/m.divisor if m.two else 0.;b=float(m.phi(*m.B))/m.divisor
    vals=[0.,a,b] if m.two else [0.,b];labs=["R","A","B"] if m.two else ["R","B"];cols=[GREEN,ORANGE,PURPLE] if m.two else [GREEN,PURPLE]
    if not math.isfinite(ref):
        ax.text(.5,.5,"Bezugspunkt R verschieben",ha="center",va="center",transform=ax.transAxes);ax.set_xticks([]);ax.set_yticks([]);return
    good=[v for v in vals if math.isfinite(v)];span=max(max(abs(v) for v in good),.1);lo=min(0,*good)-.25*span;hi=max(0,*good)+.3*span
    ax.set_xlim(-.65,len(vals)-.1);ax.set_ylim(lo,hi);ax.axhline(0,color=GRAY,lw=.8)
    for i,(v,c) in enumerate(zip(vals,cols)):
        if math.isfinite(v):
            ax.bar(i,v,color=c,width=.44,zorder=3)
            ax.plot(i,v,"o",color=c,ms=5,zorder=4)
            ax.annotate(fmt(v),(i,v),xytext=(0,7 if v>=0 else -7),textcoords="offset points",ha="center",va="bottom" if v>=0 else "top",fontsize=9,color=c)
        else:ax.text(i,0,"—",color=c,ha="center",va="bottom")
    from matplotlib.ticker import FixedLocator,FixedFormatter
    ax.xaxis.set_major_locator(FixedLocator(range(len(vals))));ax.xaxis.set_major_formatter(FixedFormatter(labs))
    diff=m.difference()/m.divisor
    if math.isfinite(a) and math.isfinite(b) and abs(b-a)>span*.02:
        xpos=len(vals)-.5
        ax.annotate("",xy=(xpos,b),xytext=(xpos,a),arrowprops=dict(arrowstyle="<->",color=INK,lw=1.4))
        ax.text(xpos-.08,(a+b)/2,r"$U_{"+("AB" if m.two else "RB")+"}$",ha="right",va="center",fontsize=10,color=INK,
                bbox=dict(fc="white",ec="none",alpha=.9,pad=.3))
    ax.text(.02,.98,r"$U_{"+("AB" if m.two else "RB")+r"}=\varphi_B-\varphi_{"+("A" if m.two else "R")+"}$ = "+fmt(diff)+" "+m.unit,transform=ax.transAxes,va="top",fontsize=10,
            bbox=dict(fc="white",ec="none",alpha=.9,pad=1.2))

def landscape(ax,m):
    """Optional 3-D potential surface, clipped only for visualization."""
    ax.clear();ax.set_title("Potenziallandschaft (3D, begrenzte Höhe)" if m.mode==2 else "Potenziallandschaft (3D)",loc="left",fontweight="bold",fontsize=11)
    xx,yy=np.meshgrid(np.linspace(0,D,65),np.linspace(-10,10,65));v=m.phi(xx,yy)/m.divisor
    finite=v[np.isfinite(v)]
    if len(finite):
        lim=max(np.percentile(abs(finite),95) if m.mode==2 else np.max(abs(finite)),.01);z=np.clip(v,-lim,lim)
        ax.plot_surface(xx,yy,z,cmap="coolwarm",vmin=-lim,vmax=lim,linewidth=0,antialiased=True,alpha=.9)
    else:ax.text2D(.15,.55,"Bezugspunkt verschieben.",transform=ax.transAxes)
    ax.set_xlabel(r"$x$ / cm");ax.set_ylabel(r"$y$ / cm");ax.set_zlabel(r"$\varphi$ / "+m.unit)
    ax.set_xlim(0,D);ax.set_ylim(-10,10);ax.xaxis.set_major_formatter(TICK);ax.yaxis.set_major_formatter(TICK);ax.zaxis.set_major_formatter(TICK);ax.view_init(29,-55)

class App:
    def __init__(self,root):
        self.root=root;root.title("Potenzial und Äquipotenziallinien – Physik Kursstufe")
        root.geometry("1370x880");root.minsize(1000,700)
        self.vars={k:tk.DoubleVar(value=v) for k,v in vars(Model()).items() if k not in ("mode","preset","two","flame")}
        self.mode=tk.IntVar(value=0);self.preset=tk.IntVar(value=1);self.two=tk.BooleanVar(value=False);self.flame=tk.BooleanVar(value=True)
        self.equip=tk.BooleanVar(value=True);self.vectors=tk.BooleanVar(value=True);self.colors=tk.BooleanVar(value=True);self.surface=tk.BooleanVar(value=False)
        self.status=tk.StringVar();self.results=tk.StringVar();self.note=tk.StringVar();self.summary=tk.StringVar()
        self.job=None;self.drag=None;self.surface_active=False
        self.build();self.change_mode()
    def slider(self,parent,key,title,lo,hi,unit):
        var=self.vars[key];row=ttk.Frame(parent);row.pack(fill="x",pady=(3,0));ttk.Label(row,text=title).pack(side="left")
        sv=tk.StringVar(value=fmt(var.get()));ttk.Label(row,text=unit).pack(side="right",padx=(3,0))
        entry=ttk.Entry(row,width=7,justify="right",textvariable=sv);entry.pack(side="right")
        def sync(*_):sv.set(fmt(var.get()))
        var.trace_add("write",sync)
        def apply(value):
            v=round(max(lo,min(hi,float(value))),2)
            if abs(var.get()-v)>1e-10:var.set(v)
            sync();self.schedule()
        def commit(event=None):
            try:v=parse(sv.get(),lo,hi)
            except ValueError as exc:self.status.set(title+": "+str(exc));sync()
            else:self.status.set("");apply(v)
            if event is not None and event.keysym=="Return":entry.selection_range(0,"end");return "break"
        def esc(_):sync();self.status.set("");return "break"
        def change(v):self.status.set("");apply(v)
        entry.bind("<Return>",commit);entry.bind("<FocusOut>",commit);entry.bind("<Escape>",esc)
        ttk.Scale(parent,variable=var,from_=lo,to=hi,command=change).pack(fill="x",pady=(0,2))
    def build(self):
        main=ttk.Frame(self.root,padding=10);main.pack(fill="both",expand=True)
        sidebar=ttk.Frame(main);sidebar.pack(side="left",fill="y",padx=(0,12))
        sc=tk.Canvas(sidebar,width=330,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
        sc.pack(side="left",fill="y",expand=True);bar=ttk.Scrollbar(sidebar,orient="vertical",command=sc.yview);bar.pack(side="right",fill="y");sc.configure(yscrollcommand=bar.set)
        controls=ttk.Frame(sc);win=sc.create_window((0,0),window=controls,anchor="nw")
        controls.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
        sc.bind("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units"))
        model=ttk.LabelFrame(controls,text="Feldmodell",padding=7);model.pack(fill="x",pady=3)
        for i,name in enumerate(MODES):ttk.Radiobutton(model,text=name,value=i,variable=self.mode,command=self.change_mode).pack(anchor="w")
        self.plateframe=ttk.Frame(model);self.slider(self.plateframe,"voltage","Spannung 𝑈₀",0,6,"kV")
        ttk.Checkbutton(self.plateframe,text="Flammensonde aktiv",variable=self.flame,command=self.schedule).pack(anchor="w")
        self.waterframe=ttk.Frame(model);self.slider(self.waterframe,"water","Spannung 𝑈₀",0,60,"V")
        self.chargeframe=ttk.Frame(model)
        self.combo=ttk.Combobox(self.chargeframe,values=PRESETS,state="readonly");self.combo.current(1);self.combo.pack(fill="x")
        self.combo.bind("<<ComboboxSelected>>",self.change_preset)
        self.qframes=[]
        for i in range(1,4):
            qf=ttk.Frame(self.chargeframe);self.slider(qf,"q"+str(i),"Ladung 𝑄"+str(i),-10,10,"nC");self.qframes.append(qf)
        probe=ttk.LabelFrame(controls,text="Sonden und Bezugspunkt",padding=7);probe.pack(fill="x",pady=3)
        ttk.Checkbutton(probe,text="Zwei unabhängige Sonden A und B",variable=self.two,command=self.change_probes).pack(anchor="w")
        self.rframe=ttk.Frame(probe);self.rframe.pack(fill="x")
        ttk.Label(self.rframe,text="Bezugspunkt R (φ = 0 V)",foreground=GREEN).pack(anchor="w")
        self.slider(self.rframe,"rx","𝑥_R",0,20,"cm");self.slider(self.rframe,"ry","𝑦_R",-10,10,"cm")
        self.aframe=ttk.Frame(probe);ttk.Label(self.aframe,text="Sonde A",foreground=ORANGE).pack(anchor="w")
        self.slider(self.aframe,"ax","𝑥_A",0,20,"cm");self.slider(self.aframe,"ay","𝑦_A",-10,10,"cm")
        self.bframe=ttk.Frame(probe);self.bframe.pack(fill="x");ttk.Label(self.bframe,text="Sonde B",foreground=PURPLE).pack(anchor="w")
        self.slider(self.bframe,"bx","𝑥_B",0,20,"cm");self.slider(self.bframe,"by","𝑦_B",-10,10,"cm")
        ttk.Label(probe,text="R, A und B auch im Feldbild verschiebbar.",wraplength=300).pack(anchor="w")
        display=ttk.LabelFrame(controls,text="Darstellung",padding=7);display.pack(fill="x",pady=3)
        for title,var in [("Äquipotenziallinien",self.equip),("Feldvektoren",self.vectors),("Potenzialfarben",self.colors),("3D-Potenziallandschaft",self.surface)]:
            ttk.Checkbutton(display,text=title,variable=var,command=self.schedule).pack(anchor="w")
        ttk.Button(display,text="Ausgangszustand",command=self.reset).pack(fill="x",pady=(3,0))
        ttk.Label(controls,textvariable=self.status,foreground="#a14d16",wraplength=300).pack(fill="x")
        out=ttk.LabelFrame(controls,text="Auswertung",padding=7);out.pack(fill="x",pady=3)
        ttk.Label(out,textvariable=self.results,justify="left",wraplength=300).pack(anchor="w")
        ttk.Label(controls,textvariable=self.note,justify="left",wraplength=305).pack(fill="x",pady=4)
        plot=ttk.Frame(main);plot.pack(side="right",fill="both",expand=True)
        ttk.Label(plot,textvariable=self.summary,justify="left",font=("TkDefaultFont",11)).pack(side="bottom",fill="x",pady=(4,0))
        self.fig=Figure(figsize=(10.5,8),dpi=100)
        self.gs=self.fig.add_gridspec(2,2,width_ratios=[1.15,1],wspace=.31,hspace=.38)
        self.mapax=self.fig.add_subplot(self.gs[:,0]);self.prof=self.fig.add_subplot(self.gs[0,1]);self.low=self.fig.add_subplot(self.gs[1,1])
        self.fig.subplots_adjust(left=.085,right=.97,bottom=.085,top=.94)
        self.canvas=FigureCanvasTkAgg(self.fig,master=plot);self.canvas.get_tk_widget().pack(fill="both",expand=True)
        self.canvas.mpl_connect("button_press_event",self.press);self.canvas.mpl_connect("motion_notify_event",self.move)
        self.canvas.mpl_connect("button_release_event",lambda e:setattr(self,"drag",None))
    def model(self):
        return Model(**{k:v.get() for k,v in self.vars.items()},mode=self.mode.get(),preset=self.preset.get(),two=self.two.get(),flame=self.flame.get())
    def change_qframes(self):
        n=(1,2,2,3)[self.preset.get()]
        for f in self.qframes:f.pack_forget()
        for f in self.qframes[:n]:f.pack(fill="x")
    def change_preset(self,event=None):
        self.preset.set(self.combo.current());q=(4,4,3) if self.preset.get()==2 else (4,-4,3)
        for i,v in enumerate(q,1):self.vars["q"+str(i)].set(v)
        self.change_qframes();self.schedule()
    def change_mode(self):
        for f in [self.plateframe,self.waterframe,self.chargeframe]:f.pack_forget()
        [self.plateframe,self.waterframe,self.chargeframe][self.mode.get()].pack(fill="x",pady=(4,0))
        self.change_qframes();self.status.set("");self.schedule()
    def change_probes(self):
        self.aframe.pack_forget()
        if self.two.get():self.aframe.pack(fill="x",before=self.bframe)
        self.drag=None;self.schedule()
    def reset(self):
        mode=self.mode.get()
        for k,v in vars(Model()).items():
            if k in self.vars:self.vars[k].set(v)
        self.mode.set(mode);self.preset.set(1);self.combo.current(1);self.two.set(False);self.flame.set(True)
        self.equip.set(True);self.vectors.set(True);self.colors.set(True);self.surface.set(False)
        self.change_probes();self.change_mode()
    def press(self,e):
        if e.inaxes!=self.mapax or e.button!=1 or e.xdata is None:return
        m=self.model();candidates=[("r",m.R),("b",m.B)]+([("a",m.A)] if m.two else [])
        def dist(p):return np.linalg.norm(self.mapax.transData.transform(p)-[e.x,e.y])
        k,p=min(candidates,key=lambda v:dist(v[1]))
        if dist(p)<=14:self.drag=k
    def move(self,e):
        if self.drag is None or e.inaxes!=self.mapax or e.xdata is None or e.ydata is None:return
        self.vars[self.drag+"x"].set(round(min(D,max(0,e.xdata)),2));self.vars[self.drag+"y"].set(round(min(10,max(-10,e.ydata)),2));self.schedule()
    def schedule(self):
        if self.job is not None:self.root.after_cancel(self.job)
        self.job=self.root.after(25,self.redraw)
    def redraw(self):
        self.job=None;m=self.model()
        fieldmap(self.mapax,m,self.equip.get(),self.vectors.get(),self.colors.get());profile(self.prof,m)
        if self.surface_active!=self.surface.get():
            self.low.remove();self.low=self.fig.add_subplot(self.gs[1,1],projection="3d" if self.surface.get() else None);self.surface_active=self.surface.get()
        if self.surface.get():landscape(self.low,m)
        else:potential_bars(self.low,m)
        pvA=m.reading(m.A)/m.divisor;pvB=m.reading(m.B)/m.divisor;diff=m.measured_difference()/m.divisor
        isref=math.isfinite(m.ref())
        sub="AB" if m.two else "RB";u=m.unit
        text=("φ_R = 0 "+u if isref else "φ_R: Bezug im Nahbereich") + "\n"
        if m.two:text+=f"φ_A = {fmt(pvA)} {u}\n"
        text+=f"φ_B = {fmt(pvB)} {u}\n𝑈_{sub} = {fmt(diff)} {u}\n"
        _,ex,ey=m.probe(m.B);text+=f"\nFeld an B:\n𝑬ₓ = {fmt(ex/1000)} kV/m\n𝑬ᵧ = {fmt(ey/1000)} kV/m\n|𝑬| = {fmt(math.hypot(ex,ey)/1000)} kV/m"
        self.results.set(text)
        summary=(f"φ_R = 0 {u}" if isref else "R im Nahbereich")
        if m.two:summary+=f"     φ_A = {fmt(pvA)} {u}"
        summary+=f"     φ_B = {fmt(pvB)} {u}     𝑈_{sub} = {fmt(diff)} {u}"
        self.summary.set(summary+"\nMessrichtung: "+("A → B (φ_B − φ_A)." if m.two else "R → B (φ_B − φ_R).")+" Eine Änderung von R verschiebt die Potenziale, nicht U_AB." + ("\nFlamme aus: Diagramme zeigen theoretische Werte, nicht den Sondenmesswert." if m.mode==0 and not m.flame else ""))
        note="Die Feldpfeile zeigen vom höheren zum niedrigeren Potenzial. Entlang einer Äquipotenziallinie bleibt φ konstant."
        if m.mode==0:note+=" Flammensonde: idealisierte lokale Potenzialmessung bei aktiver Flamme; ohne Flamme kein verlässlicher Feldmesswert. Diagramme zeigen das theoretische Potenzial."
        elif m.mode==1:note+=" Wasserwanne: idealisierte lineare Potentialverteilung ohne Rand- und Elektrodeneffekte."
        else:note+=" Punktladungen im Vakuum. Feldpfeile zur Übersicht skaliert. Nahbereich r < 0,85 cm ausgeblendet. Farben und 3D-Ansicht begrenzt; Messwerte außerhalb dieses Bereichs nicht abgeschnitten."
        self.note.set(note);self.canvas.draw_idle()

def tests():
    import unittest
    class Test(unittest.TestCase):
        def test_plate(self):
            m=Model();self.assertAlmostEqual(m.phi(10,3),2000);self.assertAlmostEqual(m.raw(10,3)[1],-20000)
        def test_water(self):
            m=Model(mode=1);self.assertAlmostEqual(m.phi(10,9),15);self.assertAlmostEqual(m.raw(0,0)[1],-150)
        def test_ref_shift(self):
            m=Model(two=True);u=m.difference();a=m.phi(*m.A);m.rx=7;self.assertAlmostEqual(m.difference(),u);self.assertAlmostEqual(m.phi(*m.A),a-1400)
        def test_zero_ref(self):
            for mode in range(3):
                m=Model(mode=mode,rx=2,ry=4);self.assertAlmostEqual(m.phi(*m.R),0)
        def test_transverse(self):
            m=Model(two=True,ax=10,bx=10,ay=-7,by=9);self.assertEqual(m.difference(),0)
        def test_point(self):
            m=Model(mode=2,preset=0,q1=1)
            p,ex,ey=m.raw(15,0);self.assertAlmostEqual(p,K*1e-9/.05);self.assertAlmostEqual(ex,K*1e-9/.05**2);self.assertEqual(ey,0)
        def test_dipole(self):
            m=Model(mode=2,preset=1,q1=4,q2=-4);p,ex,ey=m.raw(10,3);self.assertAlmostEqual(p,0);self.assertGreater(ex,0);self.assertAlmostEqual(ey,0)
        def test_gradient(self):
            for mode in range(3):
                m=Model(mode=mode,preset=3);x,y=9,1;h=1e-4;p,ex,ey=m.raw(x,y)
                fx=-(m.raw(x+h,y)[0]-m.raw(x-h,y)[0])/(2*h*.01)
                fy=-(m.raw(x,y+h)[0]-m.raw(x,y-h)[0])/(2*h*.01)
                self.assertAlmostEqual(float(fx),float(ex),delta=1e-4);self.assertAlmostEqual(float(fy),float(ey),delta=1e-4)
        def test_mask(self):
            m=Model(mode=2,preset=0,rx=10,ry=0,two=True)
            self.assertTrue(math.isnan(m.ref()));self.assertTrue(math.isnan(m.phi(3,3)));self.assertTrue(math.isfinite(m.difference()))
            m.q1=0;self.assertEqual(m.ref(),0)
        def test_flame(self):
            m=Model(flame=False);self.assertTrue(math.isnan(m.reading(m.B)));self.assertTrue(math.isnan(m.measured_difference()));m.bx=20;self.assertEqual(m.reading(m.B),4000)
        def test_voltage_sign(self):
            m=Model(two=True,ax=15,bx=5);self.assertEqual(m.difference(),-2000)
        def test_drag(self):
            from types import SimpleNamespace
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            class Var:
                def __init__(self,v):self.v=v
                def get(self):return self.v
                def set(self,v):self.v=v
            app=App.__new__(App);app.vars={k:Var(v) for k,v in vars(Model()).items() if k not in ("mode","preset","two","flame")}
            app.mode=Var(0);app.preset=Var(1);app.two=Var(True);app.flame=Var(True);app.drag=None;app.schedule=lambda:None
            fig=Figure(figsize=(5,4));FigureCanvasAgg(fig);app.mapax=fig.subplots();app.mapax.set_xlim(0,20);app.mapax.set_ylim(-10,10);fig.canvas.draw()
            def event(x,y):
                a,b=app.mapax.transData.transform((x,y));return SimpleNamespace(inaxes=app.mapax,button=1,xdata=x,ydata=y,x=a,y=b)
            u=app.model().difference()
            app.press(event(0,0));app.move(event(7,4));self.assertEqual(app.model().R,(7,4));self.assertAlmostEqual(app.model().difference(),u)
            app.press(event(10,3));app.move(event(15,3));self.assertEqual(app.model().B,(15,3));self.assertNotEqual(app.model().difference(),u)
        def test_render(self):
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            f=Figure(figsize=(9,6));FigureCanvasAgg(f);a=f.add_subplot(221);b=f.add_subplot(222);c=f.add_subplot(223);d=f.add_subplot(224,projection="3d")
            for m in (Model(),Model(voltage=0,flame=False),Model(mode=2,two=True),Model(mode=2,preset=0,rx=10,ry=0)):
                fieldmap(a,m);profile(b,m);potential_bars(c,m);landscape(d,m);f.canvas.draw()
        def test_input(self):
            self.assertEqual(parse("3,25",0,20),3.25);self.assertEqual(parse("-2.345",-10,10),-2.35)
            for v in ("nan","21","1,2.3",""):
                with self.assertRaises(ValueError):parse(v,0,20)
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Test)).wasSuccessful():raise SystemExit(1)
if __name__=="__main__":
    if "--test" in sys.argv:tests()
    else:
        root=tk.Tk();App(root);root.mainloop()
