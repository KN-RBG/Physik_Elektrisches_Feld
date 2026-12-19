"""Elektrische Spannung und Überführungsarbeit – Kursstufe, Kapitel 1.9.
Python 3, NumPy, Matplotlib, Tkinter. Aufruf mit --test: Modelltests.
Homogene Elektrostatik, quasistatische Überführung ohne Reibung.
Keine Simulation der Ladungsbewegung oder der Randfelder.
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
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter

BLUE="#1765a3"; RED="#c83d42"; GREEN="#14804a"; ORANGE="#d97727"; PURPLE="#8854a1"
GRAY="#748894"; INK="#344550"
PATHS=("Gerade","Rechtwinklig","Umweg","Freier Weg")
COLORS=(BLUE,GREEN,PURPLE,"#b34758")
D0=10. # cm
def fmt(x,n=2):
    if abs(x)<.5*10**(-n):x=0.
    return f"{x:.{n}f}".replace(".",",")
def tick(x):
    if abs(x)<1e-10:return "0"
    if abs(x)>=1e5 or abs(x)<.001:
        e=math.floor(math.log10(abs(x)))
        return fmt(x/10**e)+"·10"+str(e).translate(str.maketrans("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{x:.4g}".replace(".",",")
TICK=FuncFormatter(lambda x,_:tick(x))
def parse(raw,lo,hi):
    s=raw.strip()
    if not re.fullmatch(r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)",s):
        raise ValueError("Bitte eine Zahl eingeben.")
    try:
        v=Decimal(s.replace(",","."))
        if not v.is_finite() or not Decimal(str(lo))<=v<=Decimal(str(hi)):
            raise ValueError(f"Zulässig: {fmt(lo)} bis {fmt(hi)}.")
        return float(v.quantize(Decimal(".01"),rounding=ROUND_HALF_UP))
    except InvalidOperation as exc:raise ValueError("Ungültige Zahl.") from exc

@dataclass
class Work:
    e:float=10. # kV/m, sign = +x
    q:float=-10. # nC
    ax:float=4. # cm
    ay:float=-5.
    bx:float=16.
    by:float=5.
    cx:float=1.
    progress:float=100. # % of selected path
    route:int=0
    waypoints:tuple=()  # ordered intermediate points, cm
    @property
    def A(self):return np.array([self.ax,self.ay])
    @property
    def B(self):return np.array([self.bx,self.by])
    @property
    def dx(self):return self.bx-self.ax
    @property
    def dphi(self):return -self.e*self.dx*10. # V
    @property
    def force(self):return self.q*self.e # µN
    @property
    def external(self):return self.q*self.dphi/1000. # µJ
    @property
    def electric(self):return -self.external
    def points(self,route=None):
        r=self.route if route is None else route
        if r==0:return np.array([self.A,self.B])
        if r==1:return np.array([self.A,[self.bx,self.ay],self.B])
        if r==2:return np.array([self.A,[self.cx,self.ay],[self.cx,self.by],self.B])
        if r==3:return np.array([self.A,*self.waypoints,self.B],dtype=float)
        raise ValueError("Unbekannter Weg")
    def path(self,route=None):
        points=self.points(route)
        delta=np.diff(points,axis=0)
        lengths=np.hypot(delta[:,0],delta[:,1])
        # nC * kV/m * cm = 0.01 µJ
        ext=-self.force*delta[:,0]*.01
        s=np.r_[0,np.cumsum(lengths)]
        w=np.r_[0,np.cumsum(ext)]
        return points, lengths, ext, s, w
    def at(self):
        points,lengths,ext,s,w=self.path()
        pos=s[-1]*self.progress/100
        if s[-1]<1e-12:return points[-1],0.,0.
        i=min(np.searchsorted(s,pos,side="right")-1,len(lengths)-1)
        if lengths[i]<1e-12:return points[i+1],pos,w[i+1]
        f=(pos-s[i])/lengths[i]
        return points[i]+f*(points[i+1]-points[i]),pos,w[i]+f*ext[i]

@dataclass
class Capacitor:
    u0:float=1. # kV
    d:float=10. # cm
    isolated:bool=True
    def values(self,d=None,isolated=None):
        d=np.asarray(self.d if d is None else d,dtype=float)
        iso=self.isolated if isolated is None else isolated
        u=self.u0*d/D0 if iso else np.full_like(d,self.u0)
        e=u*100/d
        qratio=np.ones_like(d) if iso else D0/d
        return u,e,qratio

def prep(ax,title,xlabel,ylabel):
    ax.clear();ax.set_title(title,loc="left",fontweight="bold",fontsize=11)
    ax.set_xlabel(xlabel);ax.set_ylabel(ylabel);ax.grid(alpha=.22)
    ax.xaxis.set_major_formatter(TICK);ax.yaxis.set_major_formatter(TICK)
def arrow(ax,a,b,c,lw=2,dash=False,ms=12):
    if np.linalg.norm(np.asarray(b)-a)<1e-10:return
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=ms,color=c,lw=lw,
                   linestyle="--" if dash else "-",shrinkA=0,shrinkB=0,zorder=7))
def field_scene(ax,m,show=True,forces=True):
    prep(ax,"Überführung im homogenen Feld",r"$x$ / cm",r"$y$ / cm")
    ax.set_xlim(-2.2,22.2);ax.set_ylim(-12,12);ax.set_aspect("equal",adjustable="box")
    for x,sign in [(0,1),(20,-1)]:
        pol=sign*np.sign(m.e);c=RED if pol>0 else BLUE if pol<0 else GRAY
        ax.plot([x,x],[-10,10],lw=6,color=c,solid_capstyle="butt")
        for y in range(-9,10,3):
            ax.text(x+(-.8 if x==0 else .8),y,"+" if pol>0 else "−" if pol<0 else "0",color=c,ha="center",va="center")
    if show and m.e:
        for x in np.linspace(1.2,18.8,11):
            for y in np.linspace(-9,9,10):
                length=.2+.6*abs(m.e)/30
                arrow(ax,(x-length*np.sign(m.e)/2,y),(x+length*np.sign(m.e)/2,y),"#9bbbd0",1,ms=7)
    if m.route!=0:
        ax.plot([m.ax,m.bx],[m.ay,m.by],ls=":",color=GRAY,lw=1.3,zorder=5,label="Direkte Verbindung")
    pts=m.points()
    ax.plot(*pts.T,color=COLORS[m.route],lw=2.7,zorder=8,label=PATHS[m.route])
    for a,b in zip(pts[:-1],pts[1:]):
        if np.linalg.norm(b-a)>.7:arrow(ax,a+.45*(b-a),a+.65*(b-a),COLORS[m.route],2,ms=13)
    if m.route==3:
        for i,p in enumerate(m.waypoints,1):
            ax.plot(*p,"o",mec=COLORS[3],mew=1.6,mfc="white",ms=6,zorder=9)
            ax.annotate(str(i),p,xytext=(0,8),textcoords="offset points",ha="center",color=COLORS[3],fontsize=9,zorder=10,
                        bbox=dict(fc="white",ec="none",alpha=.85,pad=.3))
    for k,p in [("A",m.A),("B",m.B)]:
        ax.plot(*p,"o",color=INK,ms=6,zorder=9)
        off=(-10,10) if k=="A" else (10,10)
        ax.annotate(k,p,xytext=off,textcoords="offset points",ha="center",weight="bold",zorder=11,
                    bbox=dict(fc="white",ec="none",alpha=.85,pad=.5))
    pos,_,_=m.at()
    c=RED if m.q>0 else BLUE if m.q<0 else GRAY
    if forces and m.force:
        # equal and opposite; lengths scaled to |qE| with limit.
        l=1.+1.8*abs(m.force)/600
        for sign,col,sub in [(np.sign(m.force),ORANGE,"el"),(-np.sign(m.force),PURPLE,"ext")]:
            p=pos+[l*sign,0];arrow(ax,pos,p,col,2.4,ms=13)
            ax.annotate(r"$\vec{F}_\mathrm{"+sub+"}$",p,xytext=(0,8 if sub=="el" else -14),
                        textcoords="offset points",ha="center",color=col,zorder=12,
                        bbox=dict(fc="white",ec="none",alpha=.85,pad=.3))
    ax.add_patch(Circle(pos,.48,facecolor=c,edgecolor="white",lw=1.2,zorder=10))
    ax.text(*pos,"+" if m.q>0 else "−" if m.q<0 else "0",color="white",ha="center",va="center",weight="bold",zorder=11)
    # Horizontal projection between the endpoints.
    yy=-11
    ax.plot([m.ax,m.ax],[m.ay,yy],ls=":",color=GRAY,lw=.9)
    ax.plot([m.bx,m.bx],[m.by,yy],ls=":",color=GRAY,lw=.9)
    if abs(m.dx)>.1:
        ax.annotate("",xy=(m.bx,yy),xytext=(m.ax,yy),arrowprops=dict(arrowstyle="<->",color=INK))
        ax.text((m.ax+m.bx)/2,yy+.24,r"$\Delta x$",ha="center",va="bottom",fontsize=10,color=INK,
                bbox=dict(fc="white",ec="none",alpha=.85,pad=.4))
    ax.legend(loc="upper center",fontsize=8,ncol=2)
def active_routes(m):
    return range(4 if m.waypoints or m.route==3 else 3)

def work_plot(ax,m,electric=False):
    title="Arbeit der Feldkraft entlang der Wege" if electric else "Überführungsarbeit entlang der Wege"
    ylabel=r"$W_\mathrm{el}$ / µJ" if electric else r"$W_\mathrm{ext}$ / µJ"
    prep(ax,title,r"Weglänge $s$ / cm",ylabel)
    ax.axhline(0,color=GRAY,lw=.8);sign=-1 if electric else 1
    xmax=max(m.path(i)[3][-1] for i in active_routes(m));vals=[]
    for i in active_routes(m):
        name=PATHS[i]
        _,_,_,s,w=m.path(i);vals.extend(sign*w)
        ax.plot(s,sign*w,marker="o",ms=3,color=COLORS[i],lw=2.5 if i==m.route else 1.4,
                ls="-" if i==m.route else "--",label=name)
    _,s,w=m.at();ax.plot(s,sign*w,"o",ms=8,mec="white",mew=1.1,color=COLORS[m.route],zorder=8)
    ax.set_xlim(0,max(1,xmax)*1.08);lo=min(vals+[0]);hi=max(vals+[0])
    pad=max(.15,(hi-lo)*.14);ax.set_ylim(lo-pad,hi+pad)
    ax.legend(loc="best",fontsize=8)
def endpoint_plot(ax,m):
    prep(ax,"Vergleich der gesamten Überführungsarbeit","Weg",r"$W_\mathrm{ext}$ / µJ")
    routes=list(active_routes(m));vals=[m.path(i)[4][-1] for i in routes]
    ax.bar(routes,vals,color=[COLORS[i] for i in routes],width=.52,zorder=3)
    from matplotlib.ticker import FixedLocator, FixedFormatter
    ax.xaxis.set_major_locator(FixedLocator(routes));ax.xaxis.set_major_formatter(FixedFormatter([PATHS[i] for i in routes]))
    ax.axhline(0,color=GRAY,lw=.8)
    span=max(.25,max(abs(v) for v in vals)*1.3)
    ax.set_ylim(min(0,min(vals))-span*.2,max(0,max(vals))+span*.2)
    for i,v in enumerate(vals):
        ax.annotate(fmt(v), (i,v),xytext=(0,5 if v>=0 else -5),textcoords="offset points",ha="center",
                    va="bottom" if v>=0 else "top",fontsize=9)
    ax.tick_params(axis="x",labelsize=9)

def cap_scene(ax,m,show=True):
    prep(ax,"Plattenkondensator (Idealmodell)",r"$x$ / cm","")
    u,e,q=map(float,m.values());d=m.d
    ax.set_xlim(-13,13);ax.set_ylim(-16.5,12.5);ax.set_aspect("equal",adjustable="box")
    ax.set_yticks([]);ax.grid(False)
    left=-d/2;right=d/2
    for x,col,sign in [(left,RED,"+"),(right,BLUE,"−")]:
        ax.plot([x,x],[-7,10],lw=7,color=col,solid_capstyle="butt")
        # number of signs schematic; exact relative charge shown numerically
        n=max(2,min(22,round(10*q)))
        for y in np.linspace(-6,9,n):
            ax.text(x+(-.8 if x<0 else .8),y,sign,color=col,fontsize=9,ha="center",va="center")
    if show:
        for y in np.linspace(-6,9,9):
            for x in np.linspace(left+.2*d,right-.2*d,max(2,round(d/2))):
                length=min(d*.18,1.3,.85*e/(m.u0*100/D0))
                arrow(ax,(x-length/2,y),(x+length/2,y),"#84aecd",1.3,ms=8)
    ax.annotate("",xy=(right,10.8),xytext=(left,10.8),arrowprops=dict(arrowstyle="<->",color=INK))
    ax.text(0,11.1,r"$d$",ha="center",va="bottom",color=INK)
    # Ideal voltage measurement circuit; fixed rails keep the wiring
    # readable even for very small plate separation.
    yv=-10.3;yg=-13.6
    ax.plot([left,left,-11,-11,-2],[-7,-8,-8,yg,yg],color=INK,lw=1.2)
    ax.plot([right,right,11,11,2],[-7,-8,-8,yg,yg],color=INK,lw=1.2)
    ax.plot([-11,-1.7],[yv,yv],color=INK,lw=1.4)
    ax.plot([11,1.7],[yv,yv],color=INK,lw=1.4)
    ax.add_patch(Circle((0,yv),1.7,fc="white",ec=INK,lw=1.5,zorder=8))
    ax.text(0,yv,"V",ha="center",va="center",weight="bold",zorder=9)
    # Source branch with switch. Mask the original left wire segment.
    ax.plot([-8,-5.7],[yg,yg],color="white",lw=4,zorder=5)
    ax.plot([-8,-5.7],[yg,yg+(.9 if m.isolated else 0)],color=INK,lw=1.5,zorder=6)
    ax.plot([-8,-5.7],[yg,yg],"o",color=INK,ms=3,zorder=7)
    ax.plot([-2,2],[yg,yg],color=INK,lw=1.2)
    ax.add_patch(Circle((0,yg),1.1,fc="white",ec=INK,lw=1.3,zorder=8))
    ax.text(0,yg,"±",ha="center",va="center",zorder=9)
    ax.text(0,-8.25,fmt(u)+" kV",ha="center",va="bottom",fontsize=10,zorder=10,
            bbox=dict(fc="white",ec="none",alpha=.9,pad=1))
    ax.text(0,-16.0,"Quelle abgetrennt" if m.isolated else "Quelle angeschlossen",ha="center",va="bottom",fontsize=9)
def cap_plot(ax,m,which):
    titles=["Spannung","Elektrische Feldstärke","Plattenladung (relativ)"]
    labels=[r"$U$ / kV",r"$E$ / (kV/m)",r"$Q/Q_0$"]
    prep(ax,titles[which],r"$d$ / cm",labels[which]);ds=np.linspace(2,20,181)
    for iso,c,name in [(True,BLUE,r"$Q$ = konstant"),(False,ORANGE,r"$U$ = konstant")]:
        vv=m.values(ds,iso)[which]
        ax.plot(ds,vv,color=c,lw=2.6 if iso==m.isolated else 1.5,ls="-" if iso==m.isolated else "--",label=name)
    c=BLUE if m.isolated else ORANGE
    ax.plot(m.d,m.values()[which],"o",color=c,ms=7,mec="white",mew=.8,zorder=8)
    ax.axvline(D0,ls=":",color=GRAY,lw=1)
    ax.set_xlim(2,20);ax.set_ylim(bottom=0);ax.legend(fontsize=8,loc="best")

class App:
    def __init__(self,root):
        self.root=root;root.title("Elektrische Spannung und Überführungsarbeit – Physik Kursstufe")
        root.geometry("1370x880");root.minsize(1000,700)
        self.mode=tk.StringVar(value="work")
        self.vars={k:tk.DoubleVar(value=v) for k,v in vars(Work()).items() if k not in ("route","waypoints")}
        self.vars.update({k:tk.DoubleVar(value=v) for k,v in vars(Capacitor()).items() if k!="isolated"})
        self.route=tk.IntVar(value=0);self.isolated=tk.BooleanVar(value=True)
        self.waypoints=[];self.waypoint_count=tk.StringVar(value="0 Wegpunkte")
        self.show_field=tk.BooleanVar(value=True);self.show_forces=tk.BooleanVar(value=True)
        self.status=tk.StringVar();self.results=tk.StringVar();self.note=tk.StringVar();self.summary=tk.StringVar()
        self.job=None;self.drag=None
        self.build();self.change_mode()
    def slider(self,parent,key,title,lo,hi,unit):
        var=self.vars[key];row=ttk.Frame(parent);row.pack(fill="x",pady=(3,0))
        ttk.Label(row,text=title).pack(side="left");sv=tk.StringVar(value=fmt(var.get()))
        ttk.Label(row,text=unit).pack(side="right",padx=(3,0));entry=ttk.Entry(row,width=7,justify="right",textvariable=sv);entry.pack(side="right")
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
        def wheel(e):sc.yview_scroll(-1 if e.delta>0 else 1,"units")
        sc.bind("<MouseWheel>",wheel)
        mode=ttk.LabelFrame(controls,text="Betriebsart",padding=7);mode.pack(fill="x",pady=3)
        for key,label in [("work","Überführungsarbeit"),("cap","Platten auseinanderziehen")]:
            ttk.Radiobutton(mode,text=label,value=key,variable=self.mode,command=self.change_mode).pack(anchor="w")
        self.workframe=ttk.Frame(controls)
        fld=ttk.LabelFrame(self.workframe,text="Homogenes Feld",padding=7);fld.pack(fill="x",pady=3)
        self.slider(fld,"e","Feldstärke 𝑬ₓ",-30,30,"kV/m");self.slider(fld,"q","Ladung 𝑞",-20,20,"nC")
        points=ttk.LabelFrame(self.workframe,text="Start und Ziel (auch ziehbar)",padding=7);points.pack(fill="x",pady=3)
        for key,label,lo,hi in [("ax","𝑥_A",1,19),("ay","𝑦_A",-9,9),("bx","𝑥_B",1,19),("by","𝑦_B",-9,9)]:
            self.slider(points,key,label,lo,hi,"cm")
        route=ttk.LabelFrame(self.workframe,text="Weg",padding=7);route.pack(fill="x",pady=3)
        for i,name in enumerate(PATHS):
            ttk.Radiobutton(route,text=name,value=i,variable=self.route,command=self.change_route).pack(anchor="w")
        self.slider(route,"cx","Umweg: 𝑥_C",1,19,"cm")
        self.slider(route,"progress","Fortschritt",0,100,"%")
        self.freebox=ttk.Frame(route)
        ttk.Label(self.freebox,text="Linksklick: Punkt setzen (Reihenfolge A → B). Ziehen: verschieben. Rechtsklick auf Punkt: entfernen.",wraplength=285,justify="left").pack(anchor="w",pady=(3,2))
        ttk.Label(self.freebox,textvariable=self.waypoint_count).pack(anchor="w")
        btns=ttk.Frame(self.freebox);btns.pack(fill="x",pady=(3,0))
        ttk.Button(btns,text="Letzten entfernen",command=self.undo_waypoint).pack(side="left",expand=True,fill="x",padx=(0,3))
        ttk.Button(btns,text="Alle löschen",command=self.clear_waypoints).pack(side="right",expand=True,fill="x")
        self.capframe=ttk.LabelFrame(controls,text="Kondensator",padding=7)
        ttk.Radiobutton(self.capframe,text="Quelle abgetrennt (Q konstant)",variable=self.isolated,value=True,command=self.schedule).pack(anchor="w")
        ttk.Radiobutton(self.capframe,text="Quelle angeschlossen (U konstant)",variable=self.isolated,value=False,command=self.schedule).pack(anchor="w")
        self.slider(self.capframe,"u0","Anfangsspannung 𝑈₀",.1,2,"kV")
        self.slider(self.capframe,"d","Plattenabstand 𝑑",2,20,"cm")
        ttk.Label(self.capframe,text="Referenz: d₀ = 10 cm, gleiche Plattenfläche.").pack(anchor="w")
        self.display=ttk.LabelFrame(controls,text="Darstellung",padding=7);self.display.pack(fill="x",pady=3)
        ttk.Checkbutton(self.display,text="Feldvektoren",variable=self.show_field,command=self.schedule).pack(anchor="w")
        self.forcecheck=ttk.Checkbutton(self.display,text="Kräfte an der Probeladung",variable=self.show_forces,command=self.schedule);self.forcecheck.pack(anchor="w")
        ttk.Button(self.display,text="Ausgangszustand",command=self.reset).pack(fill="x",pady=(4,0))
        ttk.Label(controls,textvariable=self.status,foreground="#a14d16",wraplength=300).pack(fill="x")
        out=ttk.LabelFrame(controls,text="Auswertung",padding=7);out.pack(fill="x",pady=3)
        ttk.Label(out,textvariable=self.results,justify="left",wraplength=305).pack(anchor="w")
        ttk.Label(controls,textvariable=self.note,justify="left",wraplength=305).pack(fill="x",pady=4)
        plot=ttk.Frame(main);plot.pack(side="right",fill="both",expand=True)
        self.fig=Figure(figsize=(10,8),dpi=100)
        self.axes=self.fig.subplots(2,2,gridspec_kw={"height_ratios":[1.25,1]})
        self.fig.subplots_adjust(left=.085,right=.97,bottom=.085,top=.94,wspace=.31,hspace=.38)
        ttk.Label(plot,textvariable=self.summary,justify="left",font=("TkDefaultFont",11)).pack(side="bottom",fill="x",pady=(4,0))
        self.canvas=FigureCanvasTkAgg(self.fig,master=plot);self.canvas.get_tk_widget().pack(fill="both",expand=True)
        self.canvas.mpl_connect("button_press_event",self.press)
        self.canvas.mpl_connect("motion_notify_event",self.move)
        self.canvas.mpl_connect("button_release_event",lambda e:setattr(self,"drag",None))
    def work(self):
        return Work(**{k:self.vars[k].get() for k in vars(Work()) if k not in ("route","waypoints")},route=self.route.get(),waypoints=tuple(self.waypoints))
    def capacitor(self):return Capacitor(self.vars["u0"].get(),self.vars["d"].get(),self.isolated.get())
    def change_route(self):
        self.drag=None
        if self.route.get()==3:self.freebox.pack(fill="x",pady=(3,0))
        else:self.freebox.pack_forget()
        self.status.set("");self.schedule()
    def waypoint_status(self):
        n=len(self.waypoints)
        self.waypoint_count.set(f"{n} Wegpunkt" if n==1 else f"{n} Wegpunkte")
        self.schedule()
    def undo_waypoint(self):
        if self.waypoints:self.waypoints.pop()
        self.drag=None;self.waypoint_status()
    def clear_waypoints(self):
        self.waypoints.clear();self.drag=None;self.waypoint_status()
    @staticmethod
    def bounded_point(x,y):
        return (round(min(19,max(1,x)),2),round(min(9,max(-9,y)),2))
    def press(self,e):
        if self.mode.get()!="work" or e.inaxes!=self.axes[0,0] or e.xdata is None or e.ydata is None:return
        m=self.work();ax=self.axes[0,0]
        def distance(p):return np.linalg.norm(np.asarray(ax.transData.transform(p))-[e.x,e.y])
        if e.button==3 and m.route==3 and self.waypoints:
            i=min(range(len(self.waypoints)),key=lambda k:distance(self.waypoints[k]))
            if distance(self.waypoints[i])<=12:
                self.waypoints.pop(i);self.drag=None;self.waypoint_status()
            return
        if e.button!=1:return
        candidates=[("a",m.A),("b",m.B)]
        if m.route==3:candidates.extend((i,p) for i,p in enumerate(self.waypoints))
        key,p=min(candidates,key=lambda v:distance(v[1]))
        if distance(p)<=12:
            self.drag=key;return
        if m.route==3 and 0<e.xdata<20 and -10<e.ydata<10:
            self.waypoints.append(self.bounded_point(e.xdata,e.ydata))
            self.drag=len(self.waypoints)-1;self.waypoint_status()
    def move(self,e):
        if self.drag is None or self.mode.get()!="work" or e.inaxes!=self.axes[0,0] or e.xdata is None or e.ydata is None:return
        x,y=self.bounded_point(e.xdata,e.ydata)
        if isinstance(self.drag,int):
            if self.drag<len(self.waypoints):self.waypoints[self.drag]=(x,y)
        else:
            self.vars[self.drag+"x"].set(x);self.vars[self.drag+"y"].set(y)
        self.schedule()
    def change_mode(self):
        self.workframe.pack_forget();self.capframe.pack_forget();self.drag=None
        if self.mode.get()=="work":self.workframe.pack(fill="x",before=self.display);self.forcecheck.state(["!disabled"])
        else:self.capframe.pack(fill="x",pady=3,before=self.display);self.forcecheck.state(["disabled"])
        self.status.set("");self.schedule()
    def reset(self):
        for k,v in {**vars(Work()),**vars(Capacitor())}.items():
            if k in self.vars:self.vars[k].set(v)
        self.route.set(0);self.clear_waypoints();self.change_route();self.isolated.set(True);self.show_field.set(True);self.show_forces.set(True);self.status.set("");self.schedule()
    def schedule(self):
        if self.job is not None:self.root.after_cancel(self.job)
        self.job=self.root.after(25,self.redraw)
    def redraw(self):
        self.job=None;a=self.axes
        if self.mode.get()=="work":
            m=self.work()
            field_scene(a[0,0],m,self.show_field.get(),self.show_forces.get())
            work_plot(a[0,1],m);work_plot(a[1,0],m,True);endpoint_plot(a[1,1],m)
            _,_,_,s,_=m.path();_,pos,w=m.at()
            text=(f"Δ𝑥 = {fmt(m.dx)} cm\n𝑠 gesamt = {fmt(s[-1])} cm\n"
                  f"𝑭_el,x = {fmt(m.force)} µN\n"
                  f"Δφ = φ_B − φ_A = {fmt(m.dphi)} V\n"
                  f"|𝑈| = {fmt(abs(m.dphi))} V\n"
                  f"𝑊_ext = {fmt(m.external)} µJ\n𝑊_el = {fmt(m.electric)} µJ\n"
                  f"\nAktuell: 𝑠 = {fmt(pos)} cm\n𝑊_ext(𝑠) = {fmt(w)} µJ")
            if m.q:text+=f"\n𝑊_ext / 𝑞 = {fmt(m.external*1000/m.q)} V"
            else:text+="\nW/q nicht bestimmbar (q = 0)."
            self.results.set(text)
            self.summary.set(f"Δφ = {fmt(m.dphi)} V     |𝑈| = {fmt(abs(m.dphi))} V     𝑊_ext = {fmt(m.external)} µJ     𝑊_el = {fmt(m.electric)} µJ\nGesamtarbeit für alle Wege gleich; Vorzeichen beziehen sich auf die Überführung A → B." + ("\nFreier Weg: Linksklick setzt Punkte, Ziehen verschiebt, Rechtsklick entfernt." if m.route==3 else ""))
            self.note.set("Quasistatische Überführung: F_ext = −F_el. Δφ = W_ext/q = −Eₓ · Δx; W_el = −W_ext. Der Spannungsbetrag ist |U| = |Δφ|. Die Weglänge beeinflusst die Gesamtarbeit nicht.")
        else:
            m=self.capacitor();cap_scene(a[0,0],m,self.show_field.get())
            for ax,i in zip([a[0,1],a[1,0],a[1,1]],range(3)):cap_plot(ax,m,i)
            u,e,q=map(float,m.values())
            self.results.set(f"𝑑₀ = {fmt(D0)} cm\n𝑈₀ = {fmt(m.u0)} kV\n"
                f"𝑑 = {fmt(m.d)} cm\n𝑈 = {fmt(u)} kV\n𝑬 = {fmt(e)} kV/m\n"
                f"𝑄/𝑄₀ = {fmt(q)}\n\n"+("U/U₀ = d/d₀; E konstant." if m.isolated else "E/E₀ = d₀/d; Q/Q₀ = d₀/d."))
            self.summary.set(f"𝑑 = {fmt(m.d)} cm     𝑈 = {fmt(u)} kV     𝑬 = {fmt(e)} kV/m     𝑄/𝑄₀ = {fmt(q)}\n"+("Quelle abgetrennt: Ladung konstant." if m.isolated else "Quelle angeschlossen: Spannung konstant."))
            self.note.set("Idealmodell: U = E · d. Bei abgetrennter Quelle bleibt die Ladung konstant; beim Auseinanderziehen steigt U. Bei angeschlossener Quelle bleibt U konstant; Ladung fließt zur Quelle zurück. Ladungssymbole sind schematisch; Randfelder und Belastung des Voltmeters werden vernachlässigt.")
        self.canvas.draw_idle()

def tests():
    import unittest
    class Test(unittest.TestCase):
        def test_units(self):
            m=Work();self.assertAlmostEqual(m.force,-100);self.assertAlmostEqual(m.dphi,-1200);self.assertAlmostEqual(m.external,12)
        def test_signs(self):
            for e in [-10,10]:
                for q in [-10,10]:
                    m=Work(e=e,q=q);self.assertAlmostEqual(m.external,-m.electric);self.assertAlmostEqual(m.external*1000/q,m.dphi)
        def test_all_paths(self):
            for ax,bx in [(4,16),(16,4),(10,10)]:
                for cx in [1,10,19]:
                    for e in [-30,0,30]:
                        for q in [-20,0,20]:
                            m=Work(e=e,q=q,ax=ax,bx=bx,cx=cx)
                            for i in range(4):self.assertAlmostEqual(m.path(i)[4][-1],m.external)
        def test_detour_reversal(self):
            m=Work(route=2,cx=1);_,_,w,_,_=m.path();self.assertLess(w[0],0);self.assertEqual(w[1],0);self.assertGreater(w[2],0)
        def test_same_x(self):
            m=Work(ax=10,bx=10,route=2);self.assertEqual(m.external,0);self.assertAlmostEqual(m.path()[4][-1],0)
        def test_zero_route(self):
            m=Work(ax=10,bx=10,ay=1,by=1,route=1);p,s,w=m.at();self.assertTrue(np.allclose(p,m.B));self.assertEqual(s,0);self.assertEqual(w,0)
        def test_progress(self):
            for route in range(4):
                m=Work(route=route,progress=0,waypoints=((3,7),(15,-4),(3,-4)));p,s,w=m.at();self.assertTrue(np.allclose(p,m.A));self.assertEqual(w,0)
                m.progress=100;p,s,w=m.at();self.assertTrue(np.allclose(p,m.B));self.assertAlmostEqual(w,m.external)
                m.progress=40;p,s,w=m.at();self.assertAlmostEqual(w,-m.force*(p[0]-m.ax)*.01)
        def test_free_path(self):
            # Self-crossing path, repeated waypoint and backward motion.
            m=Work(route=3,waypoints=((2,3),(18,-7),(2,-7),(18,3),(18,3),(3,3)))
            pts,lengths,ext,s,w=m.path()
            self.assertEqual(len(pts),8)
            self.assertGreater(s[-1],np.linalg.norm(m.B-m.A))
            self.assertAlmostEqual(w[-1],m.external)
            self.assertTrue(np.allclose(ext,-m.force*np.diff(pts[:,0])*.01))
            for progress in np.linspace(0,100,101):
                m.progress=progress;p,pos,work=m.at()
                self.assertAlmostEqual(work,-m.force*(p[0]-m.ax)*.01)
            self.assertEqual(list(active_routes(m)),[0,1,2,3])
        def test_free_path_empty_and_closed(self):
            m=Work(route=3)
            self.assertTrue(np.allclose(m.points(),m.points(0)))
            m.bx=m.ax;m.by=m.ay;m.waypoints=((17,8),(3,-8),(15,-3))
            self.assertAlmostEqual(m.path()[4][-1],0)
            self.assertGreater(m.path()[3][-1],0)
        def test_waypoint_editing(self):
            # Exercise mouse handlers without a Tk display.
            from types import SimpleNamespace
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            class Var:
                def __init__(self,v):self.v=v
                def get(self):return self.v
                def set(self,v):self.v=v
            app=App.__new__(App);app.mode=Var("work");app.route=Var(3)
            app.waypoints=[];app.waypoint_count=Var("");app.drag=None
            app.vars={k:Var(v) for k,v in vars(Work()).items() if k not in ("route","waypoints")}
            app.schedule=lambda:None
            fig=Figure(figsize=(5,4));FigureCanvasAgg(fig);ax=fig.subplots()
            app.axes=np.array([[ax]]);ax.set_xlim(-2.2,22.2);ax.set_ylim(-12,12);fig.canvas.draw()
            def event(x,y,button=1):
                px,py=ax.transData.transform((x,y))
                return SimpleNamespace(inaxes=ax,xdata=x,ydata=y,x=px,y=py,button=button)
            app.press(event(5,7));app.move(event(6,8));app.drag=None
            app.press(event(12,-5));app.drag=None
            self.assertEqual(app.waypoints,[(6,8),(12,-5)])
            app.press(event(6,8));app.move(event(7,6));app.drag=None
            self.assertEqual(app.waypoints[0],(7,6))
            app.press(event(12,-5,3));self.assertEqual(app.waypoints,[(7,6)])
            app.press(event(4,-5));app.move(event(3,-4));app.drag=None
            self.assertEqual(app.work().ax,3)
            app.undo_waypoint();self.assertEqual(app.waypoints,[])
            app.press(event(12,2));app.clear_waypoints();self.assertEqual(app.waypoints,[])
        def test_reference(self):
            m=Capacitor()
            for iso in [False,True]:self.assertTrue(np.allclose(m.values(D0,iso),(1,10,1)))
        def test_isolated(self):
            m=Capacitor(d=20);self.assertTrue(np.allclose(m.values(),(2,10,1)))
        def test_connected(self):
            m=Capacitor(d=20,isolated=False);self.assertTrue(np.allclose(m.values(),(1,5,.5)))
        def test_vector_cap(self):
            m=Capacitor(u0=1.5);ds=np.linspace(2,20,20)
            for iso in [True,False]:
                u,e,q=m.values(ds,iso);self.assertTrue(np.allclose(u,e*ds/100));self.assertTrue(np.allclose(q,e/(m.u0*100/D0)))
        def test_input(self):
            self.assertEqual(parse("3,25",-30,30),3.25);self.assertEqual(parse("-2.345",-30,30),-2.35)
            for v in ("nan","31","1,2.3",""):
                with self.assertRaises(ValueError):parse(v,-30,30)
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Test)).wasSuccessful():raise SystemExit(1)
if __name__=="__main__":
    if "--test" in sys.argv:tests()
    else:
        root=tk.Tk();App(root);root.mainloop()
