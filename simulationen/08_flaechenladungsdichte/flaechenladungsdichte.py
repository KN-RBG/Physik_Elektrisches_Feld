"""Plattenkondensator – Ladung, Feldstärke und Kapazität – Kursstufe 1.11/1.12.
Idealmodell des Plattenkondensators (Vakuum/Luft-Näherung).
Python 3, Tkinter, NumPy, Matplotlib. --test: Modell- und Darstellungstests.
"""
import base64
from io import BytesIO
from dataclasses import dataclass, replace
import math
import re
import sys
import tkinter as tk
from tkinter import ttk
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.mathtext import MathTextParser
from matplotlib.font_manager import FontProperties
from PIL import Image, ImageColor

EPS0=8.8541878128e-12
BLUE="#1765a3";RED="#c83d42";GREEN="#14804a";PURPLE="#8854a1";ORANGE="#d97727";INK="#344550";GRAY="#87949d"
MODES=("Ladungsentnahme (Ladungslöffel)","Ladung in Abhängigkeit von der Fläche","Ladung in Abhängigkeit von der Spannung","Ladung in Abhängigkeit vom Plattenabstand","Ladung in Abhängigkeit von 1/d","Flächenladungsdichte und Feldstärke","Kapazitätsvergleich")
COMPARE_DEFAULT={"area2":250.,"gap2":4.,"area3":500.,"gap3":2.}
COMPARE_COLORS=(BLUE,GREEN,PURPLE)
LIMITS={"area2":(50,600,1),"gap2":(1,10,.1),"area3":(50,600,1),"gap3":(1,10,.1),"area":(50,600,1),"voltage":(0,250,1),"gap":(1,10,.1),"sample":(1,25,.1),"sx":(0,100,1),"sy":(0,100,1)}
def fmt(x,n=2):
    if x is None or not math.isfinite(float(x)):return "nicht bestimmt"
    if abs(x)<.5*10**(-n):x=0.
    return f"{x:.{n}f}".replace(".",",")
def tick(x):
    if abs(x)<1e-10:return "0"
    if abs(x)<.001 or abs(x)>=1e5:
        e=math.floor(math.log10(abs(x)));return "$"+fmt(x/10**e,2)+r"\cdot 10^{"+str(e)+"}$"
    return f"{x:.4g}".replace(".",",")
def parse(raw,lo,hi,step):
    s=raw.strip()
    if not re.fullmatch(r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)",s):raise ValueError("Bitte eine Zahl eingeben.")
    v=float(s.replace(",","."))
    if not math.isfinite(v) or not lo<=v<=hi:raise ValueError(f"Zulässig: {fmt(lo,1)} bis {fmt(hi,1)}.")
    return round(round(v/step)*step,8)

@dataclass
class Model:
    area:float=500.      # cm²
    voltage:float=100.   # V, Betrag
    gap:float=4.         # mm
    sample:float=5.      # cm²
    sx:float=50.        # position within allowed center interval in %
    sy:float=50.
    plate:int=1         # +1 or -1
    @property
    def Cpf(self):return EPS0*self.area*1e-4/(self.gap*1e-3)*1e12
    @property
    def E(self):return self.voltage/(self.gap*1e-3)   # V/m
    @property
    def sigma(self):return EPS0*self.E                 # C/m², Betrag
    @property
    def Q(self):return self.sigma*self.area*1e-4       # C, Betrag einer Platte
    @property
    def Qn(self):return self.Q*1e9                     # nC
    @property
    def sn(self):return self.sigma*1e5                 # nC/cm²
    @property
    def Ek(self):return self.E/1000                    # kV/m
    @property
    def Q0(self):return self.plate*self.sigma*self.sample*1e-4*1e9 # nC
    @property
    def eps(self):return self.sigma/self.E if self.E else None
    def sample_center(self):
        side=math.sqrt(self.area);half=math.sqrt(self.sample)/2
        return half+(side-2*half)*self.sx/100,half+(side-2*half)*self.sy/100
    def graph(self,mode):
        if mode==0:
            x=np.linspace(0,100,201);y=np.full_like(x,self.Q0)
            return x,y,self.sx,self.Q0
        if mode==1:
            x=np.linspace(0,LIMITS["area"][1],241);y=self.sn*x
            return x,y,self.area,self.Qn
        if mode==2:
            x=np.linspace(0,250,251);y=EPS0*(x/(self.gap*1e-3))*self.area*1e-4*1e9
            return x,y,self.voltage,self.Qn
        if mode==3:
            x=np.linspace(1,10,241);y=EPS0*self.voltage*self.area*1e8/x  # nC: area cm², d mm
            return x,y,self.gap,self.Qn
        if mode==4:
            x=np.linspace(0,1,241);y=EPS0*self.voltage*self.area*1e8*x
            return x,y,1/self.gap,self.Qn
        x=np.linspace(0,250/self.gap,251);y=EPS0*x*1e8
        return x,y,self.Ek,self.sn
    def quotient(self,mode):
        if mode==0:return self.Q0/self.sample
        if mode==1:return self.Qn/self.area
        if mode==2:return self.Qn/self.voltage if self.voltage else None
        if mode in (3,4):return self.Qn*self.gap
        return self.eps
def comparison(m,params,enabled=(True,True)):
    return [(i,n,COMPARE_COLORS[i-1]) for i,n,on in [
        (1,m,True),(2,replace(m,area=params["area2"],gap=params["gap2"]),enabled[0]),
        (3,replace(m,area=params["area3"],gap=params["gap3"]),enabled[1])] if on]

def draw_comparison(side,front,ax,models,reveal):
    side.clear();side.set_title("Geometrie der Kondensatoren",loc="left",fontweight="bold",fontsize=12)
    side.set_xlim(0,3);side.set_ylim(0,3);side.axis("off")
    for i,m,col in models:
        x=i-.5;w=.83*math.sqrt(m.area/600);d=.33+.70*(m.gap-1)/9
        side.text(x,2.65,rf"$C_{{{i}}}$",ha="center",color=col,fontsize=13,fontweight="bold")
        for y,pc in [(1.8+d/2,RED),(1.8-d/2,BLUE)]:
            side.plot([x-w/2,x+w/2],[y,y],color=pc,lw=5,solid_capstyle="butt")
        side.text(x,.85,rf"$A_{{{i}}}$ = "+fmt(m.area,0)+r" cm$^2$",ha="center",fontsize=10)
        side.text(x,.52,rf"$d_{{{i}}}$ = "+fmt(m.gap,1)+" mm",ha="center",fontsize=10)
    side.text(1.5,.12,"Plattenbreite und Abstand schematisch",ha="center",fontsize=9,color=GRAY)
    front.clear();front.set_title("Kapazität und Ladung",loc="left",fontweight="bold",fontsize=12);front.set_xlim(0,1);front.set_ylim(0,1);front.axis("off")
    front.text(.5,.85,r"$C=\frac{\varepsilon_0 A}{d}$",ha="center",fontsize=15)
    front.text(.05,.73,"Kondensator",fontsize=10);front.text(.57,.73,r"$C$ / pF",ha="right",fontsize=10);front.text(.96,.73,r"$Q$ / nC",ha="right",fontsize=10)
    for row,(i,m,col) in enumerate(models):
        y=.58-.15*row
        front.text(.05,y,rf"$C_{{{i}}}$",color=col,fontsize=13);front.text(.57,y,fmt(m.Cpf,2),ha="right",color=col,fontsize=12);front.text(.96,y,fmt(m.Qn,3),ha="right",color=col,fontsize=12)
    front.text(.5,.08,r"Gleiche Spannung $U$ = "+fmt(models[0][1].voltage,0)+" V",ha="center",fontsize=11)
    ax.clear();ax.set_title("Kapazität als Steigung im Q-U-Diagramm",loc="left",fontweight="bold",fontsize=12)
    ax.set_xlabel(r"$U$ / V");ax.set_ylabel(r"$Q$ / nC");ax.grid(alpha=.25)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:tick(x)));ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:tick(x)))
    ax.xaxis.set_major_locator(MaxNLocator(7));ax.yaxis.set_major_locator(MaxNLocator(5))
    high=max(m.Cpf*.25 for _,m,_ in models);ax.set_xlim(0,258);ax.set_ylim(-.12*high,1.15*high)
    for i,m,col in models:
        ax.plot([0,250],[0,m.Cpf*.25],color=col,lw=2.2,ls=("-","--","-.")[i-1],label=rf"$C_{{{i}}}$ = "+fmt(m.Cpf,2)+" pF")
        ax.scatter([m.voltage],[m.Qn],color=col,s=42,zorder=4,edgecolor="white",linewidth=.7)
    if reveal:
        m=models[0][1];u=175;q=m.Cpf*u/1000
        ax.plot([0,u,u],[0,0,q],ls=":",color=BLUE,lw=1.6)
        ax.text(u/2,-.055*high,r"$\Delta U$",ha="center",va="center",color=BLUE,fontsize=10)
        ax.text(u+4,q/2,r"$\Delta Q_1$",va="center",color=BLUE,fontsize=10,bbox=dict(facecolor="white",edgecolor="none",alpha=.92,pad=1))
    ax.legend(loc="upper left",fontsize=9,framealpha=.95)
# --- mathtext in Tk, no LaTeX installation needed ---
# Matplotlib MathText: echte typografische Indizes, ohne externe LaTeX-Installation.
_MATH_PARSER=MathTextParser("agg")
def mathlabel(s):
    if len(s)<=1:return "$"+s+"$"
    sub=s[1:]
    if sub.isalpha():sub=r"\mathrm{"+sub+"}"
    return "$"+s[0]+"_{"+sub+"}$"

def math_png(text,size=10,color=INK,dpi=96,weight="normal"):
    parsed=_MATH_PARSER.parse(text,dpi=dpi,prop=FontProperties(size=size,weight=weight))
    alpha=np.asarray(parsed.image,dtype=np.uint8)
    rgba=np.empty((*alpha.shape,4),dtype=np.uint8)
    rgba[:,:,:3]=ImageColor.getrgb(color);rgba[:,:,3]=alpha
    out=BytesIO();Image.fromarray(rgba).save(out,format="PNG")
    return out.getvalue()

def math_photo(parent,text,size=10,color=INK,weight="normal"):
    dpi=parent.winfo_fpixels("1i")
    return tk.PhotoImage(master=parent,data=base64.b64encode(math_png(text,size,color,dpi,weight)).decode("ascii"))

class MathLabel(ttk.Label):
    def __init__(self,parent,text="",textvariable=None,size=10,color=INK,weight="normal",**kwargs):
        super().__init__(parent,**kwargs)
        self._math_size=size;self._math_color=color;self._math_weight=weight
        self._math_var=textvariable;self._math_value=None;self._math_image=None;self._math_trace=None
        if textvariable is not None:
            self._math_trace=textvariable.trace_add("write",self._refresh)
            self._refresh()
        else:self._set_math(text)
    def _refresh(self,*_):self._set_math(self._math_var.get())
    def _set_math(self,text):
        if text==self._math_value:return
        self._math_value=text
        if not text:
            self.configure(image="",text="");self._math_image=None;return
        self._math_image=math_photo(self,text,self._math_size,self._math_color,self._math_weight)
        self.configure(image=self._math_image,text="")
    def destroy(self):
        if self._math_trace:self._math_var.trace_remove("write",self._math_trace)
        super().destroy()

def math_check(parent,text,**kwargs):
    widget=ttk.Checkbutton(parent,**kwargs)
    widget._math_image=math_photo(widget,text)
    widget.configure(image=widget._math_image,compound="left")
    return widget


PLOT_INFO=[
    ("Ladungsentnahme bei unterschiedlichen Positionen",r"Position auf der Platte / %",r"$Q_0$ / nC"),
    ("Fläche und Ladung",r"$A$ / cm$^2$",r"$Q$ / nC"),
    ("Spannung und Ladung",r"$U$ / V",r"$Q$ / nC"),
    ("Plattenabstand und Ladung",r"$d$ / mm",r"$Q$ / nC"),
    ("Kehrwert des Plattenabstands und Ladung",r"$1/d$ / mm$^{-1}$",r"$Q$ / nC"),
    ("Flächenladungsdichte und Feldstärke",r"$E$ / (kV/m)",r"$\sigma$ / (nC/cm$^2$)")]
NOTES=[
    "Der Ladungslöffel nimmt in diesem Modell eine gleich große Teilfläche ab. Im homogenen Feld ist der Messwert unabhängig von der Position; die gewählte Platte bestimmt das Vorzeichen. Jede Messung bezieht sich auf den unveränderten Ausgangszustand.",
    "Verändere die Fläche bei gleichbleibender Spannung und gleichbleibendem Abstand. Vergleiche die Ladung einer Platte.",
    "Verändere die Spannung bei gleichbleibender Fläche und gleichbleibendem Abstand.",
    "Verändere den Plattenabstand bei gleichbleibender Spannung und gleichbleibender Fläche.",
    "Die gleiche Abhängigkeit wie zuvor, nun gegen den Kehrwert des Plattenabstands aufgetragen.",
    "Verändere die Feldstärke durch Spannung oder Abstand. Vergleiche die Flächenladungsdichte mit der Feldstärke; der Quotient wird in SI-Einheiten berechnet."
]
def draw_side(ax,m,field,charges):
    ax.clear();ax.set_title("Kondensator (Seitenansicht)",loc="left",fontweight="bold",fontsize=12)
    ax.set_xlim(-4.2,4.2);ax.set_ylim(-2.6,2.7);ax.set_aspect("equal",adjustable="box");ax.axis("off")
    width=5.5*math.sqrt(m.area/600);dy=.95+1.1*(m.gap-1)/9
    for y,col,sign in [(dy/2,RED,"+"),(-dy/2,BLUE,"−")]:
        ax.add_patch(Rectangle((-width/2,y-.085),width,.17,facecolor=col,edgecolor=col,alpha=.8))
        if charges and m.voltage>0:
            count=int(np.clip(round(width*(1.3+2.6*math.sqrt(m.Ek/250))),3,24))
            for x in np.linspace(-width/2+.15,width/2-.15,count):
                yy=y-.22 if sign=="+" else y+.22
                ax.text(x,yy,sign,color=col,ha="center",va="center",fontsize=10)
        label=r"$+Q$" if sign=="+" else r"$-Q$"
        if m.voltage==0:label=r"$Q=0$"
        ax.text(width/2+.20,y,label,color=col,va="center",ha="left",fontsize=11)
    if field and m.voltage>0:
        count=int(np.clip(round(width*(.8+1.65*math.sqrt(m.Ek/250))),2,15))
        for x in np.linspace(-width/2+.2,width/2-.2,count):
            ax.add_patch(FancyArrowPatch((x,dy/2-.30),(x,-dy/2+.30),arrowstyle="-|>",mutation_scale=9,color=GREEN,lw=1.1))
        ax.text(0,dy/2+.48,r"$\vec{E}$",color=GREEN,fontsize=12,ha="center")
    x=-width/2-.48
    ax.annotate("",xy=(x,dy/2),xytext=(x,-dy/2),arrowprops=dict(arrowstyle="<->",color=INK,lw=1.3))
    ax.text(x-.10,0,r"$d$"+f" = {fmt(m.gap,1)} mm",ha="right",va="center",rotation=90,fontsize=10)
    ax.text(0,-dy/2-.50,r"$U$"+f" = {fmt(m.voltage,0)} V",ha="center",fontsize=10)
    ax.text(.5,.015,"Abstand und Feldlinienzahl schematisch",transform=ax.transAxes,ha="center",color=GRAY,fontsize=9)
def draw_front(ax,m,mode,charges):
    ax.clear();ax.set_title("Plattenfläche (Draufsicht)",loc="left",fontweight="bold",fontsize=12)
    L=math.sqrt(m.area);P=math.sqrt(m.sample);cx,cy=m.sample_center();maxL=math.sqrt(600);pad=4.0;offset=(maxL-L)/2;cx+=offset;cy+=offset
    ax.set_xlim(-pad,maxL+pad);ax.set_ylim(-pad,maxL+pad);ax.set_aspect("equal",adjustable="box");ax.axis("off")
    color=RED if m.plate>0 else BLUE;sign="+" if m.plate>0 else "−"
    ax.add_patch(Rectangle((offset,offset),L,L,facecolor=color,edgecolor=color,alpha=.13,lw=1.5))
    ax.add_patch(Rectangle((offset,offset),L,L,facecolor="none",edgecolor=color,lw=1.4))
    if charges and m.voltage>0:
        n=int(np.clip(round(L*(.26+.65*math.sqrt(m.Ek/250))),2,16))
        xy=np.linspace(offset+.6,offset+L-.6,n)
        for x in xy:
            for y in xy:ax.text(x,y,sign,color=color,va="center",ha="center",fontsize=9)
    if mode==0:
        ax.add_patch(Rectangle((cx-P/2,cy-P/2),P,P,facecolor="#fbf4df",alpha=.72,edgecolor="none",zorder=3))
        ax.add_patch(Rectangle((cx-P/2,cy-P/2),P,P,facecolor="none",edgecolor=ORANGE,lw=2,zorder=4))
        ax.plot([cx],[cy],marker="+",color=ORANGE,ms=9,mew=1.5,zorder=5)
        ax.text(cx+P/2+.5,cy,r"$A'$",color=ORANGE,ha="left",va="center",fontsize=11,zorder=6,bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=1))
    ax.text(maxL/2,offset+L+1.25,r"$A$"+f" = {fmt(m.area,0)} "+r"$\mathrm{cm^2}$",ha="center",va="center",fontsize=10)
    ax.text(.5,.015,"Ladungszeichen qualitativ, keine Teilchenzählung",transform=ax.transAxes,ha="center",color=GRAY,fontsize=9)
def draw_graph(ax,m,mode,reveal):
    ax.clear();title,xlabel,ylabel=PLOT_INFO[mode]
    ax.set_title(title,loc="left",fontweight="bold",fontsize=12)
    ax.set_xlabel(xlabel);ax.set_ylabel(ylabel);ax.grid(alpha=.25)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:tick(x)));ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:tick(x)))
    ax.xaxis.set_major_locator(MaxNLocator(7));ax.yaxis.set_major_locator(MaxNLocator(5))
    x,y,xm,ym=m.graph(mode);xlo=float(x[0]);xhi=float(x[-1]);ax.set_xlim(xlo-.035*(xhi-xlo),xhi+.035*(xhi-xlo))
    low=min(0,float(np.min(y)));high=max(0,float(np.max(y)));ext=max(high-low, .001 if mode==5 else .1)
    ax.set_ylim(low-.18*ext,high+.27*ext);ax.axhline(0,color=GRAY,lw=1)
    ax.plot(x,y,color=BLUE,lw=2.2,label="Modellkurve")
    ax.scatter([xm],[ym],color=ORANGE,s=50,zorder=4)
    if reveal and mode==5 and m.E>0:
        ax.plot([0,xm,xm],[0,0,ym],ls="--",color=GREEN,lw=1.4)
    # Position toward plot center; horizontal alignment keeps labels inside edges.
    a=(xm-xlo)/(xhi-xlo);b=(ym-ax.get_ylim()[0])/(ax.get_ylim()[1]-ax.get_ylim()[0])
    dx=9 if a<.16 else -9 if a>.84 else 0
    ax.annotate(fmt(ym,4 if mode in (0,5) else 3),(xm,ym),xytext=(dx,-8 if b>.65 else 8),textcoords="offset points",va="top" if b>.65 else "bottom",ha="left" if dx>0 else "right" if dx<0 else "center",fontsize=10,color=ORANGE)

def quotient_label(m,mode):
    q=m.quotient(mode)
    if mode==0:return r"$Q_0/A' =$ "+fmt(q,4)+r" $\mathrm{nC/cm^2}$"
    if mode==1:return r"$Q/A =$ "+fmt(q,4)+r" $\mathrm{nC/cm^2}$"
    if mode==2:return r"$Q/U =$ "+(fmt(q,4)+" nC/V" if q is not None else "nicht bestimmt")
    if mode in (3,4):return r"$Q\cdot d =$ "+fmt(q,2)+" nC·mm"
    return r"$\varepsilon_0=\sigma/E =$ "+(fmt(q*1e12,3)+r" $\cdot 10^{-12}\,\mathrm{C/(V\,m)}$" if q is not None else "nicht bestimmt (E = 0)")

class App:
    def __init__(self,root):
        self.root=root;root.title("Plattenkondensator – Ladung, Feldstärke und Kapazität");root.geometry("1350x860");root.minsize(1000,690)
        self.mode=tk.IntVar(value=0);self.vars={k:tk.DoubleVar(value=v) for k,v in vars(Model()).items() if k!="plate"};self.plate=tk.IntVar(value=1);self.vars.update({k:tk.DoubleVar(value=v) for k,v in COMPARE_DEFAULT.items()});self.enabled=[tk.BooleanVar(value=True),tk.BooleanVar(value=True)]
        self.field=tk.BooleanVar(value=True);self.charges=tk.BooleanVar(value=True);self.reveal=tk.BooleanVar(value=False)
        self.status=tk.StringVar();self.note=tk.StringVar();self.constant=tk.StringVar();self.quot=tk.StringVar()
        self.readings=[tk.StringVar() for _ in range(4)];self.job=None;self.drag=False
        self.build();self.change_mode()
    def model(self):return Model(**{k:v.get() for k,v in self.vars.items() if k not in COMPARE_DEFAULT},plate=self.plate.get())
    def slider(self,parent,key,title,unit):
        lo,hi,step=LIMITS[key];var=self.vars[key];row=ttk.Frame(parent);row.pack(fill="x",pady=(4,0));MathLabel(row,text=title).pack(side="left")
        sv=tk.StringVar(value=fmt(var.get(),1));MathLabel(row,text=unit).pack(side="right",padx=(3,0))
        entry=ttk.Entry(row,width=7,justify="right",textvariable=sv);entry.pack(side="right")
        dec=1 if step<1 else 0
        def sync(*_):sv.set(fmt(var.get(),dec))
        var.trace_add("write",sync)
        def apply(value):
            v=round(round(max(lo,min(hi,float(value)))/step)*step,8)
            if abs(var.get()-v)>1e-10:var.set(v)
            sync();self.schedule()
        def commit(event=None):
            try:v=parse(sv.get(),lo,hi,step)
            except ValueError as exc:self.status.set(title.split("$")[0].strip()+": "+str(exc));sync()
            else:self.status.set("");apply(v)
            if event is not None and event.keysym=="Return":entry.selection_range(0,"end");return "break"
        def change(v):self.status.set("");apply(v)
        entry.bind("<Return>",commit);entry.bind("<FocusOut>",commit);entry.bind("<Escape>",lambda e:sync())
        ttk.Scale(parent,variable=var,from_=lo,to=hi,command=change).pack(fill="x")
    def build(self):
        main=ttk.Frame(self.root,padding=10);main.pack(fill="both",expand=True)
        sidebar=ttk.Frame(main);sidebar.pack(side="left",fill="y",padx=(0,12))
        sc=tk.Canvas(sidebar,width=330,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.pack(side="left",fill="y",expand=True)
        bar=ttk.Scrollbar(sidebar,orient="vertical",command=sc.yview);bar.pack(side="right",fill="y");sc.configure(yscrollcommand=bar.set)
        controls=ttk.Frame(sc);win=sc.create_window((0,0),window=controls,anchor="nw")
        controls.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
        sc.bind("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units"));sc.bind("<Button-4>",lambda e:sc.yview_scroll(-1,"units"));sc.bind("<Button-5>",lambda e:sc.yview_scroll(1,"units"))
        choice=ttk.LabelFrame(controls,text="Untersuchung",padding=7);choice.pack(fill="x",pady=3)
        titles=("1 · Ladungsentnahme","2 · Fläche und Ladung","3 · Spannung und Ladung","4 · Abstand und Ladung","5 · Kehrwert des Plattenabstands","6 · Flächenladungsdichte und Feldstärke","7 · Kapazität – Kondensatoren vergleichen")
        self.combo=ttk.Combobox(choice,values=titles,state="readonly");self.combo.current(0);self.combo.pack(fill="x");self.combo.bind("<<ComboboxSelected>>",self.change_mode)
        ttk.Label(choice,textvariable=self.constant,wraplength=300,foreground=BLUE).pack(anchor="w",pady=3)
        param=ttk.LabelFrame(controls,text="Kondensator",padding=7);self.param=param;param.pack(fill="x",pady=3)
        self.slider(param,"area",r"Plattenfläche $A$",r"$\mathrm{cm^2}$")
        self.slider(param,"voltage",r"Spannung $U$","V")
        self.slider(param,"gap",r"Plattenabstand $d$","mm")
        self.compareframe=ttk.LabelFrame(controls,text="Weitere Kondensatoren",padding=7)
        self.comparewidgets=[]
        for i in (2,3):
            ttk.Checkbutton(self.compareframe,text=f"Kondensator {i} anzeigen",variable=self.enabled[i-2],command=self.toggle_compare).pack(anchor="w")
            block=ttk.Frame(self.compareframe);block.pack(fill="x")
            self.slider(block,f"area{i}",rf"Fläche $A_{{{i}}}$",r"$\mathrm{cm^2}$")
            self.slider(block,f"gap{i}",rf"Abstand $d_{{{i}}}$","mm")
            self.comparewidgets.append(block)
        self.sampleframe=ttk.LabelFrame(controls,text="Ladungslöffel",padding=7)
        self.slider(self.sampleframe,"sample",r"Teilfläche $A'$",r"$\mathrm{cm^2}$")
        self.slider(self.sampleframe,"sx",r"Position $x$","%");self.slider(self.sampleframe,"sy",r"Position $y$","%")
        ttk.Label(self.sampleframe,text="Position auch direkt auf der Platte wählbar.",wraplength=300).pack(anchor="w")
        self.display=ttk.LabelFrame(controls,text="Darstellung und Auswertung",padding=7);self.display.pack(fill="x",pady=3)
        self.normaldisplay=ttk.Frame(self.display);self.normaldisplay.pack(fill="x");row=ttk.Frame(self.normaldisplay);row.pack(fill="x");ttk.Label(row,text="Platte (Draufsicht):").pack(anchor="w")
        ttk.Radiobutton(row,text="positiv",variable=self.plate,value=1,command=self.schedule).pack(side="left")
        ttk.Radiobutton(row,text="negativ",variable=self.plate,value=-1,command=self.schedule).pack(side="left")
        ttk.Checkbutton(self.normaldisplay,text="Feldlinien anzeigen",variable=self.field,command=self.schedule).pack(anchor="w")
        ttk.Checkbutton(self.normaldisplay,text="Ladungszeichen anzeigen",variable=self.charges,command=self.schedule).pack(anchor="w")
        self.revealcheck=ttk.Checkbutton(self.display,text="Quotient / Produkt anzeigen",variable=self.reveal,command=self.schedule);self.revealcheck.pack(anchor="w")
        MathLabel(self.display,textvariable=self.quot,size=10,color=GREEN).pack(anchor="w",pady=3)
        ttk.Button(self.display,text="Ausgangszustand",command=self.reset).pack(fill="x",pady=3)
        ttk.Label(controls,textvariable=self.status,foreground="#a14d16",wraplength=300).pack(fill="x")
        plot=ttk.Frame(main);plot.pack(side="right",fill="both",expand=True)
        ttk.Label(plot,text="Plattenkondensator – Ladung, Feldstärke und Kapazität",font=("TkDefaultFont",15,"bold")).pack(anchor="w",pady=(0,5))
        result=ttk.Frame(plot,padding=(0,3));self.result=result;result.pack(fill="x")
        for i,(name,col) in enumerate([("Ladung einer Platte",INK),("Flächenladungsdichte (Betrag)",INK),("Feldstärke (Betrag)",GREEN),("Entnommene Ladung",ORANGE)]):
            result.columnconfigure(i,weight=1);head=ttk.Label(result,text=name,foreground=col,font=("TkDefaultFont",9));head.grid(row=0,column=i,sticky="w",padx=(0,12))
            value=MathLabel(result,textvariable=self.readings[i],size=12,color=col,weight="bold");value.grid(row=1,column=i,sticky="w",padx=(0,12))
            if i==3:self.samplewidgets=(head,value)
        note=ttk.Label(plot,textvariable=self.note,wraplength=650,justify="left");note.pack(side="bottom",fill="x",pady=4)
        plot.bind("<Configure>",lambda e:note.configure(wraplength=max(200,e.width-12)))
        self.fig=Figure(figsize=(9,7),dpi=100);self.fig.subplots_adjust(left=.085,right=.97,bottom=.10,top=.95,hspace=.42,wspace=.25)
        gs=self.fig.add_gridspec(2,2,height_ratios=[1.15,1]);self.side=self.fig.add_subplot(gs[0,0]);self.front=self.fig.add_subplot(gs[0,1]);self.graph=self.fig.add_subplot(gs[1,:])
        self.canvas=FigureCanvasTkAgg(self.fig,master=plot);self.canvas.get_tk_widget().pack(fill="both",expand=True)
        self.canvas.mpl_connect("button_press_event",self.press);self.canvas.mpl_connect("motion_notify_event",self.move);self.canvas.mpl_connect("button_release_event",lambda e:setattr(self,"drag",False))
    def toggle_compare(self):
        for i,block in enumerate(self.comparewidgets):
            for widget in block.winfo_children():
                for child in ([widget]+widget.winfo_children()):
                    if isinstance(child,(ttk.Scale,ttk.Entry)):child.state(["!disabled" if self.enabled[i].get() else "disabled"])
        self.schedule()
    def change_mode(self,event=None):
        self.mode.set(self.combo.current());mode=self.mode.get()
        self.sampleframe.pack_forget();self.compareframe.pack_forget()
        if mode==6:
            self.param.configure(text="Kondensator 1 / gemeinsame Spannung")
            self.compareframe.pack(fill="x",pady=3,before=self.display)
            self.normaldisplay.pack_forget();self.result.pack_forget()
            self.revealcheck.configure(text="Steigungsdreieck für Kondensator 1")
        else:
            self.param.configure(text="Kondensator")
            self.normaldisplay.pack(fill="x",before=self.revealcheck)
            self.result.pack(fill="x",before=self.canvas.get_tk_widget())
            self.revealcheck.configure(text="Quotient / Produkt anzeigen")
        if mode==0:self.sampleframe.pack(fill="x",pady=3,before=self.display)
        for w in self.samplewidgets:
            if mode==0:w.grid()
            else:w.grid_remove()
        self.constant.set(("Verändere die Position bei gleicher Teilfläche.","Verändere A; U und d bleiben auf der Kurve konstant.","Verändere U; A und d bleiben auf der Kurve konstant.","Verändere d; A und U bleiben auf der Kurve konstant.","Verändere d; A und U bleiben auf der Kurve konstant.","Verändere U oder d, um E zu variieren.","Vergleiche bei gemeinsamer Spannung die Steigungen für unterschiedliche Geometrien.")[mode])
        self.reveal.set(False);self.schedule()
    def reset(self):
        for k,v in vars(Model()).items():
            if k in self.vars:self.vars[k].set(v)
        for k,v in COMPARE_DEFAULT.items():self.vars[k].set(v)
        for v in self.enabled:v.set(True)
        self.toggle_compare()
        self.plate.set(1);self.field.set(True);self.charges.set(True);self.reveal.set(False);self.status.set("");self.schedule()
    def schedule(self):
        if self.job is not None:self.root.after_cancel(self.job)
        self.job=self.root.after(25,self.redraw)
    def press(self,e):
        if self.mode.get()==0 and e.button==1 and e.inaxes==self.front and e.xdata is not None:
            self.drag=True;self.move(e)
    def move(self,e):
        if not self.drag or e.inaxes!=self.front or e.xdata is None:return
        m=self.model();L=math.sqrt(m.area);P=math.sqrt(m.sample);half=P/2;offset=(math.sqrt(600)-L)/2
        for key,z in [("sx",e.xdata),("sy",e.ydata)]:self.vars[key].set(round(np.clip((z-offset-half)/(L-P)*100,0,100)))
        self.schedule()
    def redraw(self):
        self.job=None;m=self.model();mode=self.mode.get()
        if mode==6:
            models=comparison(m,{k:self.vars[k].get() for k in COMPARE_DEFAULT},tuple(v.get() for v in self.enabled))
            draw_comparison(self.side,self.front,self.graph,models,self.reveal.get())
            self.quot.set(r"$C_1=\frac{\Delta Q_1}{\Delta U}=$ "+fmt(m.Cpf,2)+" pF" if self.reveal.get() else "")
            self.note.set("Vergleiche die Steigungen bei gleicher Spannung: Je größer die Kapazität, desto größer die Ladung einer Platte. Die Kapazität hängt von der Geometrie ab, nicht von der Spannung. Auch bei U = 0 ist die Kapazität definiert. Idealmodell ohne Randfelder.")
            self.canvas.draw_idle();return
        draw_side(self.side,m,self.field.get(),self.charges.get());draw_front(self.front,m,mode,self.charges.get());draw_graph(self.graph,m,mode,self.reveal.get())
        self.readings[0].set(r"$Q =$ "+fmt(m.Qn,2)+" nC")
        self.readings[1].set(r"$\sigma =$ "+fmt(m.sn,4)+r" $\mathrm{nC/cm^2}$")
        self.readings[2].set(r"$E =$ "+fmt(m.Ek,2)+" kV/m")
        self.readings[3].set(r"$Q_0 =$ "+fmt(m.Q0,4)+" nC")
        self.quot.set(quotient_label(m,mode) if self.reveal.get() else "")
        self.note.set(NOTES[mode]+" Idealmodell: homogenes Feld, Randfelder vernachlässigt, Luft als Vakuum angenähert; Spannungsquelle angeschlossen, Ladungslöffel rückwirkungsfrei. Modellkurve ohne Messrauschen.")
        self.canvas.draw_idle()

def tests():
    import unittest
    class Test(unittest.TestCase):
        def test_default(self):
            m=Model();self.assertAlmostEqual(m.E,25000);self.assertAlmostEqual(m.Qn,11.067734766);self.assertAlmostEqual(m.sn,.022135469532)
        def test_area(self):
            m=Model();n=replace(m,area=250);self.assertAlmostEqual(m.Qn/n.Qn,2);self.assertEqual(m.sigma,n.sigma);self.assertEqual(m.E,n.E)
        def test_voltage(self):
            m=Model();n=replace(m,voltage=200);self.assertAlmostEqual(n.Q/m.Q,2);self.assertAlmostEqual(n.sigma/m.sigma,2)
        def test_gap(self):
            m=Model();n=replace(m,gap=2);self.assertAlmostEqual(n.Q/m.Q,2);self.assertAlmostEqual(n.Qn*n.gap,m.Qn*m.gap)
        def test_sample(self):
            m=Model();self.assertAlmostEqual(m.Q0,m.Qn*m.sample/m.area);self.assertEqual(replace(m,plate=-1).Q0,-m.Q0)
        def test_position(self):
            m=Model();self.assertEqual(replace(m,sx=0,sy=100).Q0,m.Q0)
            for x in (0,100):
                for y in (0,100):
                    n=replace(m,area=50,sample=25,sx=x,sy=y);cx,cy=n.sample_center();half=math.sqrt(n.sample)/2
                    self.assertGreaterEqual(cx+1e-10,half);self.assertLessEqual(cx-half+2*half,math.sqrt(n.area)+1e-10)
                    self.assertGreaterEqual(cy+1e-10,half);self.assertLessEqual(cy+half,math.sqrt(n.area)+1e-10)
        def test_eps(self):self.assertAlmostEqual(Model().eps,EPS0,places=20)
        def test_zero(self):
            m=Model(voltage=0);self.assertEqual(m.Q,0);self.assertEqual(m.Q0,0);self.assertIsNone(m.eps);self.assertIsNone(m.quotient(2))
        def test_graph(self):
            for m in (Model(),Model(area=125,voltage=175,gap=2.3,plate=-1),Model(voltage=0,gap=10,area=50)):
                for mode in range(6):
                    x,y,xm,ym=m.graph(mode);self.assertTrue(x[0]-1e-10<=xm<=x[-1]+1e-10)
                    self.assertAlmostEqual(float(np.interp(xm,x,y)),ym,delta=max(.005,abs(ym)*.001))
        def test_input(self):
            self.assertEqual(parse("3,2",1,10,.1),3.2);self.assertEqual(parse("3.2",1,10,.1),3.2)
            for v in ("NaN","0","12","1,2.3",""):
                with self.assertRaises(ValueError):parse(v,1,10,.1)
        def test_render(self):
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            f=Figure(figsize=(9,6));FigureCanvasAgg(f);x=f.add_subplot(221);y=f.add_subplot(222);z=f.add_subplot(212)
            for m in (Model(),Model(voltage=0),Model(area=50,voltage=250,gap=1,sample=25,plate=-1,sx=100,sy=100)):
                for mode in range(6):
                    draw_side(x,m,True,True);draw_front(y,m,mode,True);draw_graph(z,m,mode,True);f.canvas.draw()
                    self.assertGreater(len(math_png(quotient_label(m,mode))),100)
        def test_comparison(self):
            m=Model();models=comparison(m,COMPARE_DEFAULT)
            self.assertAlmostEqual(models[1][1].Cpf,m.Cpf/2);self.assertAlmostEqual(models[2][1].Cpf,m.Cpf*2)
            self.assertAlmostEqual(m.Qn,m.Cpf*m.voltage/1000)
            self.assertEqual(len(comparison(m,COMPARE_DEFAULT,(False,False))),1)
            self.assertEqual(replace(m,voltage=0).Cpf,m.Cpf)
        def test_compare_graph(self):
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            f=Figure(figsize=(9,6));FigureCanvasAgg(f);x=f.add_subplot(221);y=f.add_subplot(222);z=f.add_subplot(212)
            for m in (Model(),Model(voltage=0),Model(area=600,gap=1,voltage=250)):
                draw_comparison(x,y,z,comparison(m,COMPARE_DEFAULT),True);f.canvas.draw()
                self.assertEqual(len(z.collections),3)
            draw_comparison(x,y,z,comparison(Model(),COMPARE_DEFAULT,(False,False)),False);f.canvas.draw()
            self.assertEqual(len(z.collections),1)
        def test_math(self):
            for text in (r"$Q_0 =$ 0,10 nC",r"$\sigma =$ 0,0221 $\mathrm{nC/cm^2}$",quotient_label(Model(),5)):
                im=Image.open(BytesIO(math_png(text)));self.assertGreater(im.width,10)
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Test)).wasSuccessful():raise SystemExit(1)
if __name__=="__main__":
    if "--test" in sys.argv:tests()
    else:
        root=tk.Tk();App(root);root.mainloop()
