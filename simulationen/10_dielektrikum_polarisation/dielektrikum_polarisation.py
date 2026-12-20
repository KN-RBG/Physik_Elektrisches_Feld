"""Dielektrikum und Polarisation – Physik Kursstufe 1.12.
Idealmodell eines vollständig gefüllten Plattenkondensators.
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
LIMITS={"area":(50,600,1),"voltage":(0,250,1),"gap":(1,10,.1),"er":(1,10,.1)}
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



@dataclass
class Model:
    area:float=500.             # cm²
    gap:float=4.                # mm
    voltage:float=100.          # V, Referenzspannung ohne Dielektrikum
    er:float=4.0                # relative Permittivität des Materials
    inserted:bool=True
    connected:bool=True
    @property
    def k(self):return self.er if self.inserted else 1.
    @property
    def C0(self):return EPS0*(self.area*1e-4)/(self.gap*1e-3)
    @property
    def Q0(self):return self.C0*self.voltage
    @property
    def E0(self):return self.voltage/(self.gap*1e-3)
    @property
    def C(self):return self.C0*self.k
    @property
    def U(self):return self.voltage if self.connected else self.voltage/self.k
    @property
    def Q(self):return self.C*self.U if self.connected else self.Q0
    @property
    def E(self):return self.U/(self.gap*1e-3)
    @property
    def sigma_free(self):return self.Q/(self.area*1e-4)
    @property
    def P(self):return EPS0*(self.k-1)*self.E
    @property
    def Efree(self):return self.sigma_free/EPS0
    @property
    def Epol(self):return -self.P/EPS0
    @property
    def deltaQ(self):return self.Q-self.Q0

def factors(k,connected):
    """C/C0, Q/Q0, U/U0, E/E0 as model factors (ratios for nonzero U0)."""
    return k, k if connected else np.ones_like(k), np.ones_like(k) if connected else 1/k, np.ones_like(k) if connected else 1/k

MATERIALS=(("Luft / Vakuum",1.),("PTFE (Richtwert)",2.0),("Polyethylen (Richtwert)",2.3),("Papier (Richtwert)",3.5),("Glas (Richtwert)",5.0),("Aluminiumoxid-Keramik (Richtwert)",9.0))

def arrow(ax,a,b,col,lw=1.8,scale=12):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=scale,color=col,lw=lw,shrinkA=0,shrinkB=0,zorder=4))

def plot_capacitor(ax,m,charges=True,polar=True,field=True):
    ax.clear();ax.set_title("Kondensator und Polarisation",loc="left",fontsize=12,fontweight="bold")
    ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis("off")
    center=5;g=3.0+2.0*(m.gap-1)/9;left=center-g/2;right=center+g/2
    h=2.6+1.25*math.sqrt(m.area/600);bottom=1.16;top=bottom+h
    if m.inserted:
        ax.add_patch(Rectangle((left,bottom),g,h,facecolor="#f5e7ba",edgecolor="#b49e56",lw=1,alpha=.72))
        ax.text(center,top+.45,r"Dielektrikum  $\varepsilon_\mathrm{r}=$ "+fmt(m.er,1),ha="center",va="bottom",fontsize=10,color="#675516")
    else:
        ax.text(center,top+.45,"Luft / Vakuum",ha="center",va="bottom",fontsize=10,color=GRAY)
    for x,col,sign in [(left,RED,"+"),(right,BLUE,"−")]:
        ax.add_patch(Rectangle((x-.075,bottom),.15,h,facecolor=col,edgecolor=col,zorder=3))
        if charges and m.Q>0:
            n=int(np.clip(round(5+1.2*(m.k if m.connected else 1)),5,13))
            xq=x+(-.24 if sign=="+" else .24)
            for y in np.linspace(bottom+.18,top-.18,n):
                ax.text(xq,y,sign,color=col,fontsize=9,ha="center",va="center",zorder=5)
        ax.text(x+(-.27 if sign=="+" else .27),top+.05,sign+r"$Q$" if m.Q>0 else r"$Q=0$",color=col,fontsize=10,ha="right" if sign=="+" else "left",va="bottom")
    # Bound surface charges and schematic dipoles; no actual particle count.
    if polar and m.inserted and m.P>0:
        n=int(np.clip(round(4+3*(1-1/m.k)),4,8))
        for y in np.linspace(bottom+.25,top-.25,n):
            ax.text(left+.27,y,"−",color=BLUE,ha="center",va="center",fontsize=10)
            ax.text(right-.27,y,"+",color=RED,ha="center",va="center",fontsize=10)
        # Dipoles are schematic: aligned, with minus towards the positive plate.
        for x in np.linspace(left+.8,right-.8,3):
            for y in np.linspace(bottom+.6,top-.6,3):
                ax.plot([x-.14,x+.14],[y,y],color=GRAY,lw=1,zorder=2)
                ax.scatter([x-.14,x+.14],[y,y],c=[BLUE,RED],s=12,zorder=3)
    if field and m.E>0:
        # Draw resultant only, in upper region, not over dipoles.
        y=top-.18
        arrow(ax,(left+.43,y),(right-.43,y),GREEN,1.8,12)
        ax.text(center,y+.08,r"$\vec{E}$",ha="center",va="bottom",color=GREEN,fontsize=11)
    # Connecting wires and source/open switch outside the gap
    cy=.48
    ax.plot([left,left,center-.58],[bottom,cy,cy],color=INK,lw=1.4)
    ax.plot([right,right,center+.58],[bottom,cy,cy],color=INK,lw=1.4)
    if m.connected:
        ax.plot([center-.58,center-.10],[cy,cy],color=INK,lw=1.4)
        ax.plot([center+.10,center+.58],[cy,cy],color=INK,lw=1.4)
        ax.plot([center-.10,center-.10],[cy-.27,cy+.27],color=INK,lw=2)
        ax.plot([center+.10,center+.10],[cy-.15,cy+.15],color=INK,lw=2)
        ax.text(center,cy-.34,r"$U=$ "+fmt(m.voltage,0)+" V · angeschlossen",ha="center",va="top",fontsize=9)
    else:
        ax.scatter([center-.58,center+.58],[cy,cy],facecolor="white",edgecolor=INK,s=16,zorder=4)
        ax.plot([center-.58,center+.30],[cy,cy+.22],color=INK,lw=1.4)
        ax.text(center,cy-.31,"isoliert – keine Ladungszufuhr",ha="center",va="top",fontsize=9)
    ax.text(.00,.965,r"$d=$ "+fmt(m.gap,1)+" mm",transform=ax.transAxes,ha="left",fontsize=10)
    ax.text(1.,.965,r"$A=$ "+fmt(m.area,0)+r" cm$^2$",transform=ax.transAxes,ha="right",fontsize=10)

def plot_vectors(ax,m,show=True):
    ax.clear();ax.set_title("Feldüberlagerung im Plattenspalt",loc="left",fontsize=12,fontweight="bold")
    ax.set_xlim(-1.25,1.35);ax.set_ylim(-.35,3.55);ax.axis("off")
    ax.text(0,3.20,r"$\vec{E}=\vec{E}_{\mathrm{frei}}+\vec{E}_{\mathrm{Pol}}$",ha="center",fontsize=15)
    scale=max(abs(m.Efree),abs(m.Epol),abs(m.E),1.)
    labels=[(2.40,m.Efree,BLUE,r"$\vec{E}_{\mathrm{frei}}$","Feld der freien Plattenladungen"),(1.43,m.Epol,ORANGE,r"$\vec{E}_{\mathrm{Pol}}$","Gegenfeld der Polarisation"),(.46,m.E,GREEN,r"$\vec{E}$","resultierendes Feld")]
    for y,v,col,s,desc in labels:
        ax.text(-1.22,y+.28,s,ha="left",va="center",color=col,fontsize=11)
        ax.text(1.3,y+.28,fmt(v/1000,2)+" kV/m",ha="right",va="center",color=col,fontsize=11)
        ax.axhline(y,xmin=.03,xmax=.97,color="#dbe4eb",lw=.8)
        ax.plot([0,0],[y-.07,y+.07],color=GRAY,lw=1)
        if show and v:arrow(ax,(0,y),(v/scale*1.04,y),col,2.1,13)
        elif show:ax.scatter([0],[y],color=col,s=15,zorder=5)
        ax.text(0,y-.22,desc,ha="center",color=GRAY,fontsize=9)
    ax.text(0,-.17,"Positive Richtung: von + nach −",ha="center",fontsize=9,color=GRAY)

def plot_factors(ax,m,which):
    ax.clear()
    k=np.linspace(1,10,181);C,Q,U,E=factors(k,m.connected)
    if which==0:
        ax.set_title("Kapazität und freie Ladung",loc="left",fontsize=12,fontweight="bold")
        if m.connected:
            series=[(C,BLUE,r"$C/C_0=Q/Q_0$","-")]
        else:series=[(C,BLUE,r"$C/C_0$","-"),(Q,PURPLE,r"$Q/Q_0$","--")]
        ax.set_ylim(0,10.8)
    else:
        ax.set_title("Spannung und Feldstärke",loc="left",fontsize=12,fontweight="bold")
        series=[(U,GREEN,r"$U/U_0=E/E_0$","-")]
        ax.set_ylim(0,1.12)
    ax.set_xlim(.8,10.2);ax.set_xlabel(r"wirksame relative Permittivität $\varepsilon_\mathrm{r}$")
    ax.set_ylabel("Faktor gegenüber Luft")
    ax.grid(alpha=.25);ax.set_xticks([1,2,4,6,8,10])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:tick(x)))
    ax.axvline(m.k,color=GRAY,lw=1,ls=":")
    for y,col,label,ls in series:
        ax.plot(k,y,color=col,label=label,lw=2.1,ls=ls)
        v=float(np.interp(m.k,k,y));ax.scatter([m.k],[v],color=col,edgecolor="white",linewidth=.7,s=48,zorder=4)
    ax.legend(loc="upper left" if which==0 else "lower left" if m.connected else "upper right",fontsize=10)
    if m.voltage==0:
        ax.text(.5,.04,r"Modellfaktoren für $U_0>0$; aktuelle Ladung und Felder null",transform=ax.transAxes,ha="center",fontsize=8,color=GRAY)

def state_text(m):
    if not m.inserted:return "Ohne Dielektrikum: Referenzzustand mit Luft/Vakuum. Beim Einsetzen ändern sich die Größen entsprechend der gewählten Randbedingung."
    if m.connected:return "Angeschlossene Quelle: Spannung und resultierende Feldstärke bleiben gleich. Die Quelle liefert zusätzliche freie Ladung; das Feld dieser Ladung kompensiert das Gegenfeld der Polarisation."
    return "Isolierter Kondensator: Die freie Plattenladung bleibt gleich. Die Polarisation erzeugt ein Gegenfeld; dadurch werden resultierende Feldstärke und Spannung kleiner."

def metrics(m):
    return [
        (r"Kapazität $C$",fmt(m.C*1e12,2)+" pF",fmt(m.C0*1e12,2)+" pF",BLUE),
        (r"Ladung $Q$",fmt(m.Q*1e9,3)+" nC",fmt(m.Q0*1e9,3)+" nC",PURPLE),
        (r"Spannung $U$",fmt(m.U,2)+" V",fmt(m.voltage,2)+" V",INK),
        (r"Feldstärke $E$",fmt(m.E/1000,2)+" kV/m",fmt(m.E0/1000,2)+" kV/m",GREEN),
    ]

class App:
    def __init__(self,root):
        self.root=root;root.title("Dielektrikum und Polarisation – Physik Kursstufe");root.geometry("1380x900");root.minsize(1000,720)
        default=Model();self.vars={k:tk.DoubleVar(value=getattr(default,k)) for k in LIMITS}
        self.connected=tk.BooleanVar(value=default.connected);self.inserted=tk.BooleanVar(value=default.inserted)
        self.charges=tk.BooleanVar(value=True);self.polar=tk.BooleanVar(value=True);self.field=tk.BooleanVar(value=True);self.vectors=tk.BooleanVar(value=True)
        self.status=tk.StringVar();self.note=tk.StringVar();self.material=tk.StringVar(value="Benutzerdefiniert")
        self.readings=[tk.StringVar() for _ in range(4)];self.reference=[tk.StringVar() for _ in range(4)]
        self.extra=tk.StringVar();self.job=None
        self.build();self.schedule()
    def model(self):return Model(**{k:v.get() for k,v in self.vars.items()},inserted=self.inserted.get(),connected=self.connected.get())
    def slider(self,parent,key,title,unit):
        lo,hi,step=LIMITS[key];var=self.vars[key];row=ttk.Frame(parent);row.pack(fill="x",pady=(4,0));MathLabel(row,text=title).pack(side="left")
        sv=tk.StringVar();MathLabel(row,text=unit).pack(side="right",padx=(3,0))
        entry=ttk.Entry(row,width=7,justify="right",textvariable=sv);entry.pack(side="right")
        dec=1 if step<1 else 0
        def sync(*_):sv.set(fmt(var.get(),dec))
        var.trace_add("write",sync);sync()
        def apply(value):
            v=round(round(max(lo,min(hi,float(value)))/step)*step,8)
            if abs(var.get()-v)>1e-10:var.set(v)
            if key=="er":self.material.set("Benutzerdefiniert")
            sync();self.schedule()
        def commit(event=None):
            try:v=parse(sv.get(),lo,hi,step)
            except ValueError as exc:self.status.set(str(exc));sync()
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
        choice=ttk.LabelFrame(controls,text="Randbedingung",padding=7);choice.pack(fill="x",pady=3)
        ttk.Radiobutton(choice,text="Spannungsquelle angeschlossen",variable=self.connected,value=True,command=self.schedule).pack(anchor="w")
        MathLabel(choice,text=r"$U=\mathrm{konstant}$",color=BLUE).pack(anchor="w",padx=22)
        ttk.Radiobutton(choice,text="Kondensator isoliert",variable=self.connected,value=False,command=self.schedule).pack(anchor="w")
        MathLabel(choice,text=r"$Q=\mathrm{konstant}$",color=PURPLE).pack(anchor="w",padx=22)
        ttk.Label(choice,text="Vergleich bei jeweils gleicher Ausgangsladung im luftgefüllten Kondensator.",wraplength=300).pack(anchor="w",pady=4)
        param=ttk.LabelFrame(controls,text="Ausgangszustand mit Luft",padding=7);param.pack(fill="x",pady=3)
        self.slider(param,"area",r"Plattenfläche $A$",r"$\mathrm{cm^2}$")
        self.slider(param,"gap",r"Plattenabstand $d$","mm")
        self.slider(param,"voltage",r"Ausgangsspannung $U_0$","V")
        mat=ttk.LabelFrame(controls,text="Dielektrikum",padding=7);mat.pack(fill="x",pady=3)
        ttk.Checkbutton(mat,text="Dielektrikum vollständig eingesetzt",variable=self.inserted,command=self.schedule).pack(anchor="w")
        ttk.Label(mat,text="Material (typische Richtwerte)").pack(anchor="w",pady=(5,0))
        combo=ttk.Combobox(mat,textvariable=self.material,values=["Benutzerdefiniert"]+[n for n,_ in MATERIALS],state="readonly");combo.pack(fill="x")
        def select_mat(e):
            vals=dict(MATERIALS)
            if self.material.get() in vals:self.vars["er"].set(vals[self.material.get()])
            self.schedule()
        combo.bind("<<ComboboxSelected>>",select_mat)
        self.slider(mat,"er",r"Relative Permittivität $\varepsilon_\mathrm{r}$","")
        ttk.Label(mat,text="Ideal homogen, linear und vollständig spaltfüllend.",wraplength=300).pack(anchor="w")
        display=ttk.LabelFrame(controls,text="Darstellung",padding=7);display.pack(fill="x",pady=3)
        for text,var in [("Freie Plattenladungen",self.charges),("Polarisation / gebundene Ladungen",self.polar),("Resultierendes Feld im Kondensator",self.field),("Feldvektoren der Überlagerung",self.vectors)]:
            ttk.Checkbutton(display,text=text,variable=var,command=self.schedule).pack(anchor="w")
        ttk.Button(display,text="Ausgangszustand",command=self.reset).pack(fill="x",pady=3)
        ttk.Label(controls,textvariable=self.status,foreground="#a14d16",wraplength=300).pack(fill="x")
        plot=ttk.Frame(main);plot.pack(side="right",fill="both",expand=True)
        ttk.Label(plot,text="Dielektrikum und Polarisation",font=("TkDefaultFont",15,"bold")).pack(anchor="w",pady=(0,4))
        result=ttk.Frame(plot,padding=(0,2));result.pack(fill="x")
        for i,(name,_,_,col) in enumerate(metrics(Model())):
            result.columnconfigure(i,weight=1)
            MathLabel(result,text=name,color=col,size=10).grid(row=0,column=i,sticky="w",padx=(0,7))
            MathLabel(result,textvariable=self.readings[i],color=col,size=12,weight="bold").grid(row=1,column=i,sticky="w",padx=(0,7))
            MathLabel(result,textvariable=self.reference[i],color=GRAY,size=9).grid(row=2,column=i,sticky="w",padx=(0,7))
        MathLabel(plot,textvariable=self.extra,size=10,color=INK).pack(anchor="w",pady=3)
        note=ttk.Label(plot,textvariable=self.note,wraplength=650,justify="left");note.pack(side="bottom",fill="x",pady=4)
        plot.bind("<Configure>",lambda e:note.configure(wraplength=max(200,e.width-12)))
        self.fig=Figure(figsize=(10,7),dpi=100);self.fig.subplots_adjust(left=.085,right=.97,bottom=.115,top=.94,hspace=.46,wspace=.31)
        gs=self.fig.add_gridspec(2,2,height_ratios=[1.14,1])
        self.cap=self.fig.add_subplot(gs[0,0]);self.vec=self.fig.add_subplot(gs[0,1]);self.g1=self.fig.add_subplot(gs[1,0]);self.g2=self.fig.add_subplot(gs[1,1])
        self.canvas=FigureCanvasTkAgg(self.fig,master=plot);self.canvas.get_tk_widget().pack(fill="both",expand=True)
    def reset(self):
        m=Model()
        for k,v in self.vars.items():v.set(getattr(m,k))
        self.connected.set(m.connected);self.inserted.set(m.inserted)
        for var in (self.charges,self.polar,self.field,self.vectors):var.set(True)
        self.material.set("Benutzerdefiniert");self.status.set("");self.schedule()
    def schedule(self):
        if self.job is not None:self.root.after_cancel(self.job)
        self.job=self.root.after(25,self.redraw)
    def redraw(self):
        self.job=None;m=self.model()
        for i,(_,val,ref,_) in enumerate(metrics(m)):
            self.readings[i].set(val);self.reference[i].set("Luft: "+ref)
        self.extra.set("wirksam: "+r"$\varepsilon_\mathrm{r}=$ "+fmt(m.k,1)+r"     $\Delta Q=$ "+fmt(m.deltaQ*1e9,3)+r" nC     Polarisation $P=$ "+fmt(m.P*1e6,3)+r" $\mathrm{\mu C/m^2}$")
        plot_capacitor(self.cap,m,self.charges.get(),self.polar.get(),self.field.get());plot_vectors(self.vec,m,self.vectors.get())
        plot_factors(self.g1,m,0);plot_factors(self.g2,m,1)
        self.note.set(state_text(m)+"  Modell: keine Randfelder, vollständig gefüllter Spalt; Ladungszeichen und Dipole schematisch (freie Ladungen an den Platten zur besseren Lesbarkeit nach außen versetzt). Wechsel der Randbedingung startet jeweils vom selben Luftzustand, nicht vom zuletzt dargestellten Zustand.")
        self.canvas.draw_idle()

def tests():
    import unittest
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    class Test(unittest.TestCase):
        def test_air(self):
            for connected in (True,False):
                m=Model(inserted=False,connected=connected);self.assertEqual(m.k,1);self.assertAlmostEqual(m.C,m.C0);self.assertAlmostEqual(m.Q,m.Q0);self.assertAlmostEqual(m.E,m.E0);self.assertEqual(m.P,0)
        def test_connected(self):
            m=Model();self.assertAlmostEqual(m.C/m.C0,4);self.assertAlmostEqual(m.Q/m.Q0,4);self.assertAlmostEqual(m.U,m.voltage);self.assertAlmostEqual(m.E,m.E0)
        def test_isolated(self):
            m=Model(connected=False);self.assertAlmostEqual(m.C/m.C0,4);self.assertEqual(m.Q,m.Q0);self.assertAlmostEqual(m.U,m.voltage/4);self.assertAlmostEqual(m.E,m.E0/4)
        def test_fields(self):
            for connected in (True,False):
                for inserted in (True,False):
                    for k in (1,2.1,5,10):
                        m=Model(er=k,connected=connected,inserted=inserted)
                        self.assertAlmostEqual(m.Efree+m.Epol,m.E,places=8)
                        self.assertAlmostEqual(m.sigma_free,EPS0*m.E+m.P,places=14)
        def test_zero(self):
            for connected in (True,False):
                m=Model(voltage=0,connected=connected)
                self.assertEqual(m.Q,0);self.assertEqual(m.P,0);self.assertEqual(m.E,0);self.assertGreater(m.C,0)
        def test_geometry(self):
            m=Model();self.assertAlmostEqual(replace(m,area=250).C/m.C,.5);self.assertAlmostEqual(replace(m,gap=2).C/m.C,2)
        def test_factors(self):
            for connected in (True,False):
                for k in (1.,2.,5.,10.):
                    m=Model(er=k,connected=connected);v=factors(k,connected)
                    for a,b in zip(v,(m.C/m.C0,m.Q/m.Q0,m.U/m.voltage,m.E/m.E0)):self.assertAlmostEqual(float(a),b)
        def test_delta(self):
            self.assertAlmostEqual(Model().deltaQ,3*Model().Q0);self.assertEqual(Model(connected=False).deltaQ,0)
        def test_parse(self):
            self.assertEqual(parse("2,1",1,10,.1),2.1);self.assertEqual(parse("2.1",1,10,.1),2.1)
            for v in ("NaN","0","11","1,2.3",""):
                with self.assertRaises(ValueError):parse(v,1,10,.1)
        def test_render(self):
            f=Figure(figsize=(10,7));FigureCanvasAgg(f);a,b,c,d=f.subplots(2,2).flat
            for m in (Model(),Model(connected=False),Model(inserted=False),Model(voltage=0),Model(area=600,gap=1,voltage=250,er=10)):
                plot_capacitor(a,m);plot_vectors(b,m);plot_factors(c,m,0);plot_factors(d,m,1);f.canvas.draw()
            plot_capacitor(a,Model(),False,False,False);plot_vectors(b,Model(),False);f.canvas.draw()
        def test_math(self):
            for label in (r"$\varepsilon_\mathrm{r,eff}=$ 4,0",r"$P=$ 0,664 $\mathrm{\mu C/m^2}$",r"Ausgangsspannung $U_0$"):
                self.assertGreater(len(math_png(label)),100)
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Test)).wasSuccessful():raise SystemExit(1)
if __name__=="__main__":
    if "--test" in sys.argv:tests()
    else:
        root=tk.Tk();App(root);root.mainloop()
