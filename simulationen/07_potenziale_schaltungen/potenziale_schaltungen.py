"""Potenziale und Spannungen in Schaltungen – Physik Kursstufe (1.10).
Python 3, NumPy, Matplotlib, Tkinter. Aufruf mit --test für Modelltests.
Ideale Gleichspannungsquellen, Leitungen, Schalter, lineare Widerstände.
"""
import math
import base64
from io import BytesIO
import re
import sys
import tkinter as tk
from tkinter import ttk
from dataclasses import dataclass
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.patches import Rectangle, Circle
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.mathtext import MathTextParser
from matplotlib.font_manager import FontProperties
from PIL import Image, ImageColor

BLUE="#1765a3"; RED="#c83d42"; GREEN="#14804a"; PURPLE="#8854a1"; INK="#344550"; GRAY="#87949d"
MODES=("Spannungsquellen in Reihe","Reihenschaltung von Widerständen","Parallelschaltung mit Schaltern","Spannungsteiler (Potentiometer)","Getrennte Schaltungsteile")
def fmt(x,n=2):
    if x is None or not math.isfinite(x):return "nicht bestimmt"
    if abs(x)<.5*10**(-n):x=0.
    return f"{x:.{n}f}".replace(".",",")
def parse(s,lo,hi,step):
    s=s.strip()
    if not re.fullmatch(r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)",s):raise ValueError("Bitte eine Zahl eingeben.")
    x=float(s.replace(",","."))
    if not math.isfinite(x) or not lo<=x<=hi:raise ValueError(f"Zulässig: {fmt(lo)} bis {fmt(hi)}.")
    return round(round(x/step)*step,8)
@dataclass
class Edge:
    a:str
    b:str
    kind:str
    value:float
    label:str
@dataclass
class Circuit:
    nodes:dict
    edges:list
    paths:dict
    note:str

@dataclass
class Model:
    mode:int=0
    u1:float=2.
    u2:float=2.
    u3:float=2.
    p1:bool=False
    p2:bool=False
    p3:bool=False
    r1:float=100.
    r2:float=200.
    r3:float=200.
    ratio:float=50.
    s1:bool=True
    s2:bool=True
    def circuit(self):
        def src(a,b,i):return Edge(a,b,"source",getattr(self,"u"+str(i))*(-1 if getattr(self,"p"+str(i)) else 1),"U"+str(i))
        def res(a,b,i,r=None):return Edge(a,b,"resistor",getattr(self,"r"+str(i)) if r is None else r,"R"+str(i))
        def sw(a,b,i):return Edge(a,b,"wire" if getattr(self,"s"+str(i)) else "open",0.,"S"+str(i))
        def wire(a,b):return Edge(a,b,"wire",0.,"")
        if self.mode==0:
            return Circuit(dict(A=(1,3),B=(4,3),C=(7,3),D=(10,3)),[src("A","B",1),src("B","C",2),src("C","D",3)],{"A – B – C – D":list("ABCD")},"Entlang einer Quelle steigt das Potenzial vom Minus- zum Pluspol um den Betrag der Quellenspannung. Der Stromkreis ist offen.")
        if self.mode==1:
            return Circuit(dict(A=(1,1),B=(1,5),C=(5.5,5),D=(10,5),E=(10,1)),[src("A","B",1),res("B","C",1),res("C","D",2),res("D","E",3),sw("E","A",1)],{"Umlauf A – B – C – D – E – A":list("ABCDEA")},"Bei geschlossenem Schalter gilt für den Umlauf: Summe der vorzeichenbehafteten Potenzialänderungen = 0. Bei offenem Schalter fließt kein Strom.")
        if self.mode==2:
            return Circuit(dict(A=(1,1),B=(1,5),C=(5,5),D=(9,5),E=(5,3),F=(9,3),G=(5,1),H=(9,1)),[src("A","B",1),wire("B","C"),wire("C","D"),res("C","E",1),res("D","F",2),sw("E","G",1),sw("F","H",2),wire("A","G"),wire("G","H")],{"Zweig 1: A – B – C – E – G – A":list("ABCEGA"),"Zweig 2: A – B – C – D – F – H – G – A":list("ABCDFHGA")},"Bei offenem Zweig fällt am Widerstand keine Spannung ab (kein Stromfluss). Die gesamte Zweigspannung liegt am geöffneten Schalter.")
        if self.mode==3:
            return Circuit(dict(A=(1,1),B=(1,5),C=(9,5),D=(9,3),E=(9,1)),[src("A","B",1),wire("B","C"),res("C","D",1,self.r1*(1-self.ratio/100)),res("D","E",2,self.r1*self.ratio/100),wire("E","A")],{"Umlauf A – B – C – D – E – A":list("ABCDEA")},"Unbelasteter Spannungsteiler: Die beiden Teilwiderstände gehören zu einem Potentiometer mit konstantem Gesamtwiderstand. Der Abgriff D ist verschiebbar (1–99 %).")
        return Circuit(dict(A=(1,3),B=(4,3),C=(7,3),D=(10,3)),[src("A","B",1),sw("B","C",1),src("C","D",2)],{"A – B – C – D":list("ABCD")},"Ist der Schalter offen, haben beide Teile keinen gemeinsamen elektrischen Bezug. Nur Spannungen innerhalb desselben Teils sind bestimmt.")

def route_options(c,start,end):
    """Einfache Knotenwege und Umläufe. Offene Schalter bleiben als
    geometrische Kanten enthalten, nicht als leitende elektrische Verbindung."""
    adj={n:[] for n in c.nodes}
    for e in c.edges:
        adj[e.a].append(e.b);adj[e.b].append(e.a)
    routes=[]
    def visit(path):
        for n in sorted(adj[path[-1]]):
            if n==end and (start!=end or len(path)>=3):
                routes.append(tuple(path+[n]))
            elif n not in path:
                visit(path+[n])
    visit([start])
    if not routes and start==end:routes=[(start,)]
    return sorted(routes,key=lambda route:(len(route),route))

def route_label(route):
    return " → ".join(route) if len(route)>1 else route[0]+" (Einzelknoten)"

def route_edges(c,route):
    pairs={frozenset(pair) for pair in zip(route,route[1:])}
    return [e for e in c.edges if frozenset((e.a,e.b)) in pairs]

class Solution:
    """MNA pro Zusammenhangskomponente. Eine lokale Hilfsnull je Insel
    dient nur der Rechnung; absolute Werte nur in der Massekomponente."""
    def __init__(self,c,ground):
        self.c=c;self.ground=ground;self.group={};self.local={};self.currents={}
        adj={n:set() for n in c.nodes}
        for e in c.edges:
            if e.kind!="open":adj[e.a].add(e.b);adj[e.b].add(e.a)
        for n in c.nodes:
            if n in self.group:continue
            comp=[n];self.group[n]=n
            for a in comp:
                for b in sorted(adj[a]):
                    if b not in self.group:self.group[b]=n;comp.append(b)
            ref=ground if ground in comp else comp[0]
            others=[a for a in comp if a!=ref];idx={a:i for i,a in enumerate(others)}
            edges=[(i,e) for i,e in enumerate(c.edges) if e.a in comp and e.kind!="open"]
            ideal=[(i,e) for i,e in edges if e.kind!="resistor"]
            l=len(others);mat=np.zeros((l+len(ideal),l+len(ideal)));rhs=np.zeros(len(mat))
            def incidence(e):
                v=np.zeros(l)
                if e.a in idx:v[idx[e.a]]=1
                if e.b in idx:v[idx[e.b]]=-1
                return v
            for i,e in edges:
                if e.kind=="resistor":
                    v=incidence(e);mat[:l,:l]+=np.outer(v,v)/e.value
            for j,(i,e) in enumerate(ideal,l):
                v=incidence(e);mat[:l,j]=v;mat[j,:l]=v;rhs[j]=-e.value
            x=np.linalg.solve(mat,rhs) if len(mat) else np.array([])
            self.local[ref]=0.
            for a,k in idx.items():self.local[a]=float(x[k])
            for i,e in edges:
                if e.kind=="resistor":self.currents[i]=(self.local[e.a]-self.local[e.b])/e.value
            for j,(i,e) in enumerate(ideal,l):self.currents[i]=float(x[j])
        for i,e in enumerate(c.edges):
            if e.kind=="open":self.currents[i]=0.
    def potential(self,n):
        return self.local[n] if self.group[n]==self.group[self.ground] else None
    def voltage(self,a,b):
        return self.local[b]-self.local[a] if self.group[a]==self.group[b] else None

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

def draw_circuit(ax,c,sol,a,b,show=True,current=True,route=None):
    ax.clear();ax.set_title("Schaltbild",loc="left",fontweight="bold",fontsize=13);ax.set_aspect("equal",adjustable="box");ax.set_xlim(-.85,12.05);ax.set_ylim(-.55,6.55);ax.axis("off")
    selected={id(e) for e in route_edges(c,route or ())}
    for i,e in enumerate(c.edges):
        p=np.array(c.nodes[e.a],float);q=np.array(c.nodes[e.b],float);d=q-p;length=np.linalg.norm(d);u=d/length;v=np.array([-u[1],u[0]]);mid=(p+q)/2
        span=min(.66,length*.3)
        color=INK
        if id(e) in selected:
            portions=[(p,q)] if e.kind!="open" else [(p,mid-span*u),(mid+span*u,q)]
            for l0,r0 in portions:
                ax.plot(*np.array([l0,r0]).T,color=PURPLE,lw=8,alpha=.27,
                        solid_capstyle="round",zorder=0)
        if e.kind=="wire" and not e.label:
            ax.plot(*np.array([p,q]).T,color=color,lw=2)
        else:
            l,r=mid-span*u,mid+span*u
            for x,y in [(p,l),(r,q)]:ax.plot(*np.array([x,y]).T,color=color,lw=2)
            if e.kind=="source":
                for pos,sign in [(-.12,-1),(.12,1)]:
                    plus=sign*(1 if e.value>=0 else -1)>0
                    h=.46 if plus else .25;center=mid+pos*u
                    ax.plot(*np.array([center-h*v,center+h*v]).T,color=color,lw=2.2)
                ax.plot(*np.array([l,mid-.12*u]).T,color=color,lw=2);ax.plot(*np.array([mid+.12*u,r]).T,color=color,lw=2)
                label=mathlabel(e.label)+" = "+fmt(abs(e.value),1)+" V"
            elif e.kind=="resistor":
                poly=np.array([l+.20*v,r+.20*v,r-.20*v,l-.20*v,l+.20*v]);ax.plot(*poly.T,color=color,lw=1.8);label=mathlabel(e.label)+" = "+fmt(e.value,1)+" Ω"
            else:
                end=r if e.kind=="wire" else r+.46*v
                ax.plot(*np.array([l,end]).T,color=color,lw=2)
                for x in (l,r):ax.add_patch(Circle(x,.055,fc="white",ec=INK,lw=1.3,zorder=4))
                label=mathlabel(e.label)+(" zu" if e.kind=="wire" else " offen")
            # labels above horizontal symbols; left/right of vertical symbols
            off=v*.72
            if abs(u[1])>.5:
                off=np.array([-.58,0])
                ha="right" if off[0]<0 else "left"
            else:
                off=np.array([0,-.72 if len(c.nodes)==4 else .83]);ha="center"
            if e.kind=="source" and abs(u[1])>.5:off=np.array([.63,0]);ha="left"
            ax.text(*(mid+off),label,ha=ha,va="center",fontsize=9,color=INK)
        if current and show and abs(sol.currents[i])>1e-8:
            sign=1 if sol.currents[i]>0 else -1
            lead=length if e.kind=="wire" and not e.label else length/2-span
            base=p+min(length*.18,lead*.5)*u
            half=min(.23,lead*.40)
            ax.annotate("",xy=base+half*sign*u,xytext=base-half*sign*u,arrowprops=dict(arrowstyle="-|>",color=GREEN,lw=1.6,mutation_scale=9,shrinkA=0,shrinkB=0))
    for n,(x,y) in c.nodes.items():
        p=sol.potential(n);ax.scatter(x,y,s=31,color=INK,zorder=6)
        # Knotenbeschriftungen außerhalb der Leitungen, ohne deckende Textflächen.
        if len(c.nodes)==4:loc=(0,.52);ha="center"
        elif y>=4.9:loc=(0,.48);ha="center"
        elif y<=1.1:loc=(0,-.48);ha="center"
        else:loc=(.48,0);ha="left"
        if n==sol.ground and len(c.nodes)>4 and 1<x<8 and (y>=4.9 or y<=1.1):
            loc=(.45,.48 if y>=4.9 else -.48);ha="left"
        label=n+("  "+fmt(p,1)+" V" if show and p is not None else "  ?" if show else "")
        ax.text(x+loc[0],y+loc[1],label,ha=ha,va="center",fontsize=10,color=INK,fontweight="medium",clip_on=False)
        radii=[(radius,col) for radius,col,sel in [(.15,BLUE,a),(.23,RED,b),(.31,GREEN,sol.ground)] if n==sel]
        for radius,col in radii:ax.add_patch(Circle((x,y),radius,fill=False,ec=col,lw=2,zorder=7))
        if n==sol.ground:
            # Masseleitung in den freien Außenraum führen; normale Ausrichtung des Erdungssymbols.
            if len(c.nodes)==4:
                gx=x;gy=y-.58;route=[(x,y-.31),(gx,gy)]
            elif y>=4.9 or y<=1.1:
                if x<=1 or x>=8:
                    side=-1 if x<=1 else 1;gx=x+.99*side;gy=y-.20
                    route=[(x+.31*side,y),(gx,y),(gx,gy)]
                elif y>=4.9:
                    gx=x-.55;gy=y+.72
                    route=[(x,y+.31),(x,y+1.02),(gx,y+1.02),(gx,gy)]
                else:
                    gx=x;gy=y-.83;route=[(x,y-.31),(gx,gy)]
            else:
                side=-1;gx=x+.67*side;gy=y-.28
                route=[(x+.31*side,y),(gx,y),(gx,gy)]
            ax.plot(*np.array(route).T,color=GREEN,lw=1.5)
            for k,w in enumerate((.39,.26,.12)):ax.plot([gx-w/2,gx+w/2],[gy-.08*k]*2,color=GREEN,lw=1.5)
    ax.text(.5,-.04,"Blau: A (COM)   Rot: B (V)   Grün: Masse / Stromrichtung"+("   Violett: Weg" if route else ""),transform=ax.transAxes,ha="center",fontsize=9,color=INK)
def draw_profile(ax,sol,path,show,a,b):
    ax.clear();ax.set_title("Potenziale entlang des gewählten Wegs",loc="left",fontweight="bold",fontsize=12)
    ax.set_ylabel(r"$\varphi$ / V");ax.set_xlabel("Knoten (Wegfolge, kein Längenmaßstab)");xs=np.arange(len(path))
    ax.set_xticks(xs,path);ax.set_xlim(-.45,len(path)-.55);ax.axhline(0,color=GRAY,lw=1);ax.grid(axis="y",alpha=.25)
    ax.yaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:fmt(x,1)))
    if not show:
        ax.text(.5,.52,"Im Übungsmodus ausgeblendet",transform=ax.transAxes,ha="center",color=GRAY);ax.set_ylim(-1,1);return
    ys=np.array([sol.potential(n) if sol.potential(n) is not None else np.nan for n in path]);finite=ys[np.isfinite(ys)]
    ext=max(np.max(abs(finite)) if len(finite) else 0,1.)
    lo=min(0,np.min(finite) if len(finite) else 0)-.20*ext
    hi=max(0,np.max(finite) if len(finite) else 0)+.28*ext
    ax.set_ylim(lo,hi)
    for i in range(len(path)-1):
        if np.isfinite(ys[i:i+2]).all():
            edge=next(e for e in sol.c.edges if {e.a,e.b}=={path[i],path[i+1]})
            ax.plot(xs[i:i+2],ys[i:i+2],color=PURPLE,lw=2,ls="--" if edge.kind=="open" else "-")
    for i,(n,y) in enumerate(zip(path,ys)):
        if math.isfinite(y):
            ax.scatter(i,y,color=RED if n==b else BLUE if n==a else INK,s=36,zorder=4)
            # Beschriftung zur Diagrammmitte versetzen, nicht über den oberen Rand.
            below=(y-lo)/(hi-lo)>.65
            ax.annotate(fmt(y,1),(i,y),xytext=(0,-7 if below else 7),
                        textcoords="offset points",ha="center",
                        va="top" if below else "bottom",fontsize=9)
        else:ax.text(i,.5,"?",ha="center",transform=ax.get_xaxis_transform(),color=GRAY,fontsize=13)
    if np.any(~np.isfinite(ys)):ax.text(.98,.94,"? = ohne Bezug",transform=ax.transAxes,ha="right",va="top",color=GRAY,fontsize=9)

class App:
    def __init__(self,root):
        self.root=root;root.title("Potenziale und Spannungen in Schaltungen – Physik Kursstufe");root.geometry("1350x860");root.minsize(1000,690)
        self.mode=tk.IntVar(value=0);self.vars={k:(tk.BooleanVar(value=v) if isinstance(v,bool) else tk.DoubleVar(value=v)) for k,v in vars(Model()).items() if k!="mode"}
        self.ground=tk.StringVar();self.a=tk.StringVar();self.b=tk.StringVar();self.path=tk.StringVar();self.path_start=tk.StringVar();self.path_end=tk.StringVar();self.path_status=tk.StringVar();self.path_delta=tk.StringVar();self.highlight=tk.BooleanVar(value=True);self.route_map={};self.role=tk.StringVar(value="b")
        self.practice=tk.BooleanVar(value=False);self.currents=tk.BooleanVar(value=True);self.reveal=False
        self.status=tk.StringVar();self.result=tk.StringVar();self.potential_values=[tk.StringVar() for _ in range(3)];self.current_values=[tk.StringVar() for _ in range(3)];self.potential_titles=[tk.StringVar() for _ in range(3)];self.current_titles=[tk.StringVar() for _ in range(3)];self.note=tk.StringVar();self.answer=tk.StringVar();self.unknown=tk.BooleanVar(value=False);self.feedback=tk.StringVar()
        self.job=None;self.build();self.change_mode()
    def model(self):return Model(mode=self.mode.get(),**{k:v.get() for k,v in self.vars.items()})
    def slider(self,parent,key,title,lo,hi,step,unit):
        var=self.vars[key];row=ttk.Frame(parent);row.pack(fill="x",pady=(3,0));MathLabel(row,text=title).pack(side="left")
        sv=tk.StringVar(value=fmt(var.get(),1));ttk.Label(row,text=unit).pack(side="right",padx=(3,0));entry=ttk.Entry(row,width=7,justify="right",textvariable=sv);entry.pack(side="right")
        def sync(*_):sv.set(fmt(var.get(),1))
        var.trace_add("write",sync)
        def apply(value):
            v=round(round(float(value)/step)*step,8)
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
        sc=tk.Canvas(sidebar,width=330,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
        sc.pack(side="left",fill="y",expand=True);bar=ttk.Scrollbar(sidebar,orient="vertical",command=sc.yview);bar.pack(side="right",fill="y");sc.configure(yscrollcommand=bar.set)
        controls=ttk.Frame(sc);win=sc.create_window((0,0),window=controls,anchor="nw")
        controls.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
        sc.bind("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units"));sc.bind("<Button-4>",lambda e:sc.yview_scroll(-1,"units"));sc.bind("<Button-5>",lambda e:sc.yview_scroll(1,"units"))
        model=ttk.LabelFrame(controls,text="Schaltung",padding=7);model.pack(fill="x",pady=3)
        self.combo=ttk.Combobox(model,values=MODES,state="readonly");self.combo.current(0);self.combo.pack(fill="x");self.combo.bind("<<ComboboxSelected>>",self.change_mode)
        self.param=ttk.LabelFrame(controls,text="Schaltungsparameter",padding=7);self.param.pack(fill="x",pady=3)
        self.frames={}
        for i in range(1,4):
            f=ttk.Frame(self.param);self.frames["u"+str(i)]=f;self.slider(f,"u"+str(i),f"Quellenspannung $U_{{{i}}}$",0,12,.1,"V");ttk.Checkbutton(f,text=f"Quelle {i} umpolen",variable=self.vars["p"+str(i)],command=self.schedule).pack(anchor="w")
            f=ttk.Frame(self.param);self.frames["r"+str(i)]=f;self.slider(f,"r"+str(i),f"Widerstand $R_{{{i}}}$",10,1000,1,"Ω")
        f=ttk.Frame(self.param);self.frames["ratio"]=f;self.slider(f,"ratio","Abgriff",1,99,1,"%")
        for i in range(1,3):
            f=ttk.Frame(self.param);self.frames["s"+str(i)]=f;math_check(f,f"Schalter $S_{{{i}}}$ geschlossen",variable=self.vars["s"+str(i)],command=self.schedule).pack(anchor="w")
        probe=ttk.LabelFrame(controls,text="Multimeter-Anschlüsse und Masse",padding=7);probe.pack(fill="x",pady=3);self.selectors={}
        for key,title,var,col in [("ground",r"Masse ($\varphi = 0\,\mathrm{V}$)",self.ground,GREEN),("a","Multimeter A (COM)",self.a,BLUE),("b","Multimeter B (V)",self.b,RED)]:
            row=ttk.Frame(probe);row.pack(fill="x",pady=1);ttk.Radiobutton(row,variable=self.role,value=key).pack(side="left");MathLabel(row,text=title,color=col).pack(side="left")
            cb=ttk.Combobox(row,textvariable=var,state="readonly",width=5);cb.pack(side="right");cb.bind("<<ComboboxSelected>>",lambda e:self.schedule());self.selectors[key]=cb
        ttk.Label(probe,text="Auswahl links aktivieren, dann auf einen Knoten im Schaltbild klicken.",wraplength=300).pack(anchor="w")
        ttk.Button(probe,text="Messleitungen A und B tauschen",command=self.swap).pack(fill="x",pady=2)
        pathframe=ttk.LabelFrame(controls,text="Weg für Potenzialdiagramm",padding=7);pathframe.pack(fill="x",pady=3)
        row=ttk.Frame(pathframe);row.pack(fill="x")
        ttk.Label(row,text="Start").pack(side="left")
        self.startcombo=ttk.Combobox(row,textvariable=self.path_start,state="readonly",width=4);self.startcombo.pack(side="left",padx=(4,9))
        ttk.Label(row,text="Ende").pack(side="left")
        self.endcombo=ttk.Combobox(row,textvariable=self.path_end,state="readonly",width=4);self.endcombo.pack(side="left",padx=4)
        for cb in (self.startcombo,self.endcombo):cb.bind("<<ComboboxSelected>>",self.change_route)
        self.pathcombo=ttk.Combobox(pathframe,textvariable=self.path,state="readonly");self.pathcombo.pack(fill="x",pady=(4,2));self.pathcombo.bind("<<ComboboxSelected>>",lambda e:self.schedule())
        row=ttk.Frame(pathframe);row.pack(fill="x",pady=2)
        ttk.Button(row,text="Richtung umkehren",command=self.reverse_route).pack(side="left",fill="x",expand=True)
        ttk.Button(row,text="COM → V",command=self.multimeter_route).pack(side="left",fill="x",expand=True,padx=(4,0))
        ttk.Checkbutton(pathframe,text="Weg im Schaltbild markieren",variable=self.highlight,command=self.render).pack(anchor="w")
        ttk.Label(pathframe,textvariable=self.path_status,wraplength=300,foreground=PURPLE).pack(anchor="w")
        MathLabel(pathframe,textvariable=self.path_delta,color=PURPLE).pack(anchor="w")

        disp=ttk.LabelFrame(controls,text="Darstellung",padding=7);disp.pack(fill="x",pady=3)
        ttk.Checkbutton(disp,text="Stromrichtung anzeigen",variable=self.currents,command=self.render).pack(anchor="w")
        ttk.Checkbutton(disp,text="Übungsmodus (Werte ausblenden)",variable=self.practice,command=self.schedule).pack(anchor="w")
        self.ex=ttk.Frame(disp);ttk.Label(self.ex,text="Berechne die Spannung B (V) gegen A (COM).",wraplength=280).pack(anchor="w")
        row=ttk.Frame(self.ex);row.pack(fill="x");MathLabel(row,text=r"$U_{\mathrm{AB}} =$").pack(side="left");ans=ttk.Entry(row,textvariable=self.answer,width=9);ans.pack(side="left");ans.bind("<Return>",lambda e:self.check());ttk.Label(row,text="V").pack(side="left")
        ttk.Checkbutton(self.ex,text="nicht bestimmt",variable=self.unknown).pack(anchor="w");row=ttk.Frame(self.ex);row.pack(fill="x")
        ttk.Button(row,text="Prüfen",command=self.check).pack(side="left",fill="x",expand=True);ttk.Button(row,text="Lösung zeigen",command=self.show_solution).pack(side="left",fill="x",expand=True)
        ttk.Label(self.ex,textvariable=self.feedback,wraplength=300).pack(anchor="w")
        self.resetbutton=ttk.Button(disp,text="Ausgangszustand",command=self.reset);self.resetbutton.pack(fill="x",pady=3)
        ttk.Label(controls,textvariable=self.status,foreground="#a14d16",wraplength=300).pack(fill="x")
        plot=ttk.Frame(main);plot.pack(side="right",fill="both",expand=True)
        ttk.Label(plot,text="Potenziale und Spannungen in Schaltungen",font=("TkDefaultFont",15,"bold")).pack(anchor="w",pady=(0,3))
        readout=ttk.Frame(plot,padding=(0,4));readout.pack(fill="x",pady=(0,5))
        for col in range(3):readout.columnconfigure(col,weight=1,uniform="readings")
        ttk.Label(readout,text="Multimeter – Gleichspannung",foreground=INK,font=("TkDefaultFont",10,"bold")).grid(row=0,column=0,sticky="w")
        MathLabel(readout,textvariable=self.result,size=14,weight="bold").grid(row=1,column=0,columnspan=3,sticky="w",pady=(0,7))
        ttk.Separator(readout).grid(row=2,column=0,columnspan=3,sticky="ew",pady=(0,5))
        for i,col in enumerate((BLUE,RED,GREEN)):
            ttk.Label(readout,textvariable=self.potential_titles[i],foreground=col,font=("TkDefaultFont",10)).grid(row=3,column=i,sticky="w")
            MathLabel(readout,textvariable=self.potential_values[i],size=12,weight="bold").grid(row=4,column=i,sticky="w",pady=(1,5))
        self.current_widgets=[]
        for i in range(3):
            title=MathLabel(readout,textvariable=self.current_titles[i],size=10)
            val=ttk.Label(readout,textvariable=self.current_values[i],font=("TkDefaultFont",11))
            title.grid(row=5,column=i,sticky="w",pady=(3,0));val.grid(row=6,column=i,sticky="w")
            self.current_widgets.append((title,val))
        note_label=ttk.Label(plot,textvariable=self.note,wraplength=620,justify="left");note_label.pack(side="bottom",fill="x",pady=4)
        plot.bind("<Configure>",lambda e:note_label.configure(wraplength=max(200,e.width-12)))
        self.fig=Figure(figsize=(9,7),dpi=100);self.fig.subplots_adjust(left=.085,right=.97,bottom=.10,top=.95,hspace=.34)
        gs=self.fig.add_gridspec(2,1,height_ratios=[1.7,1]);self.ax=self.fig.add_subplot(gs[0]);self.prof=self.fig.add_subplot(gs[1]);self.canvas=FigureCanvasTkAgg(self.fig,master=plot);self.canvas.get_tk_widget().pack(fill="both",expand=True);self.canvas.mpl_connect("button_press_event",self.click)
    def change_mode(self,event=None):
        self.mode.set(self.combo.current());mode=self.mode.get()
        for k,f in self.frames.items():f.pack_forget()
        for k in [("u1","u2","u3"),("u1","r1","r2","r3","s1"),("u1","r1","r2","s1","s2"),("u1","r1","ratio"),("u1","u2","s1")][mode]:self.frames[k].pack(fill="x")
        c=self.model().circuit();nodes=list(c.nodes)
        for cb in self.selectors.values():cb.configure(values=nodes)
        self.ground.set(nodes[0]);self.a.set(nodes[0]);self.b.set(nodes[-1] if mode in (0,4) else "E" if mode==2 else "D")
        self.startcombo.configure(values=nodes);self.endcombo.configure(values=nodes)
        initial=tuple(next(iter(c.paths.values())))
        self.path_start.set(initial[0]);self.path_end.set(initial[-1])
        self.populate_routes(initial);self.schedule()
    def populate_routes(self,preferred=None):
        routes=route_options(self.model().circuit(),self.path_start.get(),self.path_end.get())
        self.route_map={route_label(r):r for r in routes}
        self.pathcombo.configure(values=list(self.route_map))
        chosen=route_label(preferred) if preferred is not None else self.path.get()
        self.path.set(chosen if chosen in self.route_map else next(iter(self.route_map)))
    def change_route(self,event=None):
        self.populate_routes();self.schedule()
    def reverse_route(self):
        chosen=self.route_map[self.path.get()]
        start,end=self.path_start.get(),self.path_end.get()
        self.path_start.set(end);self.path_end.set(start)
        self.populate_routes(tuple(reversed(chosen)));self.schedule()
    def multimeter_route(self):
        self.path_start.set(self.a.get());self.path_end.set(self.b.get())
        self.populate_routes();self.schedule()
    def reset(self):
        for k,v in vars(Model()).items():
            if k in self.vars:self.vars[k].set(v)
        self.practice.set(False);self.currents.set(True);self.highlight.set(True);self.status.set("");self.change_mode()
    def swap(self):
        a,b=self.a.get(),self.b.get();self.a.set(b);self.b.set(a);self.schedule()
    def click(self,event):
        if event.inaxes!=self.ax or event.button!=1 or event.xdata is None:return
        c=self.model().circuit();p=np.array([event.x,event.y])
        n=min(c.nodes,key=lambda n:np.linalg.norm(self.ax.transData.transform(c.nodes[n])-p))
        if np.linalg.norm(self.ax.transData.transform(c.nodes[n])-p)<20:
            {"ground":self.ground,"a":self.a,"b":self.b}[self.role.get()].set(n);self.schedule()
    def schedule(self):
        self.reveal=False;self.feedback.set("");self.answer.set("");self.unknown.set(False)
        if self.job is not None:self.root.after_cancel(self.job)
        self.job=self.root.after(25,self.render)
    def solution(self):return Solution(self.model().circuit(),self.ground.get())
    def check(self):
        u=self.solution().voltage(self.a.get(),self.b.get())
        if self.unknown.get():ok=u is None
        else:
            try:val=parse(self.answer.get(),-100,100,.001)
            except ValueError as e:self.feedback.set(str(e));return
            ok=u is not None and abs(val-u)<=.025
        self.feedback.set("Richtig!" if ok else "Noch nicht richtig. Beachte Bezug, Vorzeichen und Schalterstellung.")
    def show_solution(self):self.reveal=True;self.render()
    def render(self):
        self.job=None;c=self.model().circuit();sol=Solution(c,self.ground.get());a,b=self.a.get(),self.b.get();show=not self.practice.get() or self.reveal
        if self.practice.get():self.ex.pack(fill="x",before=self.resetbutton)
        else:self.ex.pack_forget()
        route=self.route_map[self.path.get()]
        draw_circuit(self.ax,c,sol,a,b,show,self.currents.get(),route if self.highlight.get() else None)
        draw_profile(self.prof,sol,route,show,a,b)
        status=f"{len(self.route_map)} Weg"+("e" if len(self.route_map)!=1 else "")
        if len(route)==1:status="Kein Umlauf möglich – Einzelknoten"
        elif route[0]==route[-1]:status+=" (Umläufe)"
        if any(e.kind=="open" for e in route_edges(c,route)):status+=" · offener Schalter (kein durchgehend leitender Weg)"
        self.path_status.set(status)
        delta=sol.voltage(route[0],route[-1])
        self.path_delta.set(r"$\Delta\varphi_{\mathrm{Start}\to\mathrm{Ende}} =$ "+((fmt(delta)+" V" if delta is not None else "nicht bestimmt") if show else "?"))
        def val(x):return fmt(x)+" V" if x is not None else "nicht bestimmt"
        pa,pb,u=sol.potential(a),sol.potential(b),sol.voltage(a,b)
        self.result.set(r"$U_{\mathrm{AB}} = \varphi_{\mathrm{B}} - \varphi_{\mathrm{A}} =$ "+(val(u) if show else "?"))
        for var,label in zip(self.potential_titles,(f"A (COM) · Knoten {a}",f"B (V) · Knoten {b}",f"Masse · Knoten {self.ground.get()}")):var.set(label)
        for var,value,prefix in zip(self.potential_values,(val(pa) if show else "?  V",val(pb) if show else "?  V","0,00 V"),(r"$\varphi_{\mathrm{A}} =$ ",r"$\varphi_{\mathrm{B}} =$ ",r"$\varphi =$ ")):var.set(prefix+value)
        resistors=[(i,e) for i,e in enumerate(c.edges) if e.kind=="resistor"]
        for j,(title,widget) in enumerate(self.current_widgets):
            if j<len(resistors):
                i,e=resistors[j];self.current_titles[j].set(f"Strom durch {mathlabel(e.label)} ({e.a} → {e.b})")
                self.current_values[j].set(fmt(sol.currents[i]*1000,2)+" mA" if show else "?  mA")
                title.grid();widget.grid()
            else:title.grid_remove();widget.grid_remove()
        self.note.set(c.note+"\nIdealmodell: Leitungen und geschlossene Schalter widerstandslos; Multimeter im Spannungsmessbereich ohne Belastung. Stromwerte beziehen sich auf die angegebene Richtung.");self.canvas.draw_idle()

def tests():
    import unittest
    class Test(unittest.TestCase):
        def sol(self,m,ref="A"):return Solution(m.circuit(),ref)
        def test_sources(self):self.assertEqual(self.sol(Model()).voltage("A","D"),6)
        def test_reverse(self):self.assertEqual(self.sol(Model(p3=True)).voltage("A","D"),2)
        def test_mid_ground(self):self.assertEqual(self.sol(Model(),"B").potential("A"),-2)
        def test_sign(self):self.assertEqual(self.sol(Model()).voltage("D","A"),-6)
        def test_reference(self):
            for mode in range(5):
                m=Model(mode=mode)
                for a in m.circuit().nodes:
                    for b in m.circuit().nodes:self.assertAlmostEqual(self.sol(m,a).voltage(a,b),self.sol(m,b).voltage(a,b))
        def test_series(self):
            s=self.sol(Model(mode=1,u1=5));self.assertAlmostEqual(s.potential("C"),4);self.assertAlmostEqual(s.potential("D"),2);self.assertAlmostEqual(s.currents[1],.01)
        def test_open_series(self):
            s=self.sol(Model(mode=1,s1=False));self.assertAlmostEqual(s.currents[1],0);self.assertAlmostEqual(s.voltage("A","E"),2)
        def test_parallel(self):
            s=self.sol(Model(mode=2,u1=4));self.assertAlmostEqual(s.currents[3],.04);self.assertAlmostEqual(s.currents[4],.02)
        def test_open_branch(self):
            s=self.sol(Model(mode=2,s2=False));self.assertAlmostEqual(s.currents[4],0);self.assertAlmostEqual(s.voltage("H","F"),2)
        def test_divider(self):
            s=self.sol(Model(mode=3,u1=10,ratio=25));self.assertAlmostEqual(s.potential("D"),2.5)
        def test_island(self):
            s=self.sol(Model(mode=4,s1=False));self.assertIsNone(s.potential("C"));self.assertIsNone(s.voltage("A","D"));self.assertAlmostEqual(s.voltage("C","D"),2)
        def test_island_reference(self):
            s=self.sol(Model(mode=4,s1=False),"D");self.assertIsNone(s.potential("A"));self.assertEqual(s.potential("C"),-2)
        def test_kcl(self):
            for mode in range(5):
                for flag in (True,False):
                    c=Model(mode=mode,s1=flag,s2=flag,p1=True).circuit();s=Solution(c,"A")
                    for n in c.nodes:self.assertAlmostEqual(sum(s.currents[i]*((e.a==n)-(e.b==n)) for i,e in enumerate(c.edges)),0)
        def test_render(self):
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            f=Figure(figsize=(9,7));FigureCanvasAgg(f);x,y=f.subplots(2)
            for mode in range(5):
                c=Model(mode=mode,s1=False).circuit();s=Solution(c,"A")
                for show in (True,False):
                    draw_circuit(x,c,s,"A",list(c.nodes)[-1],show);draw_profile(y,s,next(iter(c.paths.values())),show,"A",list(c.nodes)[-1]);f.canvas.draw()
        def test_route_chain(self):
            c=Model().circuit()
            self.assertEqual(route_options(c,"A","D"),[tuple("ABCD")])
            self.assertEqual(route_options(c,"D","A"),[tuple("DCBA")])
            self.assertEqual(route_options(c,"B","B"),[("B",)])
        def test_routes_alternatives(self):
            c=Model(mode=2).circuit();routes=route_options(c,"B","G")
            self.assertGreaterEqual(len(routes),3)
            for route in routes:
                self.assertEqual(len(route_edges(c,route)),len(route)-1)
                self.assertIn(tuple(reversed(route)),route_options(c,"G","B"))
        def test_routes_loops(self):
            c=Model(mode=1).circuit()
            for n in c.nodes:
                routes=route_options(c,n,n);self.assertEqual(len(routes),2)
                self.assertTrue(all(r[0]==r[-1]==n and len(r)==6 for r in routes))
        def test_route_open(self):
            c=Model(mode=4,s1=False).circuit();route=route_options(c,"A","D")[0]
            self.assertTrue(any(e.kind=="open" for e in route_edges(c,route)))
            self.assertIsNone(Solution(c,"A").voltage(route[0],route[-1]))
        def test_route_independence(self):
            for mode in range(5):
                c=Model(mode=mode).circuit();sol=Solution(c,"A")
                for a in c.nodes:
                    for b in c.nodes:
                        for route in route_options(c,a,b):
                            self.assertAlmostEqual(sum(sol.voltage(n,m) for n,m in zip(route,route[1:])),sol.voltage(a,b))
        def test_route_controls(self):
            class Var:
                def __init__(self,value):self.value=value
                def get(self):return self.value
                def set(self,value):self.value=value
            class Combo:
                def configure(self,**kwargs):self.values=kwargs["values"]
            app=App.__new__(App);app.model=lambda:Model(mode=2)
            app.path_start=Var("B");app.path_end=Var("G");app.path=Var("")
            app.a=Var("C");app.b=Var("H");app.pathcombo=Combo();app.schedule=lambda:None
            app.populate_routes();self.assertEqual(len(app.pathcombo.values),3)
            chosen=tuple("BCDFHG");app.path.set(route_label(chosen))
            app.reverse_route();self.assertEqual(app.route_map[app.path.get()],tuple(reversed(chosen)))
            app.multimeter_route();self.assertEqual((app.path_start.get(),app.path_end.get()),("C","H"))
        def test_math_labels(self):
            labels=[r"$U_{\mathrm{AB}} = \varphi_{\mathrm{B}} - \varphi_{\mathrm{A}} =$ 2,00 V",r"Quellenspannung $U_1$",r"Strom durch $R_2$ (C → E)",r"Schalter $S_1$ geschlossen",r"$\varphi_{\mathrm{A}} =$ nicht bestimmt"]
            for label in labels:
                im=Image.open(BytesIO(math_png(label)))
                self.assertEqual(im.mode,"RGBA");self.assertGreater(im.width,10)
                self.assertGreater(im.getchannel("A").getextrema()[1],0)
        def test_input(self):
            self.assertEqual(parse("3,2",0,12,.1),3.2)
            for val in ("nan","13","1,2.3",""):
                with self.assertRaises(ValueError):parse(val,0,12,.1)
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Test)).wasSuccessful():raise SystemExit(1)
if __name__=="__main__":
    if "--test" in sys.argv:tests()
    else:
        root=tk.Tk();App(root);root.mainloop()


