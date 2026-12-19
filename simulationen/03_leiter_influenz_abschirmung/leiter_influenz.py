"""Leiter, Influenz und elektrische Abschirmung – Physik Kursstufe.
Python 3, NumPy, Matplotlib, Tkinter. Start: python leiter_influenz.py
--test: analytische Modelltests. 2D-Querschnitt eines unendlich langen
Kreiszylinderleiters (Elektrostatik); ohmscher Leiter separat idealisiert.
"""
import math
import re
import sys
import tkinter as tk
from tkinter import ttk
from dataclasses import dataclass
from decimal import Decimal, ROUND_HALF_UP
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.ticker import FuncFormatter

EPS0=8.8541878128e-12
R=1.0                         # m, Außenradius
A=.60                         # m, Hohlraumradius
K=1e-9/(2*math.pi*EPS0)        # kV je µC/m Linienladung
L=2.8                         # m, ohmscher Leiter
H=1.15                        # m, Leiterbreite
LIMIT=2.35
MODES=("Influenz / leerer Hohlraum","Hohlraum mit Ladung","Stromdurchflossener Leiter")
BLUE="#1765a3"; ORANGE="#d97727"; GREEN="#14804a"; RED="#c83d42"
PURPLE="#8854a1"
TICK=FuncFormatter(lambda x,_: format_number(x))

def format_number(x,dec=2):
    if not math.isfinite(float(x)):return "—"
    if abs(x)<1e-12:return "0"
    if abs(x)>=1e5 or abs(x)<.001:
        e=math.floor(math.log10(abs(x)))
        return f"{x/10**e:.2f}".replace(".",",")+"·10"+str(e).translate(str.maketrans("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{x:.{dec}f}".rstrip("0").rstrip(".").replace(".",",")

def fixed(x,dec=2):
    if abs(x)<.5*10**(-dec):x=0.
    return f"{x:.{dec}f}".replace(".",",")

def parse(raw,lo,hi,dec=2):
    raw=raw.strip()
    if not re.fullmatch(r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)",raw):
        raise ValueError("Bitte eine Zahl eingeben.")
    v=float(raw.replace(",","."))
    if not math.isfinite(v) or not lo<=v<=hi:
        raise ValueError(f"Zulässig: {fixed(lo,dec)} bis {fixed(hi,dec)}.")
    return float(Decimal(raw.replace(",",".")).quantize(Decimal(1).scaleb(-dec),rounding=ROUND_HALF_UP))

@dataclass
class Electrostatic:
    e0: float=4.0              # kV/m, x-Richtung
    charge: float=0.0          # µC/m, Linienladung
    offset: float=0.0          # m, Lage der Linienladung auf x-Achse
    grounded: bool=False

    @property
    def outer_charge(self):
        # Isolierter Leiter insgesamt neutral; Erdung kann Ladung zuführen.
        return 0. if self.grounded else self.charge

    def region(self,x,y):
        r=math.hypot(x,y)
        if abs(r-A)<1e-8 or abs(r-R)<1e-8:return "Grenzfläche"
        if r<A-1e-10:
            if self.charge and math.hypot(x-self.offset,y)<1e-8:return "Linienladung"
            return "Hohlraum"
        if r<=R+1e-10:return "Leitermaterial"
        return "Außenraum"

    def field(self,x,y):
        x,y=np.broadcast_arrays(np.asarray(x,dtype=float),np.asarray(y,dtype=float))
        r2=x*x+y*y
        ext=r2>R*R
        cav=r2<A*A
        r2s=np.where(ext,r2,1.)
        k=K*self.outer_charge
        ex=np.where(ext,self.e0*(1+R*R*(x*x-y*y)/r2s**2)+k*x/r2s,0.)
        ey=np.where(ext,2*self.e0*R*R*x*y/r2s**2+k*y/r2s,0.)
        if self.charge:
            d=self.offset;rho2=(x-d)**2+y*y
            den=A**4-2*A*A*d*x+d*d*r2
            # Potential einer Linienladung und ihrer Spiegel-Linienladung.
            rho2=np.where(cav & (rho2>0),rho2,1.)
            den=np.where(cav,den,1.)
            kc=K*self.charge
            ex=np.where(cav,kc*((x-d)/rho2-(d*d*x-A*A*d)/den),ex)
            ey=np.where(cav,kc*(y/rho2-d*d*y/den),ey)
            singular=cav & ((x-d)**2+y*y<1e-16)
            ex=np.where(singular,np.nan,ex);ey=np.where(singular,np.nan,ey)
        return ex,ey

    def potential(self,x,y):
        # φ des Leiters = 0 als Referenz, auch beim isolierten Leiter.
        x,y=np.broadcast_arrays(np.asarray(x,dtype=float),np.asarray(y,dtype=float))
        r2=x*x+y*y;ext=r2>R*R;cav=r2<A*A
        r2s=np.where(ext,r2,1.)
        phi=np.where(ext,-self.e0*x*(1-R*R/r2s)-K*self.outer_charge*np.log(np.sqrt(r2s)/R),0.)
        if self.charge:
            d=self.offset;rho2=(x-d)**2+y*y
            den=np.where(cav,A**4-2*A*A*d*x+d*d*r2,1.)
            safe=np.where(cav & (rho2>0),rho2,1.)
            phi=np.where(cav,K*self.charge*.5*np.log(den/(A*A*safe)),phi)
            phi=np.where(cav & (rho2<1e-16),np.nan,phi)
        return phi

    def sigma_outer(self,theta):
        return 2*EPS0*1e9*self.e0*np.cos(theta)+self.outer_charge/(2*math.pi*R)

    def sigma_inner(self,theta):
        d=self.offset
        return -self.charge/(2*math.pi*A)*(A*A-d*d)/(A*A+d*d-2*A*d*np.cos(theta))

@dataclass
class Ohmic:
    voltage:float=4.0          # V; left minus right
    conductivity:float=1.0     # S/m
    @property
    def e(self):return self.voltage/L
    @property
    def j(self):return self.conductivity*self.e
    def inside(self,x,y):return abs(x)<=L/2 and abs(y)<=H/2
    def potential(self,x):return -self.e*x

def color_ring(ax,r,theta,charges,norm):
    pts=np.column_stack([r*np.cos(theta),r*np.sin(theta)])
    coll=LineCollection(np.stack([pts[:-1],pts[1:]],axis=1),cmap="coolwarm",norm=norm,linewidth=5,zorder=6)
    coll.set_array((charges[:-1]+charges[1:])/2)
    ax.add_collection(coll)
    # Plus/minus signs represent local surface charge, not discrete charges.
    for ang in np.arange(0,2*np.pi,np.pi/8):
        idx=int(round(ang/(2*np.pi)*(len(theta)-1)))
        s=float(charges[idx])
        if abs(s)<max(1e-8,.055*norm.vmax):continue
        rr=r+(.095 if r==R else -.09)
        ax.text(rr*np.cos(ang),rr*np.sin(ang),"+" if s>0 else "−",
                color=RED if s>0 else BLUE,ha="center",va="center",fontsize=11,
                fontweight="bold",zorder=7,bbox=dict(facecolor="white",alpha=.72,edgecolor="none",pad=.08))

def vector_grid(ax,m):
    v=np.linspace(-2.15,2.15,19)
    x,y=np.meshgrid(v,v)
    ex,ey=m.field(x,y)
    mag=np.hypot(ex,ey)
    r=np.hypot(x,y)
    sel=(mag>1e-8)&np.isfinite(mag)&((r>R+.09)|(r<A-.10))
    if m.charge:sel&=np.hypot(x-m.offset,y)>.12
    ref=max(1.,2*abs(m.e0))
    scale=.24/np.maximum(ref,mag[sel])
    ax.quiver(x[sel],y[sel],ex[sel]*scale,ey[sel]*scale,angles="xy",scale_units="xy",scale=1,
              color=BLUE,width=.004,headwidth=3.6,headlength=4.6,pivot="mid",zorder=4,alpha=.86)

def phi_contours(ax,m):
    v=np.linspace(-LIMIT,LIMIT,241);x,y=np.meshgrid(v,v)
    r=np.hypot(x,y);phi=m.potential(x,y)
    # No contour across the metal or through the singular source.
    mask=(r>=A)&(r<=R)
    if m.charge:mask|=np.hypot(x-m.offset,y)<.08
    phi=np.ma.array(phi,mask=mask|~np.isfinite(phi))
    if phi.count() and phi.max()-phi.min()>1e-8:
        bound=max(abs(float(phi.min())),abs(float(phi.max())))
        step=nice_step(bound/6)
        levels=np.arange(-math.floor(bound/step),math.floor(bound/step)+1)*step
        levels=levels[np.abs(levels)>1e-10]
        if len(levels):
            ax.contour(x,y,phi,levels=levels,colors="#8295a1",linewidths=.65,linestyles="dotted",zorder=3.5)

def nice_step(raw):
    if raw<=0:return 1.
    p=10**math.floor(math.log10(raw))
    return next(v*p for v in (1,2,2.5,5,10) if v*p>=raw)

def base_axes(ax):
    ax.clear();ax.set_aspect("equal");ax.set_xlim(-LIMIT,LIMIT);ax.set_ylim(-LIMIT,LIMIT)
    ax.set_xlabel(r"$x$ / m");ax.set_ylabel(r"$y$ / m")
    ax.xaxis.set_major_formatter(TICK);ax.yaxis.set_major_formatter(TICK)
    ax.set_xticks(np.arange(-2,3));ax.set_yticks(np.arange(-2,3));ax.grid(alpha=.19,zorder=0)

def draw_electro(ax,profile,m,probe,show_vectors=True,show_charge=True,show_phi=False):
    from matplotlib.patches import Circle
    base_axes(ax)
    ax.set_title("Elektrostatisches Gleichgewicht",loc="left",fontweight="bold")
    ax.text(-2.23,-2.20,"geerdet" if m.grounded else "isoliert (neutral)",fontsize=10,color="#506579",zorder=8,bbox=dict(facecolor="white",edgecolor="#d4dfe8",pad=2))
    ax.add_patch(Circle((0,0),R,facecolor="#dce4e9",edgecolor="#637884",lw=1.2,zorder=3))
    ax.add_patch(Circle((0,0),A,facecolor="white",edgecolor="#637884",lw=1.2,zorder=3))
    if show_phi: # contour inside hollow must be above the white patch
        phi_contours(ax,m)
    if show_vectors:vector_grid(ax,m)
    theta=np.linspace(0,2*np.pi,361)
    so=m.sigma_outer(theta);si=m.sigma_inner(theta)
    limit=max(.001,float(np.max(np.abs(so))),float(np.max(np.abs(si))))
    if show_charge:
        norm=Normalize(-limit,limit)
        color_ring(ax,R,theta,so,norm);color_ring(ax,A,theta,si,norm)
    if m.charge:
        ax.add_patch(Circle((m.offset,0),.067,facecolor=RED if m.charge>0 else BLUE,edgecolor="white",lw=1,zorder=8))
        ax.text(m.offset,0,"+" if m.charge>0 else "−",color="white",weight="bold",ha="center",va="center",zorder=9)
    else:
        ax.text(0,-.08,"Hohlraum\n"+r"$E=0$",color="#506579",ha="center",va="center",fontsize=11,zorder=4)
    ax.text(0,.8,r"$E=0$",ha="center",va="center",color="#405968",fontsize=11,zorder=5)
    if abs(m.e0)>1e-10:
        sign=np.sign(m.e0)
        ax.annotate("",xy=(.58*sign,2.06),xytext=(-.58*sign,2.06),arrowprops=dict(arrowstyle="->",color=GREEN,lw=2),zorder=7)
        ax.text(0,2.12,r"$\vec{E}_0$",color=GREEN,ha="center",va="bottom",fontsize=12,zorder=7)
    else: ax.text(0,2.10,r"$E_0=0$",color=GREEN,ha="center",zorder=7)
    x,y=probe
    ax.plot(x,y,marker="o",mec=PURPLE,mfc="none",mew=2,ms=9,zorder=11)
    ex,ey=m.field(x,y)
    if m.region(x,y)!="Grenzfläche" and np.isfinite(ex) and float(np.hypot(ex,ey))>1e-8:
        length=.43/max(1e-9,float(np.hypot(ex,ey)))
        ax.annotate("",xy=(x+float(ex)*length,y+float(ey)*length),xytext=(x,y),
                    arrowprops=dict(arrowstyle="->",color=PURPLE,lw=2),zorder=10)
    profile.clear();profile.set_title("Oberflächenladungsdichte",loc="left",fontweight="bold",fontsize=11)
    degrees=np.degrees(theta)
    profile.axhline(0,color="#98a7af",lw=.8)
    profile.plot(degrees,so,color=RED,label="Außenfläche")
    profile.plot(degrees,si,color=BLUE,ls="--",label="Innenfläche")
    profile.set_xlim(0,360);profile.set_ylim(-limit*1.22,limit*1.22)
    profile.set_xticks([0,90,180,270,360]);profile.set_xlabel(r"$\theta$ / ° (0° rechts)")
    profile.set_ylabel(r"$\sigma$ / µC m$^{-2}$")
    profile.yaxis.set_major_formatter(TICK);profile.grid(alpha=.22);profile.legend(loc="upper right",bbox_to_anchor=(1,1.23),fontsize=8,ncol=2,frameon=False)

def draw_ohmic(ax,profile,m,probe,show_vectors=True):
    from matplotlib.patches import Rectangle
    base_axes(ax);ax.set_title("Homogener ohmscher Leiter",loc="left",fontweight="bold")
    ax.add_patch(Rectangle((-L/2,-H/2),L,H,facecolor="#e4eef4",edgecolor="#637884",lw=1.5,zorder=3))
    for sign in (-1,1):
        col=RED if (sign==-1 and m.voltage>0) or (sign==1 and m.voltage<0) else BLUE if m.voltage else "#8495a2"
        ax.plot([sign*L/2]*2,[-H/2,H/2],lw=6,color=col,zorder=5)
        ax.text(sign*L/2, H/2+.18,("+" if col==RED else "−" if col==BLUE else "0"),color=col,ha="center",weight="bold",fontsize=15)
        ax.text(sign*L/2,-H/2-.20,format_number(m.potential(sign*L/2))+" V",ha="center",color=col)
    if show_vectors:
        xx,yy=np.meshgrid(np.linspace(-1.12,1.12,9),[-.36,0,.36])
        if abs(m.e)>1e-10:
            ax.quiver(xx,yy,np.full_like(xx,.25*m.voltage/10),np.zeros_like(yy),angles="xy",scale_units="xy",scale=1,color=BLUE,width=.004,minlength=0,zorder=5)
    ax.text(0,1.28,r"$\vec{J}=\kappa\,\vec{E}$",ha="center",fontsize=15,color=BLUE)
    ax.text(0,-1.30,"Außenfeld und Oberflächenladung\nwerden hier nicht modelliert.",ha="center",color="#506579",fontsize=10)
    x,y=probe;ax.plot(x,y,marker="o",mec=PURPLE,mfc="none",mew=2,ms=9,zorder=11)
    if m.inside(x,y) and m.e:
        ax.annotate("",xy=(x+.4*np.sign(m.e),y),xytext=(x,y),arrowprops=dict(arrowstyle="->",color=PURPLE,lw=2),zorder=10)
    profile.clear();profile.set_title("Potenzial im Leiter",loc="left",fontweight="bold",fontsize=11)
    profile.plot([-L/2,L/2],[m.potential(-L/2),m.potential(L/2)],color=GREEN,lw=2)
    if m.inside(x,y):profile.plot(x,m.potential(x),"o",color=PURPLE)
    profile.set_xlim(-L/2,L/2);profile.set_xlabel(r"$x$ / m");profile.set_ylabel(r"$\varphi$ / V")
    profile.axhline(0,color="#98a7af",lw=.8);profile.grid(alpha=.22)
    profile.xaxis.set_major_formatter(TICK);profile.yaxis.set_major_formatter(TICK)

class App:
    def __init__(self,root):
        self.root=root;root.title("Leiter, Influenz und elektrische Abschirmung – Physik Kursstufe")
        root.geometry("1320x860");root.minsize(1000,700)
        self.mode=tk.StringVar(value=MODES[0]);self.ground=tk.BooleanVar(value=False)
        self.e0=tk.DoubleVar(value=4.);self.charge=tk.DoubleVar(value=.2);self.offset=tk.DoubleVar(value=0.)
        self.voltage=tk.DoubleVar(value=4.);self.cond=tk.DoubleVar(value=1.)
        self.vec=tk.BooleanVar(value=True);self.charges=tk.BooleanVar(value=True);self.phi=tk.BooleanVar(value=False)
        self.px=tk.DoubleVar(value=.82);self.py=tk.DoubleVar(value=0.)
        self.status=tk.StringVar(value="");self.result=tk.StringVar();self.note=tk.StringVar()
        self.pending=None;self.drag=False
        self.build();self.change_mode()

    def slider(self,parent,label,var,lo,hi,unit):
        f=ttk.Frame(parent);f.pack(fill="x",pady=3)
        row=ttk.Frame(f);row.pack(fill="x")
        ttk.Label(row,text=label).pack(side="left")
        sv=tk.StringVar(value=fixed(var.get()))
        ttk.Label(row,text=unit).pack(side="right",padx=(4,0))
        entry=ttk.Entry(row,width=7,justify="right",textvariable=sv);entry.pack(side="right")
        def sync(*_):sv.set(fixed(var.get()))
        var.trace_add("write",sync)
        def apply(value):
            v=round(max(lo,min(hi,value)),2)
            if abs(var.get()-v)>1e-10:var.set(v)
            sync();self.schedule()
        def commit(event=None):
            try:value=parse(sv.get(),lo,hi)
            except ValueError as exc:
                self.status.set(label+": "+str(exc));sync()
                if event is not None and event.keysym=="Return":entry.selection_range(0,"end");return "break"
                return
            self.status.set("");apply(value)
            if event is not None and event.keysym=="Return":entry.selection_range(0,"end");return "break"
        def escape(_):sync();self.status.set("");return "break"
        def change(value):self.status.set("");apply(float(value))
        entry.bind("<Return>",commit);entry.bind("<FocusOut>",commit);entry.bind("<Escape>",escape)
        ttk.Scale(f,variable=var,from_=lo,to=hi,command=change).pack(fill="x")
        return f

    def build(self):
        main=ttk.Frame(self.root,padding=10);main.pack(fill="both",expand=True)
        sidebar=ttk.Frame(main);sidebar.pack(side="left",fill="y",padx=(0,12))
        scroll=tk.Canvas(sidebar,width=330,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
        scroll.pack(side="left",fill="y",expand=True);bar=ttk.Scrollbar(sidebar,orient="vertical",command=scroll.yview);bar.pack(side="right",fill="y");scroll.configure(yscrollcommand=bar.set)
        controls=ttk.Frame(scroll);win=scroll.create_window((0,0),window=controls,anchor="nw")
        controls.bind("<Configure>",lambda e:scroll.configure(scrollregion=scroll.bbox("all")));scroll.bind("<Configure>",lambda e:scroll.itemconfigure(win,width=e.width))
        scroll.bind("<MouseWheel>",lambda e:scroll.yview_scroll(-1 if e.delta>0 else 1,"units"))
        ttk.Label(controls,text="Leiter und Influenz",font=("TkDefaultFont",14,"bold")).pack(anchor="w",pady=(0,6))
        box=ttk.LabelFrame(controls,text="Modell",padding=7);box.pack(fill="x",pady=3)
        combo=ttk.Combobox(box,values=MODES,textvariable=self.mode,state="readonly");combo.pack(fill="x");combo.bind("<<ComboboxSelected>>",lambda e:self.change_mode())
        self.electro=ttk.LabelFrame(controls,text="Elektrostatischer Leiter",padding=7);self.electro.pack(fill="x",pady=3)
        ttk.Checkbutton(self.electro,text="Leiter geerdet",variable=self.ground,command=self.schedule).pack(anchor="w")
        self.slider(self.electro,"𝑬₀ (äußeres Feld)",self.e0,-10,10,"kV/m")
        self.cavity=ttk.Frame(self.electro);self.cavity.pack(fill="x")
        self.slider(self.cavity,"Linienladung λ",self.charge,-.5,.5,"µC/m")
        self.slider(self.cavity,"Ladungsposition 𝑥",self.offset,-.4,.4,"m")
        ttk.Label(self.electro,text="Außenradius 1,00 m · Hohlraumradius 0,60 m",wraplength=300).pack(anchor="w")
        self.ohmic=ttk.LabelFrame(controls,text="Ohmscher Leiter",padding=7);self.ohmic.pack(fill="x",pady=3)
        self.slider(self.ohmic,"Spannung 𝑼",self.voltage,-10,10,"V");self.slider(self.ohmic,"Leitfähigkeit κ",self.cond,.1,5.,"S/m")
        ttk.Label(self.ohmic,text="Länge 2,80 m",wraplength=290).pack(anchor="w")
        self.display=ttk.LabelFrame(controls,text="Darstellung",padding=7);self.display.pack(fill="x",pady=3)
        ttk.Checkbutton(self.display,text="Feldvektoren",variable=self.vec,command=self.schedule).pack(anchor="w")
        self.charge_cb=ttk.Checkbutton(self.display,text="Oberflächenladungsverteilung",variable=self.charges,command=self.schedule);self.charge_cb.pack(anchor="w")
        self.phi_cb=ttk.Checkbutton(self.display,text="Äquipotenziallinien (gestrichelt)",variable=self.phi,command=self.schedule);self.phi_cb.pack(anchor="w")
        ttk.Button(self.display,text="Ausgangszustand",command=self.reset).pack(fill="x",pady=(4,0))
        probe=ttk.LabelFrame(controls,text="Messsonde (violett)",padding=7);probe.pack(fill="x",pady=3)
        self.slider(probe,"Position 𝑥",self.px,-2.25,2.25,"m");self.slider(probe,"Position 𝑦",self.py,-2.25,2.25,"m")
        ttk.Label(probe,text="Sonde im Feldbild anklicken oder ziehen.").pack(anchor="w")
        ttk.Label(controls,textvariable=self.status,foreground="#a14d16",wraplength=305).pack(fill="x")
        out=ttk.LabelFrame(controls,text="Auswertung",padding=7);out.pack(fill="x",pady=3)
        ttk.Label(out,textvariable=self.result,justify="left",wraplength=300).pack(anchor="w")
        ttk.Label(controls,textvariable=self.note,justify="left",wraplength=305).pack(fill="x",pady=4)
        plot=ttk.Frame(main);plot.pack(side="right",fill="both",expand=True)
        self.fig=Figure(figsize=(8,8),dpi=100)
        self.ax,self.profile=self.fig.subplots(2,1,gridspec_kw={"height_ratios":[3.8,1.25]})
        self.fig.subplots_adjust(left=.14,right=.94,bottom=.10,top=.95,hspace=.36)
        self.canvas=FigureCanvasTkAgg(self.fig,master=plot);self.canvas.get_tk_widget().pack(fill="both",expand=True)
        self.canvas.mpl_connect("button_press_event",self.press);self.canvas.mpl_connect("motion_notify_event",self.move);self.canvas.mpl_connect("button_release_event",self.release)
    def change_mode(self):
        for f in (self.electro,self.ohmic):f.pack_forget()
        for f in (self.charge_cb,self.phi_cb):f.pack_forget()
        if self.mode.get()==MODES[2]:
            self.ohmic.pack(fill="x",pady=3,before=self.display)
        else:
            self.electro.pack(fill="x",pady=3,before=self.display)
            # If it was hidden, insert above the fixed radius label.
            self.cavity.pack_forget()
            if self.mode.get()==MODES[1]:self.cavity.pack(fill="x",before=self.electro.winfo_children()[-1])
            button=self.display.winfo_children()[-1]
            self.charge_cb.pack(anchor="w",before=button);self.phi_cb.pack(anchor="w",before=button)
        self.schedule()
    def reset(self):
        for v,x in [(self.e0,4),(self.charge,.2),(self.offset,0),(self.voltage,4),(self.cond,1),(self.px,.82),(self.py,0)]:v.set(x)
        self.ground.set(False);self.vec.set(True);self.charges.set(True);self.phi.set(False);self.status.set("");self.schedule()
    def schedule(self):
        if self.pending is not None:self.root.after_cancel(self.pending)
        self.pending=self.root.after(25,self.redraw)
    def redraw(self):
        self.pending=None;mode=self.mode.get();x=self.px.get();y=self.py.get()
        if mode==MODES[2]:
            m=Ohmic(self.voltage.get(),self.cond.get());draw_ohmic(self.ax,self.profile,m,(x,y),self.vec.get())
            unit="Leitermaterial" if m.inside(x,y) else "Außenraum (nicht modelliert)"
            details=f"𝑬ₓ = {format_number(m.e)} V/m\n𝜑 = {format_number(m.potential(x))} V\n𝑱ₓ = {format_number(m.j)} A/m²" if m.inside(x,y) else "𝑬, 𝜑 und 𝑱 außerhalb nicht berechnet."
            self.result.set(unit+"\n"+details+"\n\n𝑬ₓ = 𝑼 / 𝑳")
            self.note.set("Ein ohmscher Leiter mit endlicher Leitfähigkeit benötigt bei einem Stromfluss ein elektrisches Feld im Inneren. Modell: homogenes Material, idealisierte Kontakte.")
        else:
            m=Electrostatic(self.e0.get(),self.charge.get() if mode==MODES[1] else 0.,self.offset.get(),self.ground.get())
            draw_electro(self.ax,self.profile,m,(x,y),self.vec.get(),self.charges.get(),self.phi.get())
            ex,ey=m.field(x,y);mag=float(np.hypot(ex,ey));phi=float(m.potential(x,y));region=m.region(x,y)
            if region=="Linienladung":details="𝑬 und 𝜑 am Ort der idealen Ladung nicht definiert."
            elif region=="Grenzfläche":details="𝑬 hat zwei einseitige Grenzwerte; 𝜑 = 0 kV."
            else:details=f"𝑬ₓ = {format_number(float(ex))} kV/m\n𝑬ᵧ = {format_number(float(ey))} kV/m\n|𝑬| = {format_number(mag)} kV/m\n𝜑 = {format_number(phi)} kV"
            self.result.set(region+"\n"+details+"\n\nLadungen pro Leiterlänge:\n"
                            +f"λ innen = {format_number(-m.charge)} µC/m\nλ außen = {format_number(m.outer_charge)} µC/m\nλ Leiter = {format_number(m.outer_charge-m.charge)} µC/m")
            extra=(" Ohne Innenladung ist das Feldbild im gewählten homogenen Außenfeld für beide Erdungszustände gleich." if mode==MODES[0] else " Bei Erdung kann Ladung über die Erde zu- oder abfließen; ohne Erdung bleibt der Leiter insgesamt neutral.")
            self.note.set("2D-Modell eines langen Hohlzylinders; Leiterpotenzial als Nullpunkt. Blau: negative, rot: positive Oberflächenladung. Pfeillängen sind begrenzt."+extra)
        self.canvas.draw_idle()
    def place(self,event):
        if event.inaxes!=self.ax or event.xdata is None:return
        self.px.set(round(float(np.clip(event.xdata,-2.25,2.25)),2));self.py.set(round(float(np.clip(event.ydata,-2.25,2.25)),2));self.schedule()
    def press(self,event):
        if event.button==1 and event.inaxes==self.ax:self.drag=True;self.place(event)
    def move(self,event):
        if self.drag:self.place(event)
    def release(self,event):self.drag=False

def tests():
    import unittest
    class Model(unittest.TestCase):
        def test_empty_cavity(self):
            m=Electrostatic(e0=8)
            for x,y in [(0,0),(.3,.2),(.8,0),(0,.9)]:
                self.assertAlmostEqual(float(np.hypot(*m.field(x,y))),0)
                self.assertAlmostEqual(float(m.potential(x,y)),0)
        def test_surface_tangent(self):
            for m in (Electrostatic(e0=4),Electrostatic(e0=-3,charge=.3,offset=.2)):
                for th in np.linspace(0,2*np.pi,17):
                    ex,ey=m.field((R+1e-7)*np.cos(th),(R+1e-7)*np.sin(th))
                    self.assertAlmostEqual(float(-ex*np.sin(th)+ey*np.cos(th)),0,places=5)
        def test_far_field(self):
            m=Electrostatic(e0=4)
            self.assertAlmostEqual(float(m.field(1000,0)[0]),4,places=4)
        def test_outer_surface(self):
            m=Electrostatic(e0=4,charge=.2)
            for th in np.linspace(0,2*np.pi,17):
                ex,ey=m.field((R+1e-8)*np.cos(th),(R+1e-8)*np.sin(th))
                self.assertAlmostEqual(float((ex*np.cos(th)+ey*np.sin(th))*EPS0*1e9),float(m.sigma_outer(th)),places=7)
        def test_inner_surface(self):
            for d in (-.35,0,.35):
                m=Electrostatic(charge=.3,offset=d)
                for th in np.linspace(0,2*np.pi,17):
                    x,y=(A-1e-8)*np.cos(th),(A-1e-8)*np.sin(th)
                    ex,ey=m.field(x,y)
                    self.assertAlmostEqual(float(-(ex*np.cos(th)+ey*np.sin(th))*EPS0*1e9),float(m.sigma_inner(th)),places=6)
                    self.assertAlmostEqual(float(m.potential(x,y)),0,places=5)
        def test_charge_balance(self):
            theta=np.linspace(0,2*np.pi,4001)
            for grounded in (True,False):
                m=Electrostatic(charge=.3,offset=.4,grounded=grounded)
                self.assertAlmostEqual(float(np.trapezoid(m.sigma_inner(theta),theta)*A),-.3)
                self.assertAlmostEqual(float(np.trapezoid(m.sigma_outer(theta),theta)*R),0 if grounded else .3)
        def test_grounding(self):
            m=Electrostatic(charge=.3,offset=.2,grounded=True)
            n=Electrostatic()
            self.assertTrue(np.allclose(m.field(1.7,.3),n.field(1.7,.3)))
            self.assertAlmostEqual(m.outer_charge,0)
        def test_gradient(self):
            h=1e-5
            for m in (Electrostatic(),Electrostatic(charge=.25,offset=.3)):
                for x,y in [(1.4,.3),(.2,.3),(0,.4),(.85,.1)]:
                    ex,ey=m.field(x,y)
                    self.assertAlmostEqual(float(ex),float(-(m.potential(x+h,y)-m.potential(x-h,y))/(2*h)),places=6)
                    self.assertAlmostEqual(float(ey),float(-(m.potential(x,y+h)-m.potential(x,y-h))/(2*h)),places=6)
        def test_sign(self):
            m=Electrostatic(e0=4,charge=-.2)
            self.assertGreater(m.sigma_inner(0),0)
            self.assertGreater(Electrostatic(e0=4).sigma_outer(0),0)
        def test_ohmic(self):
            m=Ohmic(-4,2)
            self.assertAlmostEqual(m.potential(-L/2)-m.potential(L/2),-4)
            self.assertAlmostEqual(m.j,2*m.e)
            self.assertTrue(m.inside(.2,.3));self.assertFalse(m.inside(2,0))
        def test_input(self):
            self.assertEqual(parse("2,35",-5,5),2.35)
            self.assertEqual(parse("-2.345",-5,5),-2.35)
            for val in ("nan","inf","6","1,2.3",""): 
                with self.assertRaises(ValueError):parse(val,-5,5)
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Model)).wasSuccessful():raise SystemExit(1)

if __name__=="__main__":
    if "--test" in sys.argv:tests()
    else:
        root=tk.Tk();App(root);root.mainloop()
