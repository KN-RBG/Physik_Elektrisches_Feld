"""Elektrische Feldstärke und Kraftmessung – Physik Kursstufe.
Python 3, NumPy, Matplotlib, Tkinter. --test führt Modelltests aus.
Ein ideales Fadenpendel mit geladener Kugel (Punktladungsnäherung).
Randfeld: zwei gleichmäßig geladene, unendlich tiefe endliche Streifen;
die Feldstärke in ihrer Mitte wird vorgegeben, keine Spannungsberechnung.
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
from matplotlib.patches import Circle, Arc, FancyArrowPatch
from matplotlib.ticker import FuncFormatter

G=9.81
HALFGAP=16.0  # cm
HALFHEIGHT=14.0  # cm
BLUE="#1765a3"; RED="#c83d42"; GREEN="#14804a"; ORANGE="#d97727"; PURPLE="#8854a1"
TICK=FuncFormatter(lambda x,_:tick(x))

def fixed(x,dec=2):
    if abs(x)<.5*10**(-dec):x=0.
    return f"{x:.{dec}f}".replace(".",",")

def tick(x):
    if not math.isfinite(float(x)):return "—"
    if abs(x)<1e-10:return "0"
    if abs(x)>=1e5 or abs(x)<.001:
        e=math.floor(math.log10(abs(x)))
        return fixed(x/10**e)+"·10"+str(e).translate(str.maketrans("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{x:.4g}".replace(".",",")

def parse(raw,lo,hi,dec=2):
    raw=raw.strip()
    if not re.fullmatch(r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)",raw):
        raise ValueError("Bitte eine Zahl eingeben.")
    v=float(raw.replace(",","."))
    if not math.isfinite(v) or not lo<=v<=hi:
        raise ValueError(f"Zulässig: {fixed(lo,dec)} bis {fixed(hi,dec)}.")
    return float(Decimal(raw.replace(",",".")).quantize(Decimal(1).scaleb(-dec),rounding=ROUND_HALF_UP))

@dataclass
class Model:
    e0: float=30.    # kV/m, sign = direction along +x
    q: float=10.     # nC
    mass: float=100. # mg
    length: float=10. # cm
    shift: float=0.  # cm
    fringe: bool=False

    @property
    def center(self):return -9.+self.shift
    @property
    def weight(self):return self.mass*G  # µN

    def field(self,x,y):
        x,y=np.broadcast_arrays(np.asarray(x,dtype=float),np.asarray(y,dtype=float))
        if not self.fringe:return np.full_like(x,self.e0),np.zeros_like(x)
        # Uniformly charged strips, per unit depth. Integrals in consistent cm.
        # E0 is the actual field at the center between the strips.
        ex=np.zeros_like(x);ey=np.zeros_like(y)
        lo=self.center-HALFHEIGHT;hi=self.center+HALFHEIGHT
        for xp,sign in [(-HALFGAP,1),(HALFGAP,-1)]:
            dx=x-xp;ad=np.maximum(np.abs(dx),1e-10);a=lo-y;b=hi-y
            ex+=sign*np.sign(dx)*(np.arctan2(b,ad)-np.arctan2(a,ad))
            ey+=sign*.5*np.log(np.maximum(dx*dx+a*a,1e-18)/np.maximum(dx*dx+b*b,1e-18))
        coeff=self.e0/(4*math.atan(HALFHEIGHT/HALFGAP))
        return coeff*ex,coeff*ey

    def position(self,theta):return self.length*np.sin(theta),-self.length*np.cos(theta)
    def torque_term(self,theta,q):
        # Tangential force (µN), proportional to torque about pivot.
        x,y=self.position(theta);ex,ey=self.field(x,y)
        return q*(ex*np.cos(theta)+ey*np.sin(theta))-self.weight*np.sin(theta)

    def equilibrium(self,q=None):
        """Stable equilibrium on the lower semicircle; vectorized over q.
        The slider bounds keep the vertical net force downward at both
        horizontal limits. Bisection finds the sign-changing equilibrium.
        """
        q=np.asarray(self.q if q is None else q,dtype=float)
        if not self.fringe:return np.arctan2(q*self.e0,self.weight)
        lo=np.full_like(q,-np.pi/2);hi=np.full_like(q,np.pi/2)
        for _ in range(52):
            mid=(lo+hi)/2
            f=self.torque_term(mid,q)
            lo=np.where(f>0,mid,lo);hi=np.where(f>0,hi,mid)
        return (lo+hi)/2

    def results(self,q=None):
        q=np.asarray(self.q if q is None else q,dtype=float)
        theta=self.equilibrium(q)
        x,y=self.position(theta)
        ex,ey=self.field(x,y)
        fx=q*ex;fy=q*ey
        # The tension has the opposite direction to the resultant.
        return theta,x,y,ex,ey,fx,fy,np.hypot(fx,self.weight-fy)

def arrow(ax,start,end,color,label=None,lw=2,offset=(0,0),dash=False,zorder=8):
    a=np.asarray(start);b=np.asarray(end)
    if np.linalg.norm(a-b)<1e-9:return
    patch=FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=12,color=color,
                          lw=lw,linestyle="--" if dash else "-",shrinkA=0,shrinkB=0,zorder=zorder)
    ax.add_patch(patch)
    if label:
        c=b+offset
        ax.text(*c,label,color=color,fontsize=11,ha="center",va="center",zorder=zorder+1,
                bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=.2))

def draw_scene(ax,m,show_field=True,show_forces=True):
    ax.clear();ax.set_aspect("equal",adjustable="box")
    center=m.center if m.fringe else -9.
    lo=center-HALFHEIGHT;hi=center+HALFHEIGHT
    ymin=min(-m.length-4,lo-3);ymax=max(4,hi+3)
    ax.set_xlim(-22,22);ax.set_ylim(ymin,ymax)
    ax.set_xlabel(r"$x$ / cm");ax.set_ylabel(r"$y$ / cm");ax.xaxis.set_major_formatter(TICK);ax.yaxis.set_major_formatter(TICK)
    ax.grid(alpha=.22);ax.set_title("Geladene Pendelkugel",loc="left",fontweight="bold",fontsize=12)
    if show_field and abs(m.e0)>1e-9:
        xx,yy=np.meshgrid(np.linspace(-21,21,17),np.linspace(ymin+1,ymax-1,max(9,int((ymax-ymin)/2.6))))
        if m.fringe:
            sel=(np.abs(np.abs(xx)-HALFGAP)>.9)
        else:
            sel=np.abs(xx)<HALFGAP-.6
        ex,ey=m.field(xx[sel],yy[sel]);mag=np.hypot(ex,ey)
        s=1.6/np.maximum(np.maximum(abs(m.e0),1e-8),mag)
        ax.quiver(xx[sel],yy[sel],ex*s,ey*s,angles="xy",scale_units="xy",scale=1,
                  pivot="mid",color=BLUE,alpha=.52,width=.004,headwidth=3.5,headlength=4,zorder=2)
    for xp,sign in [(-HALFGAP,1),(HALFGAP,-1)]:
        pol=sign*np.sign(m.e0);col=RED if pol>0 else BLUE if pol<0 else "#8495a2"
        ax.plot([xp,xp],[lo,hi],color=col,lw=6,solid_capstyle="butt",zorder=4)
        for y in np.linspace(lo+1,hi-1,8):
            ax.text(xp+(-1.3 if xp<0 else 1.3),y,"+" if pol>0 else "−" if pol<0 else "0",
                    color=col,ha="center",va="center",fontsize=11,zorder=5)
    theta,x,y,ex,ey,fx,fy,tension=map(float,m.results())
    ax.plot([0,0],[0,-m.length],color="#798b97",ls="--",lw=1.1,zorder=4)
    ax.plot([0,x],[0,y],color="#344550",lw=1.7,zorder=6)
    ax.plot([-2.2,2.2],[0,0],lw=3,color="#344550",zorder=7)
    ax.plot(0,0,"o",color="#344550",ms=5,zorder=7)
    if abs(theta)>1e-3:
        deg=math.degrees(theta);a=min(-90,-90+deg);b=max(-90,-90+deg);r=min(3.,m.length*.35)
        ax.add_patch(Arc((0,0),2*r,2*r,theta1=a,theta2=b,color=ORANGE,lw=1.5,zorder=7))
        ax.text((r+1)*math.sin(theta/2),-(r+1)*math.cos(theta/2),r"$\alpha$",color=ORANGE,fontsize=12,zorder=8)
    col=RED if m.q>0 else BLUE if m.q<0 else "#8a9ba6"
    ax.add_patch(Circle((x,y),.53,facecolor=col,edgecolor="white",lw=1.2,zorder=10))
    ax.text(x,y,"+" if m.q>0 else "−" if m.q<0 else "0",color="white",ha="center",va="center",weight="bold",zorder=11)
    if show_forces:
        scale=3.2/max(m.weight,tension,math.hypot(fx,fy),1.)
        arrow(ax,(x,y),(x+fx*scale,y+fy*scale),ORANGE,lw=1.7)
        arrow(ax,(x,y),(x,y-m.weight*scale),GREEN,lw=1.7)
        arrow(ax,(x,y),(x-fx*scale,y+(m.weight-fy)*scale),PURPLE,lw=1.7)
    if abs(x)>.15:
        sy=min(y,-m.length)-1.5
        ax.plot([0,0],[-m.length,sy],ls=":",color="#8495a2");ax.plot([x,x],[y,sy],ls=":",color="#8495a2")
        ax.annotate("",xy=(x,sy),xytext=(0,sy),arrowprops=dict(arrowstyle="<->",color=BLUE,lw=1.4))
        ax.text(x/2,sy-.8,r"$s$",color=BLUE,ha="center",va="top",fontsize=11)
    ax.text(.02,.98,"Randfeld (Streifenmodell)" if m.fringe else "Homogenes Feld (Idealmodell)",
            transform=ax.transAxes,ha="left",va="top",fontsize=9,color="#506579",
            bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=2),zorder=12)

def draw_forces(ax,m,show_para=True):
    ax.clear();ax.set_aspect("equal",adjustable="box")
    theta,x,y,ex,ey,fx,fy,tension=map(float,m.results())
    w=m.weight;f=np.array([fx,fy]);fg=np.array([0.,-w]);res=f+fg;ft=-res
    scale=max(w,np.linalg.norm(f),tension,1.);margin=.23*scale
    points=np.array([[0,0],f,fg,res,ft])
    ax.set_xlim(min(points[:,0].min()-margin,-.75*scale),max(points[:,0].max()+margin,.75*scale))
    ax.set_ylim(points[:,1].min()-margin,points[:,1].max()+margin)
    ax.set_title("Kräftegleichgewicht",loc="left",fontweight="bold",fontsize=12)
    ax.set_xlabel(r"$F_x$ / µN");ax.set_ylabel(r"$F_y$ / µN")
    ax.xaxis.set_major_formatter(TICK);ax.yaxis.set_major_formatter(TICK)
    ax.grid(alpha=.22);ax.axhline(0,color="#9ba9b0",lw=.8);ax.axvline(0,color="#9ba9b0",lw=.8)
    if show_para and np.linalg.norm(f)>1e-9:
        ax.plot([f[0],res[0]],[f[1],res[1]],ls="--",color=GREEN,lw=1.1)
        ax.plot([fg[0],res[0]],[fg[1],res[1]],ls="--",color=ORANGE,lw=1.1)
        arrow(ax,(0,0),res,"#76858e",r"$\vec{F}_\mathrm{res}$",offset=(.08*scale*np.sign(fx),-.09*scale),dash=True,lw=1.3,zorder=4)
    arrow(ax,(0,0),fg,GREEN,r"$\vec{F}_\mathrm{G}$",offset=(-.08*scale,-.10*scale))
    if np.linalg.norm(f)>1e-9:
        arrow(ax,(0,0),f,ORANGE,r"$\vec{F}_\mathrm{el}$",offset=(.10*scale*np.sign(fx),.08*scale))
    arrow(ax,(0,0),ft,PURPLE,r"$\vec{F}_\mathrm{S}$",offset=(.08*scale*np.sign(ft[0]),.10*scale))
    ax.plot(0,0,"o",ms=3,color="#344550",zorder=10)
    ax.text(.02,.97,r"$\vec{F}_\mathrm{G}+\vec{F}_\mathrm{el}+\vec{F}_\mathrm{S}=0$",
            transform=ax.transAxes,ha="left",va="top",fontsize=11,
            bbox=dict(facecolor="white",edgecolor="none",alpha=.9,pad=2),zorder=15)

def draw_curves(axf,axs,m,show_approx=True):
    qs=np.linspace(-20,20,161);theta,x,y,ex,ey,fx,fy,t=m.results(qs)
    ref=qs*m.e0
    for ax in [axf,axs]:
        ax.clear();ax.set_xlim(-20,20);ax.grid(alpha=.22);ax.axhline(0,color="#98a7af",lw=.8);ax.axvline(0,color="#98a7af",lw=.8)
        ax.set_xlabel(r"$q$ / nC");ax.xaxis.set_major_formatter(TICK);ax.yaxis.set_major_formatter(TICK)
    axf.set_title("Elektrische Kraft",loc="left",fontweight="bold",fontsize=11)
    axf.plot(qs,fx,color=ORANGE,lw=2,label=r"$F_{\mathrm{el},x}$")
    if m.fringe:axf.plot(qs,ref,color="#7d8c96",ls="--",lw=1.4,label=r"$qE_0$ (homogen)")
    _,s,_,_,_,f,_,_=map(float,m.results());axf.plot(m.q,f,"o",color=ORANGE,ms=6)
    axf.set_ylabel("Kraft / µN");axf.legend(fontsize=8,loc="upper left")
    axs.set_title("Horizontale Auslenkung",loc="left",fontweight="bold",fontsize=11)
    axs.plot(qs,x,color=BLUE,lw=2,label=r"$s$ (exakt)")
    if show_approx:
        axs.plot(qs,m.length*ref/m.weight,color=GREEN,ls="--",lw=1.4,
                 label="Kleinwinkel (homogen)" if m.fringe else "Kleinwinkelnäherung")
    axs.plot(m.q,s,"o",color=BLUE,ms=6);axs.set_ylabel(r"$s$ / cm");axs.legend(fontsize=8,loc="upper left")

class App:
    def __init__(self,root):
        self.root=root;root.title("Elektrische Feldstärke und Kraftmessung – Physik Kursstufe")
        root.geometry("1370x880");root.minsize(1000,700)
        self.e0=tk.DoubleVar(value=30);self.q=tk.DoubleVar(value=10);self.mass=tk.DoubleVar(value=100);self.length=tk.DoubleVar(value=10);self.shift=tk.DoubleVar(value=0)
        self.fringe=tk.BooleanVar(value=False);self.show_field=tk.BooleanVar(value=True);self.show_force=tk.BooleanVar(value=True)
        self.show_para=tk.BooleanVar(value=True);self.show_approx=tk.BooleanVar(value=True)
        self.status=tk.StringVar(value="");self.results=tk.StringVar();self.note=tk.StringVar();self.job=None
        self.build();self.change_mode()
    def slider(self,parent,label,var,lo,hi,unit):
        f=ttk.Frame(parent);f.pack(fill="x",pady=3);row=ttk.Frame(f);row.pack(fill="x")
        ttk.Label(row,text=label).pack(side="left");sv=tk.StringVar(value=fixed(var.get()))
        ttk.Label(row,text=unit).pack(side="right",padx=(3,0))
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
        ttk.Scale(f,variable=var,from_=lo,to=hi,command=change).pack(fill="x");return f
    def build(self):
        main=ttk.Frame(self.root,padding=10);main.pack(fill="both",expand=True)
        sidebar=ttk.Frame(main);sidebar.pack(side="left",fill="y",padx=(0,12))
        scroll=tk.Canvas(sidebar,width=330,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
        scroll.pack(side="left",fill="y",expand=True);bar=ttk.Scrollbar(sidebar,orient="vertical",command=scroll.yview);bar.pack(side="right",fill="y");scroll.configure(yscrollcommand=bar.set)
        controls=ttk.Frame(scroll);win=scroll.create_window((0,0),window=controls,anchor="nw")
        controls.bind("<Configure>",lambda e:scroll.configure(scrollregion=scroll.bbox("all")));scroll.bind("<Configure>",lambda e:scroll.itemconfigure(win,width=e.width))
        scroll.bind("<MouseWheel>",lambda e:scroll.yview_scroll(-1 if e.delta>0 else 1,"units"))
        ttk.Label(controls,text="Feldstärke und Kraftmessung",font=("TkDefaultFont",14,"bold")).pack(anchor="w",pady=(0,6))
        capacitor=ttk.LabelFrame(controls,text="Kondensator / Feld",padding=7);capacitor.pack(fill="x",pady=3)
        ttk.Checkbutton(capacitor,text="Randfeld berücksichtigen",variable=self.fringe,command=self.change_mode).pack(anchor="w")
        self.slider(capacitor,"Feldstärke 𝑬₀",self.e0,-60,60,"kV/m")
        self.pos_frame=self.slider(capacitor,"Feldquelle: Höhe",self.shift,-24,24,"cm")
        ttk.Label(capacitor,text="Plattenabstand 32 cm · Plattenhöhe 28 cm",wraplength=300).pack(anchor="w")
        ball=ttk.LabelFrame(controls,text="Pendelkugel",padding=7);ball.pack(fill="x",pady=3)
        self.slider(ball,"Ladung 𝑞",self.q,-20,20,"nC")
        self.slider(ball,"Masse 𝑚",self.mass,100,500,"mg")
        self.slider(ball,"Fadenlänge 𝑙",self.length,4,12,"cm")
        disp=ttk.LabelFrame(controls,text="Darstellung",padding=7);disp.pack(fill="x",pady=3)
        for title,var in [("Feldvektoren",self.show_field),("Kräfte an der Kugel",self.show_force),("Kräfteparallelogramm",self.show_para),("Kleinwinkelnäherung",self.show_approx)]:
            ttk.Checkbutton(disp,text=title,variable=var,command=self.schedule).pack(anchor="w")
        ttk.Button(disp,text="Ausgangszustand",command=self.reset).pack(fill="x",pady=(4,0))
        ttk.Label(controls,textvariable=self.status,foreground="#a14d16",wraplength=300).pack(fill="x")
        out=ttk.LabelFrame(controls,text="Auswertung",padding=7);out.pack(fill="x",pady=3)
        ttk.Label(out,textvariable=self.results,justify="left",wraplength=300).pack(anchor="w")
        ttk.Label(controls,textvariable=self.note,justify="left",wraplength=305).pack(fill="x",pady=4)
        plot=ttk.Frame(main);plot.pack(side="right",fill="both",expand=True)
        self.fig=Figure(figsize=(10,8),dpi=100)
        axes=self.fig.subplots(2,2,gridspec_kw={"height_ratios":[2.3,1.25]})
        self.axes=axes;self.fig.subplots_adjust(left=.085,right=.97,bottom=.095,top=.94,wspace=.31,hspace=.38)
        self.canvas=FigureCanvasTkAgg(self.fig,master=plot);self.canvas.get_tk_widget().pack(fill="both",expand=True)
    def change_mode(self):
        if self.fringe.get():
            self.pos_frame.pack(fill="x",pady=3,before=self.pos_frame.master.winfo_children()[-1])
        else:self.pos_frame.pack_forget()
        self.schedule()
    def reset(self):
        for v,x in [(self.e0,30),(self.q,10),(self.mass,100),(self.length,10),(self.shift,0)]:v.set(x)
        self.fringe.set(False);self.show_field.set(True);self.show_force.set(True);self.show_para.set(True);self.show_approx.set(True);self.status.set("");self.change_mode()
    def schedule(self):
        if self.job is not None:self.root.after_cancel(self.job)
        self.job=self.root.after(25,self.redraw)
    def redraw(self):
        self.job=None;m=Model(self.e0.get(),self.q.get(),self.mass.get(),self.length.get(),self.shift.get(),self.fringe.get())
        draw_scene(self.axes[0,0],m,self.show_field.get(),self.show_force.get())
        draw_forces(self.axes[0,1],m,self.show_para.get())
        draw_curves(self.axes[1,0],self.axes[1,1],m,self.show_approx.get())
        th,x,y,ex,ey,fx,fy,t=map(float,m.results());est=m.weight*math.tan(th)
        text=(f"𝛼 = {fixed(math.degrees(th))} °\n𝑠 = {fixed(x)} cm\n"
              f"𝑭_G = {fixed(m.weight)} µN\n"
              f"𝑭_el,x = {fixed(fx)} µN\n𝑭_el,y = {fixed(fy)} µN\n"
              f"|𝑭_el| = {fixed(math.hypot(fx,fy))} µN\n𝑭_S = {fixed(t)} µN\n"
              f"𝑬ₓ = {fixed(ex)} kV/m\n𝑬ᵧ = {fixed(ey)} kV/m\n")
        if m.q:
            text+=f"|𝑭_el| / |𝑞| = {fixed(math.hypot(fx,fy)/abs(m.q))} kV/m\n"
        else:text+="E aus F/q nicht bestimmbar (q = 0).\n"
        if m.fringe:
            text+=f"\n𝑚𝑔 · tan 𝛼 = {fixed(est)} µN\n(nur bei Eᵧ = 0 gleich F_el,x)"
            self.note.set("Randfeld: gleichmäßig geladene, unendlich tiefe Streifen (2D-Näherung). E₀ ist die Feldstärke in der Plattenmitte. Der lokale Kraftvektor wird an der ausgelenkten Kugel berechnet.")
        else:
            text+=f"\n𝑭_el,x = 𝑚𝑔 · tan 𝛼 = {fixed(est)} µN\n𝑠 ≈ 𝑙 · 𝑞𝑬₀ / (𝑚𝑔) = {fixed(m.length*m.q*m.e0/m.weight)} cm"
            self.note.set("Homogen: F_el = qE, tan α = F_el,x/(mg), s = l sin α. Die Kleinwinkelnäherung gilt für kleine Beträge von α.")
        self.results.set(text);self.canvas.draw_idle()

def tests():
    import unittest
    class Test(unittest.TestCase):
        def test_units(self):
            self.assertAlmostEqual(Model(e0=30,q=10).results()[5],300)
            self.assertAlmostEqual(Model(mass=100).weight,981)
        def test_exact(self):
            m=Model();th,x,*_=m.results()
            self.assertAlmostEqual(th,math.atan2(300,981))
            self.assertAlmostEqual(x,10*300/math.hypot(300,981))
        def test_sign(self):
            self.assertAlmostEqual(Model(q=-10).equilibrium(),-Model().equilibrium())
            self.assertAlmostEqual(Model(e0=-30).equilibrium(),-Model().equilibrium())
        def test_zero(self):
            for m in (Model(q=0),Model(e0=0),Model(q=0,fringe=True),Model(e0=0,fringe=True)):
                self.assertAlmostEqual(float(m.equilibrium()),0)
        def test_center(self):
            for e in (-60,0,60):
                m=Model(e0=e,fringe=True,shift=11);ex,ey=m.field(0,m.center)
                self.assertAlmostEqual(ex,e);self.assertAlmostEqual(ey,0)
        def test_symmetry(self):
            m=Model(fringe=True)
            a,b=m.field(6,m.center+3);c,d=m.field(-6,m.center+3);e,f=m.field(6,m.center-3)
            self.assertAlmostEqual(a,c);self.assertAlmostEqual(b,-d)
            self.assertAlmostEqual(a,e);self.assertAlmostEqual(b,-f)
        def test_force_balance(self):
            for fringe in (False,True):
                for shift in (-24,0,24):
                    m=Model(fringe=fringe,shift=shift,e0=60,mass=100,length=12)
                    for q in (-20,-10,0,10,20):
                        th,x,y,ex,ey,fx,fy,t=m.results(q)
                        self.assertAlmostEqual(fx-t*math.sin(th),0,places=7)
                        self.assertAlmostEqual(fy+t*math.cos(th)-m.weight,0,places=7)
                        self.assertLess(abs(x),HALFGAP-.53)
        def test_bounds_and_stability(self):
            # Sweep allowed extreme values and positions.
            qs=np.linspace(-20,20,41)
            for e in (-60,60):
                for length in (4,8,12):
                    for shift in np.linspace(-24,24,17):
                        m=Model(e0=e,mass=100,length=length,shift=shift,fringe=True)
                        self.assertTrue(np.all(m.torque_term(-np.pi/2,qs)>0))
                        self.assertTrue(np.all(m.torque_term(np.pi/2,qs)<0))
                        theta=m.equilibrium(qs)
                        self.assertTrue(np.all(m.torque_term(theta+1e-5,qs)<0))
                        self.assertTrue(np.all(m.torque_term(theta-1e-5,qs)>0))
        def test_unique_equilibrium_sample(self):
            angles=np.linspace(-np.pi/2,np.pi/2,1201)
            for length in (4,8,12):
                for shift in np.linspace(-24,24,49):
                    m=Model(e0=60,mass=100,length=length,shift=shift,fringe=True)
                    fs=m.torque_term(angles[:,None],np.linspace(-20,20,81)[None,:])
                    self.assertTrue(np.all(np.sum((fs[:-1]>=0)&(fs[1:]<0),axis=0)==1))
        def test_small_angle(self):
            m=Model(q=.01);x=m.results()[1];self.assertAlmostEqual(x,m.length*m.q*m.e0/m.weight,places=7)
        def test_input(self):
            self.assertEqual(parse("2,35",-5,5),2.35)
            self.assertEqual(parse("-2.345",-5,5),-2.35)
            for v in ("nan","inf","6","1,2.3",""):
                with self.assertRaises(ValueError):parse(v,-5,5)
    if not unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Test)).wasSuccessful():raise SystemExit(1)

if __name__=="__main__":
    if "--test" in sys.argv:tests()
    else:
        root=tk.Tk();App(root);root.mainloop()
