"""Elektrische Feldlinien – Kursstufe. Python 3, NumPy, Matplotlib, Tkinter.

Punktladungen: dreidimensionales Coulomb-Feld im ebenen Schnitt.
Endliche Kondensatorplatten: zweidimensionales Schnittmodell langer
leitender Streifen (konstantes Potenzial je Streifen, entgegengesetzte
Gesamtladung pro Länge). Geerdete Ebene: exakte Spiegelladungsmethode.
Alle Längen und Ladungen sind relative Modellgrößen, keine SI-Messung.
Aufruf mit --test: Modelltests ohne GUI.
"""
import math
import sys
import tkinter as tk
from tkinter import ttk
import numpy as np
from matplotlib.figure import Figure
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

LIM = 5.0
R = .20
STEP = .045
COL_POS = "#cf3a3b"
COL_NEG = "#2667b1"
COL_LINE = "#233e52"
MODES = ("Punktladungen", "Plattenkondensator", "Punktladung vor Metallplatte")
PRESETS = {
    "Einzelne positive Ladung": [(-1.3, 0, 1)],
    "Einzelne negative Ladung": [(1.3, 0, -1)],
    "Ungleichnamig (+Q / −Q)": [(-2, 0, 1), (2, 0, -1)],
    "Gleichnamig (+Q / +Q)": [(-2, 0, 1), (2, 0, 1)],
    "Ungleich groß (+Q / −2Q)": [(-2, 0, 1), (2, 0, -2)],
    "Ungleich groß (+2Q / −Q)": [(-2, 0, 2), (2, 0, -1)],
    "Drei Ladungen": [(-2.2, -1.1, 1), (2.2, -1.1, -2), (0, 2, 1)],
    "Freier Versuch": [],
}


def coulomb(points, charges):
    p = np.atleast_2d(points).astype(float)
    c = np.asarray(charges, dtype=float).reshape(-1, 3)
    if not len(c):
        return np.zeros_like(p)
    d = p[:, None, :] - c[None, :, :2]
    r2 = np.maximum(np.sum(d*d, axis=2), 1e-16)
    return np.sum(d * (c[None, :, 2] / r2**1.5)[:, :, None], axis=1)


class StripCapacitor:
    """2-D-Leiterstreifen: analytisch integrierte Linienladungs-Panels."""
    def __init__(self, gap, half_height=3.5, sign=1, n=36):
        self.gap = gap
        self.h = half_height
        self.sign = sign
        # Cosinus-Knoten mit höherer Auflösung an den Streifenenden.
        edges = -half_height*np.cos(np.linspace(0, np.pi, n+1))
        self.a = np.tile(edges[:-1], 2)
        self.b = np.tile(edges[1:], 2)
        self.x = np.repeat([-gap/2, gap/2], n)
        self.w = self.b-self.a
        y = (self.a+self.b)/2
        dx = np.abs(self.x[:, None]-self.x[None, :])
        def primitive(t):
            return t*np.log(np.maximum(np.hypot(dx, t), 1e-15))-t+dx*np.arctan2(t, dx)
        v = -(primitive(self.b[None, :]-y[:, None])-primitive(self.a[None, :]-y[:, None]))
        # Unbekannte: Ladungsdichte je Panel und zwei konstante Potenziale.
        s = 2*n
        A = np.zeros((s+2, s+2))
        A[:s, :s] = v
        A[:n, s] = -1
        A[n:s, s+1] = -1
        A[s, :n] = self.w[:n]
        A[s+1, n:s] = self.w[n:]
        rhs = np.zeros(s+2)
        rhs[-2:] = [sign, -sign]
        sol = np.linalg.solve(A, rhs)
        self.lam = sol[:s]
        self.potential = sol[-2:]

    def field(self, points):
        p = np.atleast_2d(points)
        dx = p[:, None, 0]-self.x[None, :]
        ya = self.a[None, :]-p[:, None, 1]
        yb = self.b[None, :]-p[:, None, 1]
        ad = np.maximum(np.abs(dx), 1e-12)
        ex = np.sign(dx)*(np.arctan2(yb, ad)-np.arctan2(ya, ad))
        ey = .5*np.log(np.maximum(dx*dx+ya*ya, 1e-24)/np.maximum(dx*dx+yb*yb, 1e-24))
        return np.column_stack((ex@self.lam, ey@self.lam))

    def seeds(self, positive=True, count=24):
        n = len(self.a)//2
        k = 0 if (self.sign>0)==positive else n
        a,b = self.a[k:k+n],self.b[k:k+n]
        density=np.abs(self.lam[k:k+n])*(b-a)
        x=self.x[k]
        ys=(a+b)/2
        right=self.field(np.column_stack((np.full(n,x+.015),ys)))[:,0]
        left=-self.field(np.column_stack((np.full(n,x-.015),ys)))[:,0]
        if not positive:
            right,left=-right,-left
        right,left=np.maximum(right,0),np.maximum(left,0)
        frac=right/np.maximum(right+left,1e-14)
        weights=[density*(1-frac),density*frac]
        nleft=int(round(count*sum(weights[0])/sum(density)))
        seeds=[]
        for side,w,m in zip((-1,1),weights,(nleft,count-nleft)):
            if not m or sum(w)<1e-14:
                continue
            cumul=np.r_[0,np.cumsum(w)]
            y=np.interp((np.arange(m)+.5)/m*cumul[-1],cumul,np.r_[a[0],b])
            seeds.extend((x+side*.015,yy) for yy in y)
        return np.asarray(seeds)


def unit(field, p, direction):
    e = field(p)
    norm = np.linalg.norm(e, axis=1)
    return direction*e/np.maximum(norm[:, None], 1e-14)


def trace(field, seeds, direction, circles=(), plates=(), max_steps=900):
    """Batch-RK4; Linien enden an Ladungsoberflächen, Elektroden oder Bildrand.
    Numerisch unvollständige Linien werden nicht als Feldlinien dargestellt."""
    seeds = np.asarray(seeds, dtype=float).reshape(-1, 2)
    if not len(seeds):
        return []
    p = seeds.copy()
    paths = [[v.copy()] for v in p]
    results = [None]*len(p)
    active = np.ones(len(p), dtype=bool)
    for _ in range(max_steps):
        ix = np.flatnonzero(active)
        if not len(ix):
            break
        a = p[ix]
        k1 = unit(field, a, direction)
        k2 = unit(field, a+STEP/2*k1, direction)
        k3 = unit(field, a+STEP/2*k2, direction)
        k4 = unit(field, a+STEP*k3, direction)
        b = a+STEP/6*(k1+2*k2+2*k3+k4)
        # Beim finalen Auftreffen darf keine RK4-Zwischenstufe die
        # Leiteroberfläche überschreiten und das Vorzeichen umkehren.
        for px, low, high in plates:
            denom = STEP*k1[:,0]
            t = np.divide(px-a[:,0],denom,out=np.full(len(a),np.inf),where=np.abs(denom)>1e-12)
            y = a[:,1]+np.where(np.isfinite(t),t,0)*STEP*k1[:,1]
            hit=(t>=0)&(t<=1)&(y>=low)&(y<=high)
            b[hit]=a[hit]+STEP*k1[hit]
        delta = b-a
        for j, i in enumerate(ix):
            v, w, dv = a[j], b[j], delta[j]
            best = 2.0
            kind = None
            # Exakten ersten Schnitt mit Kreisoberfläche bestimmen.
            for cx, cy, rad in circles:
                rel = v - (cx, cy)
                aa = float(dv@dv)
                bb = float(2*(rel@dv))
                cc = float(rel@rel-rad*rad)
                disc = bb*bb-4*aa*cc
                if aa > 1e-15 and disc >= 0:
                    t = (-bb-math.sqrt(disc))/(2*aa)
                    if 0 <= t <= 1 and t < best:
                        best, kind = t, "charge"
            for px, low, high in plates:
                if abs(dv[0]) > 1e-12:
                    t = (px-v[0])/dv[0]
                    if 0 <= t <= 1 and low <= v[1]+t*dv[1] <= high and t < best:
                        best, kind = t, "plate"
            for dim in (0, 1):
                if abs(w[dim]) >= LIM and abs(dv[dim]) > 1e-12:
                    t = (math.copysign(LIM, w[dim])-v[dim])/dv[dim]
                    if 0 <= t <= 1 and t < best:
                        best, kind = t, "boundary"
            if kind:
                paths[i].append(v+best*dv)
                results[i] = (np.array(paths[i]), direction, kind)
                active[i] = False
            elif (np.linalg.norm(dv) < STEP*.2 or not np.isfinite(w).all()
                  or float(k1[j]@k4[j]) < .65):
                active[i] = False
            else:
                paths[i].append(w.copy())
                p[i] = w
    return [v for v in results if v is not None and len(v[0]) > 2]


def point_seeds(charge):
    x, y, q = charge
    n = 8*int(abs(q))
    ang = 2*np.pi*np.arange(n)/n
    return np.column_stack((x+(R+.015)*np.cos(ang), y+(R+.015)*np.sin(ang)))


def point_lines(charges):
    c = np.asarray(charges, dtype=float).reshape(-1, 3)
    if not len(c):
        return []
    field = lambda p: coulomb(p, c)
    def seeds(q):
        result = point_seeds(q)
        if len(c)==2 and c[0,2]*c[1,2]>0 and abs(c[0,2])==abs(c[1,2]):
            other = c[1] if np.array_equal(q,c[0]) else c[0]
            axis = other[:2]-q[:2]
            axis /= np.linalg.norm(axis)
            result=result[(result-q[:2])@axis < (R+.015)*.99999]
        return result
    pos, neg = c[c[:, 2]>0], c[c[:, 2]<0]
    lines = []
    # Vorwärts von positiven Ladungen; rückwärts nur ergänzende Linien
    # vom Bildrand zu negativen Ladungen, damit keine Doppelzeichnung entsteht.
    if len(pos):
        paths = trace(field, np.vstack([seeds(q) for q in pos]), 1,
                      circles=[(*q[:2], R) for q in neg])
        lines.extend(paths)
    if len(neg):
        paths = trace(field, np.vstack([seeds(q) for q in neg]), -1,
                      circles=[(*q[:2], R) for q in pos])
        lines.extend(p for p in paths if not len(pos) or p[2] == "boundary")
    return lines


def grounded_field(p, real, plane=-2.2):
    x,y,q = real
    f = coulomb(p, [real, (2*plane-x, y, -q)])
    f[np.atleast_2d(p)[:, 0]<plane] = 0
    return f


def grounded_lines(real, plane=-2.2):
    return trace(lambda p: grounded_field(p, real, plane), point_seeds(real),
                 np.sign(real[2]), plates=[(plane, -LIM, LIM)])


def ideal_lines(gap, sign, half_height=3.5):
    return [(np.array([[-sign*gap/2,y], [sign*gap/2,y]]), 1, "plate")
            for y in np.linspace(-half_height+.15, half_height-.15, 17)]


def finite_lines(cap):
    plates=[(-cap.gap/2,-cap.h,cap.h),(cap.gap/2,-cap.h,cap.h)]
    lines=trace(cap.field,cap.seeds(),1,plates=plates)
    reverse=trace(cap.field,cap.seeds(positive=False),-1,plates=plates)
    return lines+[line for line in reverse if line[2]=="boundary"]


def draw_lines(ax, lines):
    paths = [line for line, _, _ in lines]
    if paths:
        ax.add_collection(LineCollection(paths, colors=COL_LINE, linewidths=1.1, zorder=2))
    for line, direction, _ in lines:
        seg = np.linalg.norm(np.diff(line,axis=0),axis=1)
        arcl = np.r_[0, np.cumsum(seg)]
        if arcl[-1]<.28:
            continue
        mid = arcl[-1]*.54
        d = min(.13, arcl[-1]*.15)
        def interp(t):
            return np.array([np.interp(t, arcl, line[:,k]) for k in (0,1)])
        a,b = interp(mid-d),interp(mid+d)
        if direction < 0:
            a,b=b,a
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=12,
                                      linewidth=1,color=COL_LINE,zorder=3))


def draw_charge(ax, c, selected=False):
    x,y,q = c
    ax.add_patch(Circle((x,y),R,facecolor=COL_POS if q>0 else COL_NEG,
                        edgecolor="#172c3a" if selected else "white",
                        linewidth=2.2 if selected else 1.1,zorder=6))
    ax.text(x,y,"+" if q>0 else "−",color="white",ha="center",va="center",
            fontsize=14,fontweight="bold",zorder=7)
    ax.text(x,y-.30,("$+" if q>0 else "$-")+("" if abs(q)==1 else str(int(abs(q))))+"Q$",
            va="top",ha="center",fontsize=11,zorder=8,
            bbox=dict(facecolor="white",alpha=.85,edgecolor="none",pad=1))


def draw_scene(ax, mode, charges, lines, gap=3.2, sign=1, half_height=3.5,
               selected=None, probe=None, probe_vector=None, real=(2,0,-1),
               finite=True):
    ax.clear()
    ax.set(xlim=(-LIM,LIM),ylim=(-LIM,LIM),aspect="equal",xticks=[],yticks=[])
    ax.set_facecolor("#ffffff")
    draw_lines(ax,lines)
    if mode==MODES[0]:
        for i,c in enumerate(charges):
            draw_charge(ax,c,i==selected)
    elif mode==MODES[1]:
        for x,s in [(-gap/2,sign),(gap/2,-sign)]:
            ax.plot([x,x],[-half_height,half_height],color=COL_POS if s>0 else COL_NEG,
                    linewidth=9,solid_capstyle="butt",zorder=5)
            for y in np.linspace(-half_height+.3,half_height-.3,7):
                ax.text(x,y,"+" if s>0 else "−",color="white",ha="center",va="center",zorder=6)
        
    else:
        plane=-2.2
        ax.axvspan(-LIM,plane,color="#e1e6e9",zorder=1)
        ax.axvline(plane,color="#566773",linewidth=3,zorder=5)
        ax.text(-3.55,0,"Geerdete\nMetallplatte\n$\\varphi=0$",ha="center",va="center",
                color="#435361",fontsize=12)
        draw_charge(ax,real,selected==0)
    if probe is not None:
        ax.add_patch(Circle(probe,.09,facecolor="#f4ad30",edgecolor="#9c5700",zorder=8))
        if probe_vector is not None:
            v=np.asarray(probe_vector)
            norm=np.linalg.norm(v)
            if norm>1e-10:
                end=np.asarray(probe)+v/norm*.85
                ax.add_patch(FancyArrowPatch(probe,end,arrowstyle="-|>",mutation_scale=15,
                    linewidth=2.2,color="#108453",zorder=9))
                ax.text(*end,"  $\\vec F_\\mathrm{el}$",color="#108453",fontsize=11,zorder=9)


class FieldLineApp:
    def __init__(self, root):
        self.root=root
        root.title("Elektrische Feldlinien – Physik Kursstufe")
        root.geometry("1160x790")
        root.minsize(880,650)
        self.mode=tk.StringVar(value=MODES[0])
        self.preset=tk.StringVar(value=list(PRESETS)[2])
        self.polarity=tk.IntVar(value=1)
        self.amount=tk.IntVar(value=1)
        self.show=tk.BooleanVar(value=True)
        self.probe_on=tk.BooleanVar(value=False)
        self.probe_sign=tk.IntVar(value=1)
        self.finite=tk.BooleanVar(value=True)
        self.gap=tk.DoubleVar(value=3.2)
        self.gap_text=tk.StringVar(value="3,2")
        self.status=tk.StringVar()
        self.charges=[list(c) for c in PRESETS[self.preset.get()]]
        self.real=[2,0,-1]
        self.cap_sign=1
        self.selected=None
        self.probe=np.array([0.,1.4])
        self.drag=None
        self.syncing=False
        self.lines=[]
        self.cap=None
        self.job=None
        self.build()
        self.mode_changed()

    def build(self):
        main=ttk.Frame(self.root,padding=10)
        main.pack(fill="both",expand=True)
        left=ttk.Frame(main,width=270)
        left.pack(side="left",fill="y",padx=(0,12))
        ttk.Label(left,text="Elektrische Feldlinien",font=("TkDefaultFont",14,"bold")).pack(anchor="w",pady=(0,8))
        box=ttk.LabelFrame(left,text="Feldtyp",padding=7)
        box.pack(fill="x",pady=4)
        for mode in MODES:
            ttk.Radiobutton(box,text=mode,variable=self.mode,value=mode,command=self.mode_changed).pack(anchor="w")
        self.point_box=ttk.LabelFrame(left,text="Punktladungen",padding=7)
        self.presets=ttk.Combobox(self.point_box,textvariable=self.preset,values=list(PRESETS),state="readonly",width=27)
        self.presets.pack(fill="x")
        self.presets.bind("<<ComboboxSelected>>",lambda e:self.load_preset())
        self.charge_box=ttk.LabelFrame(left,text="Ladung (Auswahl / neu)",padding=7)
        for label,value in [("positiv (+)",1),("negativ (−)",-1)]:
            ttk.Radiobutton(self.charge_box,text=label,variable=self.polarity,value=value,command=self.settings).pack(anchor="w")
        rr=ttk.Frame(self.charge_box)
        rr.pack(fill="x")
        for value,label in [(1,"𝑄"),(2,"2 𝑄"),(3,"3 𝑄")]:
            ttk.Radiobutton(rr,text=label,variable=self.amount,value=value,command=self.settings).pack(side="left")
        self.cap_box=ttk.LabelFrame(left,text="Plattenkondensator",padding=7)
        ttk.Checkbutton(self.cap_box,text="Randfelder (endliche Streifen)",variable=self.finite,command=self.recalculate).pack(anchor="w")
        row=ttk.Frame(self.cap_box);row.pack(fill="x")
        ttk.Label(row,text="Plattenabstand (relativ)").pack(side="left")
        ttk.Label(row,textvariable=self.gap_text).pack(side="right")
        ttk.Scale(self.cap_box,from_=1.0,to=5.8,variable=self.gap,command=self.gap_changed).pack(fill="x")
        ttk.Button(self.cap_box,text="Polarität tauschen",command=self.flip_cap).pack(fill="x",pady=4)
        self.actions=ttk.Frame(left)
        ttk.Button(self.actions,text="Auswahl löschen",command=self.delete).pack(side="left")
        ttk.Button(self.actions,text="Alle löschen",command=self.clear).pack(side="left",padx=3)
        common=ttk.LabelFrame(left,text="Darstellung",padding=7)
        common.pack(fill="x",pady=8)
        ttk.Checkbutton(common,text="Feldlinien anzeigen",variable=self.show,command=self.recalculate).pack(anchor="w")
        ttk.Checkbutton(common,text="Probeladung (Maus: Sonde bewegen)",variable=self.probe_on,command=self.recalculate).pack(anchor="w")
        row=ttk.Frame(common);row.pack(fill="x")
        for label,value in [("+𝑞",1),("−𝑞",-1)]:
            ttk.Radiobutton(row,text=label,variable=self.probe_sign,value=value,command=self.redraw).pack(side="left",padx=3)
        ttk.Button(common,text="Ausgangszustand",command=self.reset).pack(fill="x",pady=(6,0))
        ttk.Label(left,textvariable=self.status,wraplength=255,justify="left").pack(anchor="w",fill="x",pady=4)
        self.fig=Figure(figsize=(7,7),dpi=100)
        self.ax=self.fig.add_subplot()
        self.fig.subplots_adjust(left=.035,right=.965,top=.965,bottom=.035)
        self.canvas=FigureCanvasTkAgg(self.fig,master=main)
        self.canvas.get_tk_widget().pack(side="right",fill="both",expand=True)
        self.canvas.mpl_connect("button_press_event",self.press)
        self.canvas.mpl_connect("motion_notify_event",self.move)
        self.canvas.mpl_connect("button_release_event",self.release)
        self.root.bind("<Escape>",lambda e:self.cancel_selection())

    def mode_changed(self):
        self.drag=None; self.selected=None
        for child in (self.point_box,self.charge_box,self.cap_box,self.actions):
            child.pack_forget()
        # Insert mode-specific controls before the common controls.
        common=next(w for w in self.point_box.master.winfo_children()
                    if isinstance(w,ttk.LabelFrame) and w.cget("text")=="Darstellung")
        if self.mode.get()==MODES[0]:
            self.point_box.pack(fill="x",pady=4,before=common)
            self.charge_box.pack(fill="x",pady=4,before=common)
            self.actions.pack(fill="x",pady=4,before=common)
        elif self.mode.get()==MODES[1]:
            self.cap_box.pack(fill="x",pady=4,before=common)
        else:
            self.charge_box.pack(fill="x",pady=4,before=common)
            self.select(0)
        self.recalculate()

    def load_preset(self):
        self.charges=[list(c) for c in PRESETS[self.preset.get()]]
        self.selected=None
        self.recalculate()

    def select(self,i):
        self.selected=i
        c=self.charges[i] if self.mode.get()==MODES[0] else self.real
        self.polarity.set(1 if c[2]>0 else -1)
        self.amount.set(abs(int(c[2])))

    def settings(self):
        q=self.polarity.get()*self.amount.get()
        if self.mode.get()==MODES[0] and self.selected is not None:
            self.charges[self.selected][2]=q
        elif self.mode.get()==MODES[2]:
            self.real[2]=q
        self.recalculate()

    def gap_changed(self,_):
        self.gap_text.set(f"{self.gap.get():.1f}".replace(".",","))
        if self.job is not None:
            self.root.after_cancel(self.job)
        self.job=self.root.after(100,self.recalculate)

    def flip_cap(self):
        self.cap_sign*=-1
        self.recalculate()

    def cancel_selection(self):
        self.drag=None; self.selected=None
        self.recalculate()

    def delete(self):
        if self.selected is not None and self.mode.get()==MODES[0]:
            self.charges.pop(self.selected)
            self.selected=None
            self.recalculate()

    def clear(self):
        self.charges=[]
        self.preset.set("Freier Versuch")
        self.selected=None
        self.recalculate()

    def reset(self):
        self.preset.set(list(PRESETS)[2])
        self.charges=[list(c) for c in PRESETS[self.preset.get()]]
        self.real=[2,0,-1]
        self.gap.set(3.2);self.gap_text.set("3,2")
        self.cap_sign=1;self.finite.set(True);self.probe=np.array([0.,1.4])
        self.probe_on.set(False);self.show.set(True)
        self.mode_changed()

    def press(self,e):
        if e.button!=1 or e.inaxes!=self.ax or e.xdata is None:
            return
        p=np.clip([e.xdata,e.ydata],-LIM+R+.04,LIM-R-.04)
        if self.probe_on.get():
            self.drag="probe";self.probe=p;self.redraw();return
        if self.mode.get()==MODES[0]:
            for i,c in enumerate(self.charges):
                if np.linalg.norm(p-c[:2])<.36:
                    self.select(i);self.drag="charge";self.redraw();return
            if len(self.charges)>=10:
                self.status.set("Maximal zehn Punktladungen. Bitte zuerst eine Ladung löschen.")
                return
            if any(np.linalg.norm(p-c[:2])<.47 for c in self.charges):
                return
            self.charges.append([*p,self.polarity.get()*self.amount.get()])
            self.select(len(self.charges)-1)
            self.drag="charge";self.preset.set("Freier Versuch")
            self.recalculate()
        elif self.mode.get()==MODES[2] and np.linalg.norm(p-self.real[:2])<.4:
            self.select(0);self.drag="real"

    def move(self,e):
        if self.drag is None or e.inaxes!=self.ax or e.xdata is None:
            return
        p=np.clip([e.xdata,e.ydata],-LIM+R+.04,LIM-R-.04)
        if self.drag=="probe":
            self.probe=p;self.redraw()
        elif self.drag=="charge" and self.selected is not None:
            if any(i!=self.selected and np.linalg.norm(p-c[:2])<.47 for i,c in enumerate(self.charges)):
                return
            self.charges[self.selected][:2]=p
            self.preset.set("Freier Versuch")
            self.lines=[];self.redraw()
        elif self.drag=="real":
            p[0]=max(-2.2+.45,p[0])
            self.real[:2]=p
            self.lines=[];self.redraw()

    def release(self,e):
        if self.drag is not None:
            self.drag=None;self.recalculate()

    def recalculate(self):
        if self.job is not None:
            self.root.after_cancel(self.job);self.job=None
        mode=self.mode.get()
        self.cap=None
        if mode==MODES[1] and self.finite.get():
            self.cap=StripCapacitor(self.gap.get(),sign=self.cap_sign)
        if not self.show.get():
            self.lines=[]
        elif mode==MODES[0]:
            self.lines=point_lines(self.charges)
        elif mode==MODES[1]:
            self.lines=finite_lines(self.cap) if self.cap is not None else ideal_lines(self.gap.get(),self.cap_sign)
        else:
            self.lines=grounded_lines(self.real)
        self.redraw()

    def vector(self):
        p=self.probe;mode=self.mode.get()
        if mode==MODES[0]:
            if any(np.linalg.norm(p-c[:2])<=R for c in self.charges):
                return None
            return coulomb([p],self.charges)[0]
        if mode==MODES[2]:
            if np.linalg.norm(p-self.real[:2])<=R or abs(p[0]+2.2)<.05:
                return None
            return grounded_field([p],self.real)[0]
        gap=self.gap.get()
        if abs(abs(p[0])-gap/2)<.06 and abs(p[1])<=3.5:
            return None
        if self.cap is not None:
            return self.cap.field([p])[0]
        if abs(p[0])<gap/2 and abs(p[1])<3.5:
            return np.array([self.cap_sign,0.])
        return None

    def redraw(self):
        v=self.vector() if self.probe_on.get() else None
        draw_scene(self.ax,self.mode.get(),self.charges,self.lines,gap=self.gap.get(),
                   sign=self.cap_sign,selected=self.selected,real=self.real,
                   finite=self.finite.get(),probe=self.probe if self.probe_on.get() else None,
                   probe_vector=None if v is None else v*self.probe_sign.get())
        mode=self.mode.get()
        if self.probe_on.get():
            if v is None:
                msg="Probeladung außerhalb des gültigen Feldbereichs oder auf einer Ladung / Elektrode."
            elif np.linalg.norm(v)<1e-10:
                msg="Am Messpunkt: Feldstärke null."
            else:
                msg="Kraft auf "+("positive" if self.probe_sign.get()>0 else "negative")+" Probeladung. Pfeil zeigt nur die Richtung, nicht den Betrag."
        elif self.drag in ("charge","real"):
            msg="Feldlinien werden beim Loslassen neu berechnet."
        elif mode==MODES[0]:
            msg="Freie Fläche anklicken: neue Ladung. Vorhandene Ladung anklicken und ziehen: verschieben. Feldlinien zeigen von + nach −; der Bildrand begrenzt nur den sichtbaren Ausschnitt."
        elif mode==MODES[1]:
            msg="Gleich große, entgegengesetzte Plattenladungen. Randfelder im 2D-Schnittmodell langer Leiterstreifen; ideal homogenes Feld alternativ zuschaltbar."
        else:
            msg="Geerdete, ideal unendlich ausgedehnte Metallplatte. Punktladung verschieben. Feldlinien treffen senkrecht auf die Oberfläche."
        self.status.set(msg)
        self.canvas.draw_idle()


def tests():
    import unittest
    class Model(unittest.TestCase):
        def test_coulomb(self):
            self.assertTrue(np.allclose(coulomb([[1,0],[2,0]],[(0,0,1)]),[[1,0],[.25,0]]))
        def test_null(self):
            self.assertTrue(np.allclose(coulomb([[0,0]],[(-2,0,1),(2,0,1)]),0))
        def test_line_endpoints(self):
            for charges in PRESETS.values():
                for path,direction,kind in point_lines(charges):
                    if kind=="boundary":
                        self.assertAlmostEqual(max(abs(path[-1])),LIM,places=7)
                    else:
                        targets=[c for c in charges if c[2]*direction<0]
                        self.assertTrue(any(abs(np.linalg.norm(path[-1]-np.array(c[:2]))-R)<1e-6 for c in targets))
        def test_like_pair_no_kink(self):
            for q in (-1,1):
                for path,_,_ in point_lines([(-2,0,q),(2,0,q)]):
                    v=np.diff(path,axis=0)
                    v=v/np.maximum(np.linalg.norm(v,axis=1)[:,None],1e-14)
                    self.assertTrue(np.all(np.sum(v[1:]*v[:-1],axis=1)>.75))
        def test_cap_extremes(self):
            for gap in (1.,5.8):
                for sign in (-1,1):
                    cap=StripCapacitor(gap,sign=sign)
                    self.assertTrue(cap.field([[0,0]])[0,0]*sign>0)
                    self.assertTrue(any(k=="plate" for _,_,k in finite_lines(cap)))
        def test_negative_excess(self):
            lines=point_lines([(-2,0,1),(2,0,-2)])
            self.assertTrue(any(d<0 and end=="boundary" for _,d,end in lines))
        def test_positive_excess(self):
            lines=point_lines([(-2,0,2),(2,0,-1)])
            self.assertTrue(any(d>0 and end=="boundary" for _,d,end in lines))
        def test_ideal(self):
            for sign in (-1,1):
                self.assertTrue(all((p[-1,0]-p[0,0])*sign>0 and p[0,1]==p[-1,1] for p,_,_ in ideal_lines(3,sign)))
        def test_plane(self):
            f=grounded_field([[-2.2,1],[-3,1]],(1,0,1))
            self.assertAlmostEqual(f[0,1],0,places=10)
            self.assertTrue(np.allclose(f[1],0))
            self.assertTrue(f[0,0]<0)
        def test_plane_trace(self):
            for q in [-1,1]:
                lines=grounded_lines((2,0,q))
                self.assertTrue(any(k=="plate" for _,_,k in lines))
                self.assertTrue(all(abs(p[-1,0]+2.2)<1e-7 for p,_,k in lines if k=="plate"))
        def test_cap_charge(self):
            cap=StripCapacitor(3.2)
            n=len(cap.lam)//2
            self.assertAlmostEqual(cap.lam[:n]@cap.w[:n],1,places=9)
            self.assertAlmostEqual(cap.lam[n:]@cap.w[n:],-1,places=9)
        def test_cap_sym(self):
            cap=StripCapacitor(3.2)
            a,b=cap.field([[0,1],[0,-1]])
            self.assertTrue(a[0]>0)
            self.assertTrue(np.allclose(a,[b[0],-b[1]],atol=1e-9))
        def test_cap_lines(self):
            cap=StripCapacitor(3.2)
            lines=finite_lines(cap)
            self.assertGreater(len(lines),12)
            self.assertTrue(any(k=="plate" and abs(p[0,1])<2 and abs(p[-1,1])<2 for p,_,k in lines))
            self.assertTrue(all(k in ("plate","boundary") for _,_,k in lines))
        def test_cap_surface(self):
            cap=StripCapacitor(3.2)
            fields=cap.field([[-1.59,0],[-1.59,1]])
            self.assertTrue(np.all(np.abs(fields[:,1])<.04*np.abs(fields[:,0])))
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(Model)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():
        raise SystemExit(1)


if __name__=="__main__":
    if "--test" in sys.argv:
        tests()
    else:
        root=tk.Tk()
        FieldLineApp(root)
        root.mainloop()
