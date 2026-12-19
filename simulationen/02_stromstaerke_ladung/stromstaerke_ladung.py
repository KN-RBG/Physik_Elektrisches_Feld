"""Stromstärke und Ladung – Physik Kursstufe (Python 3).
NumPy, Matplotlib, Tkinter; keine externen Dateien. --test führt Modelltests aus.
Der Strom ist vorzeichenbehaftet; Q(t) beschreibt die Nettoladung, nicht
die Summe der Beträge transportierter Ladungen. Am Sprung von I ist Q
stetig, aber im Allgemeinen nicht differenzierbar.
"""
import math
import sys
import re
from decimal import Decimal, ROUND_HALF_UP
import tkinter as tk
from tkinter import ttk
from dataclasses import dataclass, field
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.ticker import FuncFormatter

TMAX = 10.0
MODES = ("Konstant", "Rechteckimpulse", "Sinusförmig", "Freier Stromverlauf")
NODES = np.linspace(0, TMAX, 11)
BLUE, ORANGE, GREEN, PURPLE = "#1765a3", "#d97727", "#14804a", "#8854a1"
DEFAULT_NODES = [0, 1, 2, 2, 0, -2, -1, 1, 3, 1, 0]


def fmt(x, decimals=2):
    if abs(x) < .5*10**(-decimals):
        x = 0.
    return f"{x:.{decimals}f}".replace(".", ",")


def parse_entry(raw, low, high, decimals):
    """Dezimalkomma oder Dezimalpunkt; keine Einheiten oder Sonderwerte."""
    raw=raw.strip()
    if not re.fullmatch(r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)",raw):
        raise ValueError("Bitte eine Zahl eingeben.")
    value=float(raw.replace(",","."))
    if not math.isfinite(value) or not low<=value<=high:
        raise ValueError(f"Wert zwischen {fmt(low,decimals)} und {fmt(high,decimals)} eingeben.")
    return float(Decimal(raw.replace(",",".")).quantize(Decimal(1).scaleb(-decimals),rounding=ROUND_HALF_UP))


def tick(x, _=None):
    if abs(x)<1e-10:
        return "0"
    if abs(x)>=1e5 or abs(x)<.001:
        e=math.floor(math.log10(abs(x)))
        return "$"+fmt(x/10**e,1).replace(",", "{,}")+r"\cdot10^{"+str(e)+"}$"
    return f"{x:g}".replace(".", ",")


@dataclass
class Current:
    mode: str = MODES[0]
    offset: float = 2.
    amplitude: float = 3.
    period: float = 2.5
    duty: float = .5
    q0: float = 0.
    nodes: np.ndarray = field(default_factory=lambda: np.array(DEFAULT_NODES,dtype=float))

    def i(self, t):
        t=np.asarray(t,dtype=float)
        if self.mode==MODES[0]:
            return np.full_like(t,self.offset)
        if self.mode==MODES[1]:
            phase=np.mod(t/self.period,1)
            phase=np.where(np.isclose(phase,1,rtol=0,atol=1e-11),0,phase)
            return self.offset+self.amplitude*(phase<self.duty-1e-11)
        if self.mode==MODES[2]:
            return self.offset+self.amplitude*np.sin(2*np.pi*t/self.period)
        return np.interp(t,NODES,self.nodes)

    def integral(self, t):
        t=np.asarray(t,dtype=float)
        if self.mode==MODES[0]:
            return self.offset*t
        if self.mode==MODES[1]:
            n=np.floor(t/self.period+1e-12)
            rem=np.clip(t-n*self.period,0,self.period)
            on=n*self.period*self.duty+np.minimum(rem,self.period*self.duty)
            return self.offset*t+self.amplitude*on
        if self.mode==MODES[2]:
            w=2*np.pi/self.period
            return self.offset*t+self.amplitude/w*(1-np.cos(w*t))
        idx=np.clip(np.searchsorted(NODES,t,side="right")-1,0,len(NODES)-2)
        dt=t-NODES[idx]
        widths=np.diff(NODES)
        cum=np.r_[0,np.cumsum((self.nodes[:-1]+self.nodes[1:])/2*widths)]
        return cum[idx]+self.nodes[idx]*dt+(self.nodes[idx+1]-self.nodes[idx])*dt**2/(2*widths[idx])

    def q(self,t):
        return self.q0+self.integral(t)

    def delta_q(self,a,b):
        return float(self.integral(b)-self.integral(a))

    def mean(self,a,b):
        return self.delta_q(a,b)/(b-a) if b>a else None

    def jump(self,t):
        if self.mode!=MODES[1] or abs(self.amplitude)<1e-12:
            return False
        p=(t/self.period)%1
        return min(abs(p),abs(p-1),abs(p-self.duty))<1e-8

    def segments(self,a=0.,b=TMAX):
        """Stückweise exakte Stromkurven; Sprünge werden nicht übermalt."""
        if b<=a:
            return []
        if self.mode==MODES[1]:
            bounds=[a,b]
            for k in range(math.floor(a/self.period)-1,math.ceil(b/self.period)+1):
                bounds.extend(x for x in (k*self.period,(k+self.duty)*self.period) if a<x<b)
            bounds=np.array(sorted(set(bounds)))
            return [(np.array([x,y]),np.full(2,float(self.i((x+y)/2)))) for x,y in zip(bounds[:-1],bounds[1:])]
        if self.mode==MODES[3]:
            # Exakte Nullstellen werden ergänzt, damit positive/negative
            # Flächen auch über Vorzeichenwechsel exakt eingefärbt werden.
            x=np.r_[a,NODES[(NODES>a)&(NODES<b)],b]
            y=self.i(x)
            crossings=[u+(v-u)*(-j)/(k-j) for u,v,j,k in zip(x[:-1],x[1:],y[:-1],y[1:]) if j*k<0]
            x=np.sort(np.r_[x,crossings])
        elif self.mode==MODES[2]:
            # Nullstellen analytisch; zusätzlich feines Raster für die Kurve.
            x=np.linspace(a,b,max(2,int((b-a)*120)+1))
            if abs(self.amplitude)>1e-12 and abs(self.offset/self.amplitude)<1:
                alpha=math.asin(-self.offset/self.amplitude)
                zeros=[]
                for k in range(-2,math.ceil(b/self.period)+2):
                    for angle in (alpha+2*math.pi*k,math.pi-alpha+2*math.pi*k):
                        t=angle*self.period/(2*math.pi)
                        if a<t<b:
                            zeros.append(t)
                x=np.unique(np.r_[x,zeros])
        else:
            x=np.array([a,b])
        return [(x,self.i(x))]


def slope_triangle(ax,x0,y0,x1,y1,color,kind):
    """Steigung als grafische Differenzen darstellen; Dreieck der Tangente
    liegt auf der anderen Seite der Geraden als das der Sekante."""
    if x1<=x0:
        return
    is_tangent=kind=="tangent"
    # Sekante: untere/horizontale Seite auf Q(t1); Tangente: auf Q_T(t2).
    yy=y1 if is_tangent else y0
    xx=x0 if is_tangent else x1
    ax.plot([x0,x1],[yy,yy],color=color,lw=1.35,ls="--",zorder=4)
    if abs(y1-y0)>1e-10:
        ax.plot([xx,xx],[y0,y1],color=color,lw=1.35,ls="--",zorder=4)
    # Beschriftungen außerhalb des Dreiecks; auch negatives Delta Q bleibt
    # eine vorzeichenbehaftete Differenz, keine Länge.
    tlabel=r"$\Delta t_{\rm T}$" if is_tangent else r"$\Delta t$"
    qlabel=r"$\Delta Q_{\rm T}$" if is_tangent else r"$\Delta Q$"
    if abs(y1-y0)<=1e-10:
        qlabel=qlabel[:-1]+"=0$"
    up=(y1>=y0) if is_tangent else (y1<y0)
    ax.annotate(tlabel,((x0+x1)/2,yy),xytext=(0,8 if up else -8),
                textcoords="offset points",ha="center",va="bottom" if up else "top",
                color=color,fontsize=10,bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=.5))
    # Labels in den Achsenbereich hinein orientieren, wenn das Dreieck am Rand liegt.
    right=xx< TMAX-.65 and not (is_tangent and xx>.65)
    ax.annotate(qlabel,(xx,(y0+y1)/2),xytext=(7 if right else -7, (8 if not up else -8) if abs(y1-y0)<=1e-10 else 0),
                textcoords="offset points",ha="left" if right else "right",va="center",
                color=color,fontsize=10,bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=.5))


def draw(fig,axes,m,a,b,cursor,area=True,mean=True,tangent=True,triangles=True):
    ax_i,ax_q=axes
    for ax in axes:
        ax.clear()
        ax.set_xlim(0,TMAX)
        ax.xaxis.set_major_formatter(FuncFormatter(tick))
        ax.yaxis.set_major_formatter(FuncFormatter(tick))
        ax.grid(True,color="#dce4e8",linewidth=.65)
        ax.axhline(0,color="#7c8b93",lw=.8,zorder=1)
    if area:
        for x,y in m.segments(a,b):
            ax_i.fill_between(x,0,y,where=y>=-1e-10,color=BLUE,alpha=.19,interpolate=True,zorder=2)
            ax_i.fill_between(x,0,y,where=y<=1e-10,color=ORANGE,alpha=.22,interpolate=True,zorder=2)
    last=None
    for x,y in m.segments():
        if last is not None:
            ax_i.plot([x[0],x[0]],[last,y[0]],color=BLUE,lw=2)
        ax_i.plot(x,y,color=BLUE,lw=2.2,zorder=4)
        last=y[-1]
    if m.mode==MODES[3]:
        ax_i.scatter(NODES,m.nodes,s=37,color=BLUE,edgecolors="white",linewidths=.8,zorder=7)
    avg=m.mean(a,b)
    if mean and avg is not None:
        ax_i.plot([a,b],[avg,avg],ls="--",lw=1.8,color=PURPLE,zorder=5,label=r"$\overline{I}$")
        ax_i.legend(loc="upper right",fontsize=9,framealpha=.9)
    t=np.linspace(0,TMAX,1501)
    q=m.q(t)
    ax_q.plot(t,q,color=GREEN,lw=2.2,zorder=4)
    for ax in axes:
        if area or mean:
            for x in (a,b):
                ax.axvline(x,color="#8495a2",ls=":",lw=1)
        ax.axvline(cursor,color="#a4adaf",ls="--",lw=1)
    ax_i.plot(cursor,float(m.i(cursor)),"o",color=BLUE,ms=6,zorder=6)
    qc=float(m.q(cursor)); slope=float(m.i(cursor))
    ax_q.plot(cursor,qc,"o",color=GREEN,ms=6,zorder=6)
    if mean and b>a:
        qa,qb=float(m.q(a)),float(m.q(b))
        ax_q.plot([a,b],[qa,qb],ls=":",color=PURPLE,lw=1.5,zorder=3,label=r"Sekante: $\overline{I}=\frac{\Delta Q}{\Delta t}$")
        ax_q.plot([a,b],[qa,qb],"o",color=PURPLE,ms=4,zorder=5)
        if triangles:
            slope_triangle(ax_q,a,qa,b,qb,PURPLE,"secant")
    if tangent and not m.jump(cursor):
        x=np.array([max(0,cursor-1.6),min(TMAX,cursor+1.6)])
        ax_q.plot(x,qc+slope*(x-cursor),color="#db7330",ls="--",lw=1.7,label=r"Tangente: $I(t)=\frac{\mathrm{d}Q}{\mathrm{d}t}=\frac{\Delta Q_{\rm T}}{\Delta t_{\rm T}}$",zorder=5)
        if triangles:
            # Kleineres Dreieck mit zwei Punkten auf der Tangente.
            tx0=max(0.,cursor-.75);tx1=min(TMAX,cursor+.75)
            slope_triangle(ax_q,tx0,qc+slope*(tx0-cursor),tx1,qc+slope*(tx1-cursor),"#db7330","tangent")
    if (tangent and not m.jump(cursor)) or (mean and b>a):
        ax_q.legend(loc="upper left",fontsize=9,framealpha=.9)
    # Kurven/Stützpunkte vollständig sichtbar halten; beim freien Modell
    # bleibt die Stromachse konstant, damit Ziehen mit der Maus stabil bleibt.
    values=np.concatenate([y for _,y in m.segments()])
    if m.mode==MODES[3]:
        ax_i.set_ylim(-6.7,6.7)
    else:
        lo,hi=min(0,float(values.min())),max(0,float(values.max()))
        pad=max(.7,.17*(hi-lo));ax_i.set_ylim(lo-pad,hi+pad)
    ax_i.set_ylabel(r"$I$ / A",fontsize=11)
    ax_q.set_ylabel(r"$Q$ / C",fontsize=11)
    ax_q.set_xlabel(r"$t$ / s",fontsize=11)
    ax_i.set_title("Stromstärke",loc="left",fontsize=12,fontweight="bold")
    ax_i.set_title(r"$\Delta Q=\int_{t_1}^{t_2}I(t)\,\mathrm{d}t$",loc="right",fontsize=11)
    ax_q.set_title("Ladung",loc="left",fontsize=12,fontweight="bold")
    ax_q.set_title(r"$I(t)=\frac{\mathrm{d}Q}{\mathrm{d}t}$",loc="right",fontsize=11)
    ax_i.tick_params(labelbottom=True)
    ax_i.set_xlabel(r"$t$ / s",fontsize=11)
    ax_q.margins(y=.16)


class App:
    def __init__(self,root):
        self.root=root
        root.title("Stromstärke und Ladung – Physik Kursstufe")
        root.geometry("1250x820")
        root.minsize(1000,700)
        self.model=Current()
        self.mode=tk.StringVar(value=MODES[0])
        self.offset=tk.DoubleVar(value=2)
        self.amp=tk.DoubleVar(value=3)
        self.period=tk.DoubleVar(value=2.5)
        self.duty=tk.DoubleVar(value=50)
        self.q0=tk.DoubleVar(value=0)
        self.a=tk.DoubleVar(value=1)
        self.b=tk.DoubleVar(value=6)
        self.cursor=tk.DoubleVar(value=4)
        self.showArea=tk.BooleanVar(value=True)
        self.showMean=tk.BooleanVar(value=True)
        self.showTangent=tk.BooleanVar(value=True)
        self.showTriangles=tk.BooleanVar(value=True)
        self.entries={}
        self.entry_status=tk.StringVar(value="")
        self.drag=None
        self.job=None
        self.syncing=False
        self.build()
        self.mode_changed()

    def slider(self,parent,key,label,var,low,high,step,unit,command=None):
        frame=ttk.Frame(parent)
        frame.pack(fill="x",pady=(1,3))
        line=ttk.Frame(frame);line.pack(fill="x")
        ttk.Label(line,text=label).pack(side="left")
        # Eingabefelder und Regler verwenden eine Auflösung von 0,01
        # (Tastgrad: ganze Prozentpunkte).
        dec=0 if unit=="%" else 2
        sv=tk.StringVar(value=fmt(var.get(),dec))
        ttk.Label(line,text=unit,width=2).pack(side="right",padx=(3,0))
        entry=ttk.Entry(line,textvariable=sv,width=7,justify="right")
        entry.pack(side="right")
        self.entries[key]=entry
        def sync(*_):
            sv.set(fmt(var.get(),dec))
        var.trace_add("write",sync)
        def apply(value):
            v=round(max(low,min(high,value)),dec)
            if abs(var.get()-v)>1e-10:var.set(v)
            sync()
            (command or self.schedule)()
        def commit(event=None):
            try:
                v=parse_entry(sv.get(),low,high,dec)
            except ValueError as exc:
                self.entry_status.set(label+": "+str(exc))
                sync()
                if event is not None and event.keysym=="Return":
                    entry.selection_range(0,"end")
                    return "break"
                return
            self.entry_status.set("")
            apply(v)
            if event is not None and event.keysym=="Return":
                entry.selection_range(0,"end")
                return "break"
        def escape(_):
            sync();self.entry_status.set("")
            return "break"
        def change(value):
            if self.syncing:return
            self.entry_status.set("")
            apply(float(value))
        entry.bind("<Return>",commit)
        entry.bind("<FocusOut>",commit)
        entry.bind("<Escape>",escape)
        ttk.Scale(frame,variable=var,from_=low,to=high,command=change).pack(fill="x")
        return frame

    def build(self):
        main=ttk.Frame(self.root,padding=10)
        main.pack(fill="both",expand=True)
        sidebar=ttk.Frame(main)
        sidebar.pack(side="left",fill="y",padx=(0,12))
        # Ein schmaleres oder kleineres Fenster bleibt vollständig bedienbar.
        scroll=tk.Canvas(sidebar,width=310,highlightthickness=0,borderwidth=0,
                         background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
        scroll.pack(side="left",fill="y",expand=True)
        bar=ttk.Scrollbar(sidebar,orient="vertical",command=scroll.yview)
        bar.pack(side="right",fill="y")
        scroll.configure(yscrollcommand=bar.set)
        controls=ttk.Frame(scroll)
        window=scroll.create_window((0,0),window=controls,anchor="nw")
        controls.bind("<Configure>",lambda e:scroll.configure(scrollregion=scroll.bbox("all")))
        scroll.bind("<Configure>",lambda e:scroll.itemconfigure(window,width=e.width))
        def wheel(e):
            scroll.yview_scroll(-1 if e.delta>0 else 1,"units")
        scroll.bind("<MouseWheel>",wheel)
        ttk.Label(controls,text="Stromstärke und Ladung",font=("TkDefaultFont",14,"bold")).pack(anchor="w",pady=(0,6))
        modelbox=ttk.LabelFrame(controls,text="Stromverlauf",padding=7)
        modelbox.pack(fill="x",pady=3)
        cb=ttk.Combobox(modelbox,values=MODES,state="readonly",textvariable=self.mode,width=29)
        cb.pack(fill="x",pady=(0,4))
        cb.bind("<<ComboboxSelected>>",lambda e:self.mode_changed())
        self.offset_frame=self.slider(modelbox,"offset","𝑰₀ (Grundstrom)",self.offset,-5,5,.1,"A")
        self.amp_frame=self.slider(modelbox,"amp","Amplitude / Impulshöhe",self.amp,-5,5,.1,"A")
        self.period_frame=self.slider(modelbox,"period","Periodendauer 𝑻",self.period,.5,5,.1,"s")
        self.duty_frame=self.slider(modelbox,"duty","Tastgrad",self.duty,10,90,5,"%")
        self.free_note=ttk.Label(modelbox,text="Blaue Stützpunkte im oberen Diagramm\nmit der Maus nach oben oder unten ziehen.",justify="left")
        self.slider(modelbox,"q0","Anfangsladung 𝑸(0)",self.q0,-10,10,.5,"C")
        interval=ttk.LabelFrame(controls,text="Auswertungsintervall",padding=7)
        interval.pack(fill="x",pady=3)
        self.slider(interval,"a","𝒕₁",self.a,0,TMAX,.1,"s",lambda:self.interval_changed("a"))
        self.slider(interval,"b","𝒕₂",self.b,0,TMAX,.1,"s",lambda:self.interval_changed("b"))
        self.slider(interval,"cursor","Messzeit 𝒕",self.cursor,0,TMAX,.05,"s")
        view=ttk.LabelFrame(controls,text="Darstellung",padding=7)
        view.pack(fill="x",pady=3)
        for label,var in [("Integralfläche",self.showArea),("Mittlere Stromstärke",self.showMean),("Tangente an 𝑄(𝑡)",self.showTangent),("Steigungsdreiecke",self.showTriangles)]:
            ttk.Checkbutton(view,text=label,variable=var,command=self.schedule).pack(anchor="w")
        ttk.Button(view,text="Ausgangszustand",command=self.reset).pack(fill="x",pady=(4,0))
        ttk.Label(controls,textvariable=self.entry_status,foreground="#a14d16",wraplength=275,justify="left").pack(fill="x")
        ttk.Label(controls,text="Zahl eingeben und mit Enter bestätigen.",wraplength=275,justify="left").pack(fill="x")
        result=ttk.LabelFrame(controls,text="Auswertung",padding=7)
        result.pack(fill="x",pady=3)
        self.result=tk.StringVar()
        ttk.Label(result,textvariable=self.result,justify="left",font=("TkDefaultFont",10),wraplength=280).pack(anchor="w")
        plot=ttk.Frame(main)
        plot.pack(side="right",fill="both",expand=True)
        self.fig=Figure(figsize=(8,7),dpi=100)
        self.axes=self.fig.subplots(2,1,sharex=True)
        self.fig.subplots_adjust(left=.12,right=.96,bottom=.10,top=.94,hspace=.37)
        self.canvas=FigureCanvasTkAgg(self.fig,master=plot)
        self.canvas.get_tk_widget().pack(fill="both",expand=True)
        self.canvas.mpl_connect("button_press_event",self.press)
        self.canvas.mpl_connect("motion_notify_event",self.move)
        self.canvas.mpl_connect("button_release_event",self.release)

    def mode_changed(self):
        mode=self.mode.get()
        for w in (self.offset_frame,self.amp_frame,self.period_frame,self.duty_frame,self.free_note):
            w.pack_forget()
        first=self.offset_frame.master.winfo_children()[-1]
        # Q(0)-Regler bleibt stets unter den modusspezifischen Parametern.
        if mode==MODES[3]:
            self.free_note.pack(anchor="w",pady=3,before=first)
        else:
            self.offset_frame.pack(fill="x",pady=(1,3),before=first)
            if mode!=MODES[0]:
                self.amp_frame.pack(fill="x",pady=(1,3),before=first)
                self.period_frame.pack(fill="x",pady=(1,3),before=first)
            if mode==MODES[1]:
                self.duty_frame.pack(fill="x",pady=(1,3),before=first)
        self.schedule()

    def interval_changed(self,which):
        if self.a.get()>self.b.get():
            if which=="a":self.b.set(self.a.get())
            else:self.a.set(self.b.get())
        self.schedule()

    def reset(self):
        self.syncing=True
        self.entry_status.set("")
        for var,v in [(self.offset,2),(self.amp,3),(self.period,2.5),(self.duty,50),(self.q0,0),(self.a,1),(self.b,6),(self.cursor,4)]:
            var.set(v)
        self.model.nodes=np.array(DEFAULT_NODES,dtype=float)
        self.showArea.set(True);self.showMean.set(True);self.showTangent.set(True);self.showTriangles.set(True)
        self.syncing=False
        self.schedule()

    def schedule(self):
        if self.job is not None:self.root.after_cancel(self.job)
        self.job=self.root.after(25,self.redraw)

    def redraw(self):
        self.job=None
        self.model.mode=self.mode.get()
        self.model.offset=self.offset.get()
        self.model.amplitude=self.amp.get()
        self.model.period=self.period.get()
        self.model.duty=self.duty.get()/100
        self.model.q0=self.q0.get()
        a,b,t=self.a.get(),self.b.get(),self.cursor.get()
        avg=self.model.mean(a,b)
        average="— (Δt = 0)" if avg is None else fmt(avg)+" A"
        inst=fmt(float(self.model.i(t)))+" A"
        if self.model.jump(t):
            inst+=" (Sprungstelle)"
        self.result.set( "𝑰(𝒕) = "+inst+"\n𝑸(𝒕) = "+fmt(float(self.model.q(t)))+" C"
                        +"\nΔ𝒕 = "+fmt(b-a)+" s\nΔ𝑸 = "+fmt(self.model.delta_q(a,b))+" C"
                        +"\nMittlerer Strom = "+average
                        +("\nTangente am Sprung nicht definiert." if self.model.jump(t) else ""))
        draw(self.fig,self.axes,self.model,a,b,t,self.showArea.get(),self.showMean.get(),self.showTangent.get(),self.showTriangles.get())
        self.canvas.draw_idle()

    def press(self,e):
        if e.button!=1 or e.inaxes not in self.axes or e.xdata is None:
            return
        if self.mode.get()==MODES[3] and e.inaxes==self.axes[0] and e.ydata is not None:
            pts=self.axes[0].transData.transform(np.column_stack((NODES,self.model.nodes)))
            dist=np.hypot(pts[:,0]-e.x,pts[:,1]-e.y)
            index=int(np.argmin(dist))
            if dist[index]<14:
                self.drag=index
                return
        self.drag="cursor"
        self.cursor.set(round(float(np.clip(e.xdata,0,TMAX)),2))
        self.schedule()

    def move(self,e):
        if self.drag is None or e.inaxes not in self.axes or e.xdata is None:
            return
        if self.drag=="cursor":
            self.cursor.set(round(float(np.clip(e.xdata,0,TMAX)),2))
        elif e.inaxes==self.axes[0] and e.ydata is not None:
            self.model.nodes[self.drag]=round(float(np.clip(e.ydata,-6,6))*10)/10
        self.schedule()

    def release(self,e):
        self.drag=None


def tests():
    import unittest
    class Model(unittest.TestCase):
        def test_entry(self):
            self.assertEqual(parse_entry("2,35",-5,5,2),2.35)
            self.assertEqual(parse_entry("-2.35",-5,5,2),-2.35)
            self.assertEqual(parse_entry(" 0,005 ",-5,5,2),.01)
            self.assertEqual(parse_entry("55",10,90,0),55)
            for raw in ("","nan","inf","6","1,2.3","3 A"):
                with self.assertRaises(ValueError):
                    parse_entry(raw,-5,5,2)

        def test_constant(self):
            m=Current(offset=2)
            self.assertAlmostEqual(m.delta_q(1,6),10)
            self.assertAlmostEqual(m.mean(1,6),2)
        def test_negative(self):
            m=Current(offset=-3)
            self.assertAlmostEqual(m.delta_q(0,4),-12)
        def test_initial(self):
            m=Current(q0=7)
            self.assertAlmostEqual(float(m.q(0)),7)
            self.assertAlmostEqual(m.delta_q(0,2),4)
        def test_pulse_cycles(self):
            m=Current(mode=MODES[1],offset=-1,amplitude=4,period=2,duty=.25)
            self.assertAlmostEqual(m.delta_q(0,10),0)
            self.assertAlmostEqual(m.delta_q(0,.5),1.5)
        def test_pulse_boundaries(self):
            m=Current(mode=MODES[1],period=2,duty=.5)
            self.assertTrue(m.jump(1));self.assertTrue(m.jump(2))
            self.assertFalse(m.jump(.75))
            self.assertEqual(float(m.i(1)),m.offset)
            self.assertEqual(float(m.i(2)),m.offset+m.amplitude)
        def test_sine_cycle(self):
            m=Current(mode=MODES[2],offset=0,amplitude=3,period=2)
            self.assertAlmostEqual(m.delta_q(0,2),0)
            self.assertAlmostEqual(m.delta_q(0,1),6/math.pi)
        def test_free(self):
            m=Current(mode=MODES[3],nodes=np.arange(11,dtype=float))
            self.assertAlmostEqual(m.delta_q(0,10),50)
            self.assertAlmostEqual(m.delta_q(0,.5),.125)
        def test_derivative(self):
            for mode in MODES:
                m=Current(mode=mode)
                for t in [.37,1.42,3.83,6.31,9.17]:
                    if not m.jump(t):
                        self.assertAlmostEqual(float((m.q(t+1e-5)-m.q(t-1e-5))/2e-5),float(m.i(t)),places=6)
        def test_zero_interval(self):
            m=Current()
            self.assertIsNone(m.mean(2,2))
            self.assertEqual(m.delta_q(2,2),0)
        def test_segments(self):
            for mode in MODES:
                m=Current(mode=mode,offset=-1,amplitude=4)
                val=sum(float(np.trapezoid(y,x)) for x,y in m.segments(.12,8.73))
                self.assertAlmostEqual(val,m.delta_q(.12,8.73),delta=.001)
        def test_net_vs_absolute(self):
            m=Current(mode=MODES[2],offset=0,amplitude=3,period=2)
            self.assertAlmostEqual(m.delta_q(0,2),0)
            self.assertGreater(m.delta_q(0,1),0)
            self.assertLess(m.delta_q(1,2),0)
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(Model)
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise SystemExit(1)


if __name__=="__main__":
    if "--test" in sys.argv:
        tests()
    else:
        root=tk.Tk()
        App(root)
        root.mainloop()

