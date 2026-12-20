#!/usr/bin/env python3
"""Kapazitätsbestimmung bei linearer Spannungsänderung. Kursstufe.
Python 3, tkinter, numpy, matplotlib, Pillow.
Start: python kapazitaet_spannungsrampe.py; Selbsttest: --test.
U in V, t in s, C in µF, I in mA, Q in mC.
"""
import math
import sys
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.patches import FancyArrowPatch

BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"; INK="#253946"
DEFAULT_C=(100.,200.,300.,400.)
DEFAULT=(10.,5.,1.,4.)
MODES=("Einzelkondensator","Reihenschaltung","Parallelschaltung")
DIRECTIONS=("Ansteigend","Abfallend")

def equivalent(cs,mode):
    c=np.asarray(cs,float)
    if mode==MODES[0]:return float(c[0])
    if mode==MODES[1]:return float(1/np.sum(1/c))
    return float(np.sum(c))
def model(cs,mode,U,T,t,direction):
    C=equivalent(cs,mode);s=U/T*(1 if direction==DIRECTIONS[0] else -1)
    t=np.asarray(t,dtype=float);u=U*t/T if s>0 else U*(1-t/T)
    return dict(C=C,slope=s,U=u,I=C*s/1000,Q=C*u/1000)
def measure(cs,mode,U,T,t1,t2,direction):
    a=model(cs,mode,U,T,t1,direction);b=model(cs,mode,U,T,t2,direction)
    dt=t2-t1;du=float(b["U"]-a["U"]);dq=float(b["Q"]-a["Q"])
    return dict(a=a,b=b,dt=dt,du=du,dq=dq,C=1000*a["I"]*dt/du if dt>0 and abs(du)>1e-14 else None)
def fmt(x,n=2):
    if abs(x)<.5*10**(-n):x=0.
    return f"{x:.{n}f}".replace(".",",")
def adaptive(x,n=3):
    if x==0:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(x))))))
    s=fmt(x,digits)
    return s.rstrip("0").rstrip(",") if digits else s
def parse(s,lo,hi):
    try:x=float(s.strip().replace(",","."))
    except ValueError:return None
    return x if math.isfinite(x) and lo<=x<=hi else None

def circuit(ax,cs,mode,direction,U,T,shown):
    ax.set(xlim=(0,12),ylim=(0,8),aspect="equal");ax.axis("off")
    ax.set_title("Schaltung",loc="left",fontweight="bold",fontsize=12,color=INK,pad=8)
    def line(x1,y1,x2,y2,**kw):ax.plot([x1,x2],[y1,y2],color=INK,lw=2,solid_capstyle="round",**kw)
    def txt(x,y,s,ha="center",color=INK,size=10):ax.text(x,y,s,ha=ha,va="center",color=color,fontsize=size)
    l,r,yt,yb=1.6,10.6,6.35,2.15;mid=(yt+yb)/2
    # Classic voltage source symbol: long positive plate, short negative plate.
    line(l,yt,l,mid+.32);line(l,mid-.32,l,yb)
    line(l-.72,mid+.32,l+.72,mid+.32)
    line(l-.44,mid-.32,l+.44,mid-.32)
    txt(l+.91,mid+.52,"+",color=RED,size=9)
    txt(l+.70,mid-.47,"−",color=BLUE,size=9)
    txt(l+1.24,mid,r"$U(t)$",ha="left")
    n=len(cs);C=equivalent(cs,mode)
    def cap_vert(x,y,i):
        line(x,yt,x,y+.31);line(x,y-.31,x,yb);line(x-.55,y+.31,x+.55,y+.31);line(x-.55,y-.31,x+.55,y-.31)
        txt(x+.34,y+.91,r"$C_{%d}$"%(i+1) if mode!=MODES[0] else r"$C$",ha="left",size=9)
    if mode==MODES[2]:
        # Parallel branches start at x=5.0 so the generator label remains free.
        xs=np.linspace(5.1,r,n);line(l,yt,r,yt);line(l,yb,r,yb)
        for i,x in enumerate(xs):
            cap_vert(x,mid,i);ax.plot([x,x],[yt,yb],"o",ms=3.5,color=INK)
    else:
        xs=np.linspace(4.4,9.3,n) if n>1 else [7.3]
        xprev=l
        for i,x in enumerate(xs):
            line(xprev,yt,x-.31,yt);line(x-.31,yt-.55,x-.31,yt+.55);line(x+.31,yt-.55,x+.31,yt+.55)
            txt(x,yt+.88,r"$C_{%d}$"%(i+1) if n>1 else r"$C$",size=10)
            xprev=x+.31
        line(xprev,yt,r,yt);line(r,yt,r,yb);line(r,yb,l,yb)
    s=1 if direction==DIRECTIONS[0] else -1
    for x,y,d in [(3.1,yt,s*.85),(3.8,yb,-s*.85)]:
        ax.add_patch(FancyArrowPatch((x-d/2,y),(x+d/2,y),arrowstyle="-|>",mutation_scale=15,lw=2.2,color=GREEN,zorder=4))
    txt(3.1,7.20,r"$I$",color=GREEN)
    if shown:
        for i,c in enumerate(cs):
            x=3.35 if i%2==0 else 8.65;y=1.60-.62*(i//2)
            txt(x,y,(r"$C_{%d}$"%(i+1) if n>1 else r"$C$")+" = "+adaptive(c,1)+" µF",size=8.5)
    txt(6.1,.27,"Positive Stromrichtung: im Uhrzeigersinn.",size=8,color="#647784")

def draw(fig,cs,mode,U,T,t1,t2,direction,shown=True):
    result=measure(cs,mode,U,T,t1,t2,direction);a=result["a"];b=result["b"];tt=np.linspace(0,T,241);v=model(cs,mode,U,T,tt,direction)
    fig.clear();fig.set_facecolor("white");outer=fig.add_gridspec(1,2,left=.064,right=.978,bottom=.10,top=.93,width_ratios=[1,1.16],wspace=.26)
    l=outer[0,0].subgridspec(2,1,height_ratios=[.85,1.15],hspace=.26)
    circuit(fig.add_subplot(l[0]),cs,mode,direction,U,T,shown)
    tab=fig.add_subplot(l[1]);tab.axis("off");tab.set_title("Messintervall und Kapazität",loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=8)
    rows=[[r"$t_1$ / s",adaptive(t1)],[r"$t_2$ / s",adaptive(t2)],[r"$\Delta t$ / s",adaptive(result["dt"])],
          [r"$U_1$ / V",adaptive(float(a["U"]))],[r"$U_2$ / V",adaptive(float(b["U"]))],[r"$\Delta U$ / V",adaptive(result["du"])],
          [r"$\Delta U/\Delta t$ / (V/s)",adaptive(result["du"]/result["dt"]) if result["dt"]>0 else "—"],[r"$I$ / mA",adaptive(a["I"])],
          [r"$\Delta Q$ / mC",adaptive(result["dq"])],[r"$C_{\mathrm{mess}}$ / µF",fmt(result["C"],2) if result["C"] is not None else "—"]]
    if shown:rows.append([r"$C_{\mathrm{ges}}$ / µF",fmt(a["C"],2)])
    tbl=tab.table(cellText=rows,colLabels=["Größe","Wert"],cellLoc="center",colWidths=[.60,.40],bbox=[0,.17,1,.81]);tbl.auto_set_font_size(False);tbl.set_fontsize(9)
    for (r,c),cell in tbl.get_celld().items():
        cell.set_edgecolor("#d8e0e5");cell.set_facecolor("#e6eff5" if r==0 else "#e6f4ec" if r in (3,6,8,10,11) else "#f5f7f8" if r%2==0 else "white")
        if r==0:cell.set_text_props(weight="bold",color=INK)
        if c==0 and r in (1,2):cell.get_text().set_color(PURPLE if r==1 else RED)
    tab.text(.5,.015,r"$C=\frac{I\,\Delta t}{\Delta U}$" if t2>t1 else "Zwei unterschiedliche Zeitpunkte wählen.",transform=tab.transAxes,ha="center",va="bottom",fontsize=12,color=INK)
    g=outer[0,1].subgridspec(3,1,height_ratios=[1.22,1,1],hspace=.72)
    def graph(ax,title,unit,key,color,y):
        ax.set_title(title,loc="left",fontweight="bold",fontsize=11,color=INK,pad=5)
        ax.set(xlim=(0,T),xlabel=r"$t$ / s",ylabel=unit)
        ax.grid(color="#dce3e8",lw=.7);ax.set_axisbelow(True);ax.spines[["top","right"]].set_visible(False);ax.axhline(0,color="#aab9c4",lw=.8)
        ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(4));ax.tick_params(labelsize=8)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:adaptive(x,2)));ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:adaptive(x,2)))
        ax.plot(tt,y,color=color,lw=2)
        for t,m,c in [(t1,a,PURPLE),(t2,b,RED)]:
            ax.axvline(t,color=c,ls="--",lw=1.1,zorder=3)
            ax.plot(t,m[key],"o",color=c,ms=5,zorder=5,clip_on=False)
        return ax
    ua=graph(fig.add_subplot(g[0]),"Spannungsrampe",r"$U$ / V","U",BLUE,v["U"]);ua.set_ylim(-.12*U,1.13*U)
    if t2>t1:
        u1=float(a["U"]);u2=float(b["U"]);ua.plot([t1,t2,t2],[u1,u1,u2],color=PURPLE,lw=1.8,ls="--",zorder=4)
        # Horizontal and vertical legs labelled without crossing the curve.
        ua.annotate(r"$\Delta t$",((t1+t2)/2,u1),xytext=(0,-12 if u2>=u1 else 6),textcoords="offset points",ha="center",fontsize=9,color=PURPLE,bbox=dict(fc="white",ec="none",pad=1))
        ua.annotate(r"$\Delta U$",(t2,(u1+u2)/2),xytext=(-6,0),textcoords="offset points",ha="right",va="center",fontsize=9,color=PURPLE,bbox=dict(fc="white",ec="none",pad=1))
    ia=graph(fig.add_subplot(g[1]),"Stromstärke",r"$I$ / mA","I",ORANGE,np.full_like(tt,v["I"]))
    val=float(a["I"]);ia.set_ylim(min(0,val)-.18*abs(val),max(0,val)+.18*abs(val))
    ia.fill_between([t1,t2],0,[val,val],color=ORANGE,alpha=.16,zorder=1)
    qa=graph(fig.add_subplot(g[2]),"Ladung",r"$Q$ / mC","Q",GREEN,v["Q"])
    qa.set_ylim(-.1*a["C"]*U/1000,1.1*a["C"]*U/1000)
    return [ua,ia,qa]

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.mathtext import math_to_image
    from matplotlib import rc_context
    from PIL import Image,ImageTk
    import io
    root=tk.Tk();root.title("Physik · Kapazitätsbestimmung bei linearer Spannungsänderung");root.geometry("1370x880");root.minsize(1000,720)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Kapazitätsbestimmung bei linearer Spannungsänderung",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Ideale Spannungsrampe: Steigungsdreieck, Strommessung und Kapazitätsbestimmung.").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=296,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(10,6.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    U,T,t1,t2=DEFAULT;cs=list(DEFAULT_C);mode=tk.StringVar(value=MODES[0]);direction=tk.StringVar(value=DIRECTIONS[0]);count=tk.IntVar(value=2);shown=tk.BooleanVar(value=True)
    controls={};images=[];pending=None;graphs=[];drag=None;countframe=None;status=tk.StringVar()
    def photo(expression):
        b=io.BytesIO()
        with rc_context({"savefig.transparent":True}):math_to_image(expression,b,dpi=100,format="png",color=INK)
        b.seek(0);ph=ImageTk.PhotoImage(Image.open(b));images.append(ph);return ph
    def section(label):
        ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=label,font=("Arial",10,"bold")).pack(anchor="w")
    def schedule(*_):
        nonlocal pending
        if pending is None:pending=root.after_idle(redraw)
    def active_count():return 1 if mode.get()==MODES[0] else count.get()
    def redraw():
        nonlocal pending,graphs
        pending=None;n=active_count()
        if n>1:countframe.pack(fill="x",before=capanchor)
        else:countframe.pack_forget()
        for i in range(4):
            frame=controls[f"C{i}"][0]
            if i<n:frame.pack(fill="x",pady=2,before=capanchor)
            else:frame.pack_forget()
        controls["C0"][-1].configure(image=cap_single if n==1 else cap_first)
        graphs=draw(fig,cs[:n],mode.get(),U,T,t1,t2,direction.get(),shown.get());canvas.draw_idle()
        status.set("Violette Marke: erster Zeitpunkt; rote Marke: zweiter Zeitpunkt. Steigungsdreieck im U-t-Diagramm; schattierte Fläche im I-t-Diagramm entspricht ΔQ. "+("Die Stromstärke ist positiv." if direction.get()==DIRECTIONS[0] else "Strom und Spannungsänderung sind negativ; die berechnete Kapazität bleibt positiv."))
    def get(k):
        return cs[int(k[1:])] if k.startswith("C") else dict(U=U,T=T,t1=t1,t2=t2)[k]
    def sync(k):
        frame,v,s,slider,dig,lbl=controls[k]
        if k.startswith("t"):slider.configure(to=T);s.set(adaptive(get(k)))
        else:s.set(fmt(get(k),dig))
        v.set(get(k))
    def assign(k,val):
        nonlocal U,T,t1,t2
        if k.startswith("C"):cs[int(k[1:])]=val
        elif k=="U":U=val
        elif k=="T":
            f1,f2=t1/T,t2/T;T=val;t1=f1*T;t2=f2*T;sync("t1");sync("t2")
        elif k=="t1":t1=min(t2,max(0,val))
        else:t2=max(t1,min(T,val))
    def numeric(k,expr,lo,hi,step,dig):
        f=ttk.Frame(panel);f.pack(fill="x",pady=2);f.columnconfigure(0,weight=1)
        lbl=ttk.Label(f,image=photo(expr));lbl.grid(row=0,column=0,sticky="w")
        v=tk.DoubleVar(value=get(k));s=tk.StringVar(value=adaptive(get(k)) if k.startswith("t") else fmt(get(k),dig))
        ent=ttk.Entry(f,textvariable=s,width=9,justify="right");ent.grid(row=0,column=1,sticky="e")
        slider=ttk.Scale(f,from_=lo,to=hi,variable=v);slider.grid(row=1,column=0,columnspan=2,sticky="ew")
        controls[k]=(f,v,s,slider,dig,lbl)
        def slide(z):
            value=float(z);assign(k,value if k.startswith("t") else round(value/step)*step);sync(k);schedule()
        def typed(event=None):
            value=parse(s.get(),lo,T if k.startswith("t") else hi)
            if value is not None:assign(k,value if k.startswith("t") else round(value,dig))
            sync(k);schedule()
        slider.configure(command=slide);ent.bind("<Return>",typed);ent.bind("<FocusOut>",typed)
    ttk.Label(panel,text="Schaltungstyp",font=("Arial",11,"bold")).pack(anchor="w")
    cb=ttk.Combobox(panel,textvariable=mode,values=MODES,state="readonly");cb.pack(fill="x",pady=3);cb.bind("<<ComboboxSelected>>",schedule)
    countframe=ttk.Frame(panel);countframe.pack(fill="x")
    ttk.Label(countframe,text="Anzahl").pack(side="left")
    for n in (2,3,4):ttk.Radiobutton(countframe,text=str(n),variable=count,value=n,command=schedule).pack(side="left",expand=True)
    cap_single=photo(r"$C\,/\,\mathrm{\mu F}$");cap_first=photo(r"$C_1\,/\,\mathrm{\mu F}$")
    for i in range(4):numeric(f"C{i}",r"$C_{%d}\,/\,\mathrm{\mu F}$"%(i+1),10,1000,10,1)
    capanchor=ttk.Separator(panel);capanchor.pack(fill="x",pady=6)
    ttk.Label(panel,text="Spannungsrampe",font=("Arial",10,"bold")).pack(anchor="w")
    for d in DIRECTIONS:ttk.Radiobutton(panel,text=d,variable=direction,value=d,command=schedule).pack(anchor="w")
    numeric("U",r"$U_{\mathrm{max}}\,/\,\mathrm{V}$",1,50,.5,1)
    numeric("T",r"$T\,/\,\mathrm{s}$",.5,20,.1,1)
    section("Messintervall")
    numeric("t1",r"$t_1\,/\,\mathrm{s}$",0,T,.01,3)
    numeric("t2",r"$t_2\,/\,\mathrm{s}$",0,T,.01,3)
    ttk.Checkbutton(panel,text="Kapazitätswerte in Schaltung\nund theoretischen Wert anzeigen",variable=shown,command=schedule).pack(anchor="w",pady=4)
    def reset():
        nonlocal U,T,t1,t2,cs
        U,T,t1,t2=DEFAULT;cs=list(DEFAULT_C);mode.set(MODES[0]);count.set(2);direction.set(DIRECTIONS[0]);shown.set(True)
        for k in controls:sync(k)
        schedule()
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=5)
    ttk.Label(panel,text="Zeitmarken anklicken oder ziehen. Dauer T verändert die Steigung; Messintervall bleibt relativ erhalten.",wraplength=265,font=("Arial",9)).pack(anchor="w")
    footer=ttk.Label(root,textvariable=status,justify="left",padding=(14,6),wraplength=1100);footer.grid(row=2,column=0,columnspan=2,sticky="ew")
    root.bind("<Configure>",lambda e:footer.configure(wraplength=max(400,root.winfo_width()-32)) if e.widget==root else None)
    def move(e):
        nonlocal drag
        if drag is None or not graphs:return
        a=e.inaxes if e.inaxes in graphs else graphs[0];x=a.transData.inverted().transform((e.x,e.y))[0]
        if t1==t2 and drag=="t1" and x>t2:
            drag="t2";assign("t2",min(T,max(0,float(x))));sync("t2")
        else:assign(drag,min(T,max(0,float(x))));sync(drag)
        schedule()
    def press(e):
        nonlocal drag
        if e.button==1 and e.inaxes in graphs:
            drag="t1" if abs(e.xdata-t1)<=abs(e.xdata-t2) else "t2";move(e)
    def release(e):
        nonlocal drag
        drag=None
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    schedule();root.mainloop()

class Tests(unittest.TestCase):
    def test_equivalent(self):
        self.assertEqual(equivalent([100],MODES[0]),100);self.assertAlmostEqual(equivalent([100,100],MODES[1]),50);self.assertEqual(equivalent([100,200],MODES[2]),300)
    def test_random(self):
        rng=np.random.default_rng(18)
        for _ in range(400):
            cs=rng.uniform(10,1000,rng.integers(2,5));U,T=rng.uniform([1,.5],[50,20]);t1,t2=sorted(rng.uniform(0,T,2))
            for mode in MODES:
                C=equivalent(cs,mode)
                for direction in DIRECTIONS:
                    m=measure(cs,mode,U,T,t1,t2,direction);self.assertAlmostEqual(m["C"],C,places=7);self.assertAlmostEqual(m["dq"],m["a"]["I"]*m["dt"],places=9);self.assertAlmostEqual(m["du"]/m["dt"],m["a"]["slope"],places=8)
    def test_sign(self):
        for d in DIRECTIONS:
            m=measure([100],MODES[0],10,5,1,4,d)
            self.assertEqual(math.copysign(1,m["du"]),math.copysign(1,m["a"]["I"]));self.assertAlmostEqual(m["C"],100)
    def test_zero_interval(self):
        self.assertIsNone(measure([100],MODES[0],10,5,2,2,DIRECTIONS[0])["C"])
    def test_limits(self):
        for d in DIRECTIONS:
            m=model([100],MODES[0],10,5,np.array([0,5]),d);np.testing.assert_allclose(m["U"],[0,10] if d==DIRECTIONS[0] else [10,0]);np.testing.assert_allclose(m["Q"],m["U"]*.1)
    def test_input(self):
        self.assertEqual(parse("1,5",0,10),1.5)
        for s in ["nan","inf","oops","11",""]:self.assertIsNone(parse(s,0,10))
        self.assertEqual(adaptive(1.0),"1");self.assertNotEqual(adaptive(.0001),"0")
    def test_graph(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for mode in MODES:
            for d in DIRECTIONS:
                f=Figure(figsize=(9,6.4));FigureCanvasAgg(f);draw(f,[100] if mode==MODES[0] else [100,200,300,400],mode,10,5,1,4,d);f.canvas.draw()
                draw(f,[100] if mode==MODES[0] else [10,20,50,100],mode,50,.5,.5,.5,d,False);f.canvas.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()
