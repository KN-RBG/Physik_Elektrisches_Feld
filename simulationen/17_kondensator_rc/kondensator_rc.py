#!/usr/bin/env python3
"""Laden und Entladen eines Kondensators – idealer RC-Kreis, Kursstufe.
Python 3, tkinter, numpy, matplotlib, Pillow.
Start: python kondensator_rc.py. Selbsttest: python kondensator_rc.py --test.
Eingaben: U in V, R in kΩ, C in µF, t in s.
Ergebnisse: U in V, I in mA, Q in mC, P in mW, W in mJ.
"""
import math
import sys
import time
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE="#246da3"; GREEN="#21815e"; ORANGE="#b97536"; RED="#ba3b42"; PURPLE="#805ca4"; INK="#253946"
DEFAULT=(10.,10.,100.,1.)
TMAX=6.
VIEWS=("Zeitverläufe","Zeitkonstante bestimmen","Leistung und Energie")

def tau(R,C):return R*C*1e-3
def model(U,R,C,t,mode):
    """Vectorized model. Positive I enters the positive capacitor plate.
    P_source is power delivered by the source, P_C positive when the capacitor gains energy.
    """
    t=np.asarray(t,dtype=float);T=tau(R,C);a=np.exp(-t/T);b=-np.expm1(-t/T)
    loading=mode=="charge";uc=U*(b if loading else a);i=U/R*a*(1 if loading else -1)
    ur=R*i;q=C*uc/1000;pr=R*i*i;pc=uc*i;ps=U*i if loading else np.zeros_like(t)
    wc=.5*C*uc*uc/1000;wr=.5*C*U*U/1000*(-np.expm1(-2*t/T));ws=C*U*U/1000*b if loading else np.zeros_like(t)
    w0=0. if loading else .5*C*U*U/1000
    return dict(uc=uc,i=i,ur=ur,q=q,pr=pr,pc=pc,ps=ps,wc=wc,wr=wr,ws=ws,w0=w0)
def threshold(U,R,C,mode,measure):
    """Voltage threshold and theoretical crossing time."""
    f=math.log(2) if measure=="half" else 1.
    a=math.exp(-f)
    return U*(1-a if mode=="charge" else a), f*tau(R,C)
def inferred_C(R,t,measure):return 1000*t/R/(math.log(2) if measure=="half" else 1.)
def fmt(x,n=2):
    if abs(x)<.5*10**(-n):x=0.
    return f"{x:.{n}f}".replace(".",",")
def adaptive(x,n=3):
    """Decimal notation, enough decimals for small nonzero values."""
    if x==0:return "0"
    digits=max(n,min(9,2-int(math.floor(math.log10(abs(x))))))
    return fmt(x,digits).rstrip("0").rstrip(",")
def parse(s,lo,hi):
    try:x=float(s.strip().replace(",","."))
    except ValueError:return None
    return x if math.isfinite(x) and lo<=x<=hi else None

def circuit(ax,U,R,C,t,mode,m):
    ax.set(xlim=(0,12),ylim=(0,8),aspect="equal");ax.axis("off")
    ax.set_title("RC-Schaltung",loc="left",fontweight="bold",fontsize=12,color=INK,pad=8)
    def line(x1,y1,x2,y2,**kw):ax.plot([x1,x2],[y1,y2],color=INK,lw=2,solid_capstyle="round",**kw)
    def text(x,y,s,ha="center",color=INK,size=10):ax.text(x,y,s,ha=ha,va="center",color=color,fontsize=size)
    # Left rail: source in charging loop, direct connection in discharge loop.
    x1,x2,yt,yb=1.5,10.4,6.1,1.35
    if mode=="charge":
        line(x1,yb,x1,3.38);line(x1,4.05,x1,yt)
        line(.90,4.05,2.1,4.05);line(1.13,3.38,1.87,3.38)
        text(2.35,4.47,"+",color=RED);text(2.35,3.15,"−",color=BLUE)
        text(2.05,2.02,r"$U_0$ = "+fmt(U,1)+" V",ha="left")
    else:
        line(x1,yb,x1,yt);text(2.0,3.8,"Quelle\ngetrennt",ha="left",color="#647784",size=9)
    # Resistor rectangle on top rail; closed switch represented by contact points and blade.
    line(x1,yt,2.3,yt);line(2.3,yt,3.2,yt);ax.plot([2.35,3.2],[yt,yt],"o",ms=4,color=INK)
    line(3.2,yt,4.5,yt);ax.add_patch(Rectangle((4.5,yt-.37),2.15,.74,fc="white",ec=INK,lw=2))
    line(6.65,yt,x2,yt);text(5.58,7.37,r"$R$ = "+fmt(R,1)+" kΩ")
    text(5.58,5.25,r"$U_R$ = "+fmt(float(m["ur"]),2)+" V")
    # Capacitor on right rail: upper plate positively charged.
    line(x2,yt,x2,4.12);line(x2,3.48,x2,yb)
    line(9.68,4.12,11.12,4.12);line(9.68,3.48,11.12,3.48)
    if m["uc"]>1e-10:
        for x in [9.82,10.4,10.98]:
            text(x,4.5,"+",color=RED,size=10);text(x,3.10,"−",color=BLUE,size=10)
    text(9.2,3.8,r"$C$ = "+adaptive(C,1)+" µF",ha="right")
    text(9.2,2.70,r"$U_C$ = "+fmt(float(m["uc"]),2)+" V",ha="right")
    line(x2,yb,x1,yb)
    # Fixed positive reference direction, actual current arrows reverse during discharge.
    s=1 if mode=="charge" else -1
    if abs(float(m["i"]))>1e-10:
        for x,y,dx in [(8.0,yt,s*.95),(5.0,yb,-s*1.05)]:
            ax.add_patch(FancyArrowPatch((x-dx/2,y),(x+dx/2,y),arrowstyle="-|>",mutation_scale=15,lw=2.2,color=GREEN,zorder=4))
    text(8.7,6.68,r"$I$ = "+adaptive(float(m["i"]))+" mA",color=GREEN,size=9)
    text(6.,.38,"Positive Stromrichtung: im Uhrzeigersinn.",size=9,color="#647784")

def draw(fig,U,R,C,t,mode,view,measure="half",reference=True):
    T=tau(R,C);end=TMAX*T;tt=np.linspace(0,end,401);m=model(U,R,C,t,mode);v=model(U,R,C,tt,mode)
    fig.clear();fig.set_facecolor("white")
    outer=fig.add_gridspec(1,2,left=.064,right=.977,top=.93,bottom=.10,width_ratios=[1,1.18],wspace=.25)
    left=outer[0,0].subgridspec(2,1,height_ratios=[1.05,1],hspace=.26)
    cax=fig.add_subplot(left[0]);circuit(cax,U,R,C,t,mode,m)
    tab=fig.add_subplot(left[1]);tab.axis("off");tab.set_title("Momentane Messwerte",loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=7)
    if view==VIEWS[2]:
        rows=[["$t$ / s",adaptive(t)],["$P_R$ / mW",adaptive(float(m["pr"]))],["$P_C$ / mW",adaptive(float(m["pc"]))],["$P_0$ / mW",adaptive(float(m["ps"]))],["$W_R$ / mJ",adaptive(float(m["wr"]))],["$W_C$ / mJ",adaptive(float(m["wc"]))],["$W_0$ / mJ",adaptive(float(m["ws"]))]]
        note=(r"$W_0 = W_C + W_R$" if mode=="charge" else r"$W_{C,0} = W_C + W_R$")
        if mode=="discharge":note+= "  |  "+r"$W_{C,0}$ = "+adaptive(float(m["w0"]))+" mJ"
    elif view==VIEWS[1]:
        target,exact=threshold(U,R,C,mode,measure);Cest=inferred_C(R,t,measure)
        rows=[["$t$ / s",adaptive(t)],["$U_C$ / V",fmt(float(m["uc"]),3)],[r"$U_{\mathrm{Ziel}}$ / V",fmt(target,3)],[r"$U_C-U_{\mathrm{Ziel}}$ / V",fmt(float(m["uc"])-target,3)],[r"$C_{\mathrm{mess}}$ / µF",fmt(Cest,2)]]
        if reference:rows+=[["$C$ / µF",fmt(C,1)],["$t_{1/2}$ / s" if measure=="half" else r"$\tau$ / s",adaptive(exact)]]
        note=r"$C_{\mathrm{mess}}=\frac{t}{R\,\ln 2}$" if measure=="half" else r"$C_{\mathrm{mess}}=\frac{t}{R}$"
    else:
        rows=[["$t$ / s",adaptive(t)],["$U_C$ / V",fmt(float(m["uc"]),3)],["$U_R$ / V",fmt(float(m["ur"]),3)],["$I$ / mA",adaptive(float(m["i"]))],["$Q$ / mC",adaptive(float(m["q"]))],[r"$\tau$ / s",adaptive(T)],["$t_{1/2}$ / s",adaptive(T*math.log(2))]]
        note=r"$\tau=RC$"+"    |    "+r"$t_{1/2}=\tau\ln 2$"
    table=tab.table(cellText=rows,colLabels=["Größe","Wert"],cellLoc="center",colWidths=[.55,.45],bbox=[0,.18,1,.80]);table.auto_set_font_size(False);table.set_fontsize(9)
    for (r,c),cell in table.get_celld().items():
        cell.set_edgecolor("#d8e0e5");cell.set_facecolor("#e6eff5" if r==0 else "#e6f4ec" if (view==VIEWS[1] and r==5) or (view==VIEWS[0] and r in (6,7)) else "#f5f7f8" if r%2==0 else "white")
        if r==0:cell.set_text_props(weight="bold",color=INK)
    tab.text(.5,.015,note,transform=tab.transAxes,ha="center",va="bottom",fontsize=10,color=INK)
    def graph(ax,title,unit,series,leg=False):
        ax.set_title(title,loc="left",fontweight="bold",fontsize=11,color=INK,pad=6)
        ax.set(xlim=(0,end),xlabel=r"$t$ / s",ylabel=unit)
        ax.grid(color="#dce3e8",lw=.7);ax.set_axisbelow(True);ax.spines[["top","right"]].set_visible(False)
        ax.axhline(0,color="#aab9c4",lw=.8);ax.tick_params(labelsize=8);ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(5))
        def tick(x,pos):
            return adaptive(x,0) if abs(x)<1 else f"{x:g}".replace(".",",")
        ax.xaxis.set_major_formatter(FuncFormatter(tick));ax.yaxis.set_major_formatter(FuncFormatter(tick))
        for key,label,c in series:
            ax.plot(tt,v[key],color=c,lw=2,label=label)
            ax.plot(t,m[key],"o",color=c,ms=4.8,zorder=5)
        ax.axvline(t,color="#657986",ls=":",lw=1.15,zorder=3)
        if leg:ax.legend(loc="best",fontsize=8,framealpha=.9,ncol=min(3,len(series)),handlelength=1.3,columnspacing=.8)
        return ax
    graphs=[]
    if view==VIEWS[0]:
        g=outer[0,1].subgridspec(3,1,hspace=.74)
        graphs=[graph(fig.add_subplot(g[0]),"Kondensatorspannung",r"$U_C$ / V",[("uc",r"$U_C$",BLUE)]),
                graph(fig.add_subplot(g[1]),"Stromstärke",r"$I$ / mA",[("i",r"$I$",ORANGE)]),
                graph(fig.add_subplot(g[2]),"Ladung",r"$Q$ / mC",[("q",r"$Q$",GREEN)])]
        if reference:
            for a in graphs:
                a.axvline(T,color=PURPLE,ls="--",lw=1);a.axvline(T*math.log(2),color="#a09680",ls="--",lw=1)
            for x,label,col in [(T,r"$\tau$",PURPLE),(T*math.log(2),r"$t_{1/2}$","#86785f")]:
                graphs[0].annotate(label,(x,.97),xycoords=("data","axes fraction"),xytext=(4 if x==T else -4,-1),textcoords="offset points",va="top",ha="left" if x==T else "right",fontsize=9,color=col,bbox=dict(fc="white",ec="none",pad=1))
    elif view==VIEWS[1]:
        g=outer[0,1].subgridspec(2,1,height_ratios=[3,1],hspace=.42)
        a=graph(fig.add_subplot(g[0]),"Kapazität grafisch bestimmen",r"$U_C$ / V",[("uc",r"$U_C$",BLUE)])
        target,exact=threshold(U,R,C,mode,measure)
        a.set_ylim(-.06*U,1.10*U);a.axhline(target,color=PURPLE,ls="--",lw=1.3)
        a.annotate(fmt(100*target/U,1).rstrip("0").rstrip(",")+" %",(end,target),xytext=(-4,6),textcoords="offset points",ha="right",color=PURPLE,fontsize=9,bbox=dict(fc="white",ec="none",pad=1))
        if reference:a.axvline(exact,color=PURPLE,ls="--",lw=1.3);a.plot(exact,target,"o",mfc="white",mec=PURPLE,mew=1.5,ms=7)
        graphs=[a]
        hint=fig.add_subplot(g[1]);hint.axis("off")
        hint.text(0,.92,"Messverfahren",fontsize=11,fontweight="bold",color=INK,va="top",transform=hint.transAxes)
        hint.text(0,.65,"1. Zeitmarke auf die Zielspannung einstellen.\n2. Kapazität aus Zeit und Widerstand berechnen.",fontsize=8.5,color=INK,va="top",transform=hint.transAxes,linespacing=1.5)
        hint.text(0,.12,r"$U_C = U_0$" + (" / 2" if measure=="half" else r"$(1-\mathrm{e}^{-1})$" if mode=="charge" else r"$\mathrm{e}^{-1}$"),fontsize=10,color=PURPLE,va="bottom",transform=hint.transAxes)
    else:
        g=outer[0,1].subgridspec(2,1,hspace=.47)
        a=graph(fig.add_subplot(g[0]),"Momentane Leistungen",r"$P$ / mW",[("pr",r"$P_R$",ORANGE),("pc",r"$P_C$",GREEN)]+([("ps",r"$P_0$",BLUE)] if mode=="charge" else []),True)
        tf=np.linspace(0,t,201);a.fill_between(tf,0,model(U,R,C,tf,mode)["pr"],color=ORANGE,alpha=.16,zorder=1)
        b=graph(fig.add_subplot(g[1]),"Energien",r"$W$ / mJ",[("wr",r"$W_R$",ORANGE),("wc",r"$W_C$",GREEN)]+([("ws",r"$W_0$",BLUE)] if mode=="charge" else []),True)
        if mode=="discharge":b.axhline(m["w0"],color="#647784",ls="--",lw=1)
        graphs=[a,b]
    return graphs

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.mathtext import math_to_image
    from matplotlib import rc_context
    from PIL import Image,ImageTk
    import io
    root=tk.Tk();root.title("Physik · Laden und Entladen eines Kondensators");root.geometry("1370x880");root.minsize(1000,720)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Laden und Entladen eines Kondensators",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Idealer RC-Kreis: zeitliche Verläufe, Kapazitätsbestimmung und Energiebilanz.").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=296,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(10,6.5),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    U,R,C,t=DEFAULT;mode=tk.StringVar(value="charge");view=tk.StringVar(value=VIEWS[0]);measure=tk.StringVar(value="half");reference=tk.BooleanVar(value=True);speed=tk.DoubleVar(value=1.)
    controls={};images=[];pending=None;graphs=[];drag=False;playing=False;last=0.;lastmode="charge";status=tk.StringVar()
    def photo(expression):
        b=io.BytesIO()
        with rc_context({"savefig.transparent":True}):math_to_image(expression,b,dpi=100,format="png",color=INK)
        b.seek(0);ph=ImageTk.PhotoImage(Image.open(b));images.append(ph);return ph
    def section(label):
        ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=label,font=("Arial",10,"bold")).pack(anchor="w")
    def schedule(*_):
        nonlocal pending
        if pending is None:pending=root.after_idle(redraw)
    def redraw():
        nonlocal pending,graphs
        pending=None
        if view.get()==VIEWS[1]:measureframe.pack(fill="x",before=refbutton)
        else:measureframe.pack_forget()
        refbutton.configure(text="Theoretische Lösung anzeigen" if view.get()==VIEWS[1] else "Zeitkonstante und Halbwertszeit anzeigen",state="disabled" if view.get()==VIEWS[2] else "normal")
        graphs=draw(fig,U,R,C,t,mode.get(),view.get(),measure.get(),reference.get());canvas.draw_idle()
        status.set("Zeitmarke im Diagramm anklicken oder ziehen. "+("Laden: Strom in positiver Bezugsrichtung." if mode.get()=="charge" else "Entladen: Strom entgegen der positiven Bezugsrichtung; Widerstandsleistung bleibt positiv.")+(" Schattierung: Energie im Widerstand als Fläche unter der Leistungskurve." if view.get()==VIEWS[2] else ""))
    def get(k):return dict(U=U,R=R,C=C,t=t)[k]
    def sync(k):
        v,s,slider,dig=controls[k]
        if k=="t":slider.configure(to=TMAX*tau(R,C));v.set(t);s.set(adaptive(t,3))
        else:v.set(get(k));s.set(fmt(get(k),dig))
    def stop():
        nonlocal playing
        playing=False;playbtn.configure(text="Start")
    def assign(k,val):
        nonlocal U,R,C,t
        frac=t/tau(R,C)
        if k=="U":U=val
        elif k=="R":R=val
        elif k=="C":C=val
        else:t=min(TMAX*tau(R,C),max(0,val))
        if k in ("R","C"):t=min(TMAX*tau(R,C),frac*tau(R,C))
        if k!="t":sync("t")
    def numeric(k,expr,lo,hi,step,dig):
        f=ttk.Frame(panel);f.pack(fill="x",pady=2);f.columnconfigure(0,weight=1)
        ttk.Label(f,image=photo(expr)).grid(row=0,column=0,sticky="w")
        v=tk.DoubleVar(value=get(k));s=tk.StringVar(value=adaptive(t) if k=="t" else fmt(get(k),dig))
        ent=ttk.Entry(f,textvariable=s,width=10,justify="right");ent.grid(row=0,column=1,sticky="e")
        slider=ttk.Scale(f,from_=lo,to=hi,variable=v);slider.grid(row=1,column=0,columnspan=2,sticky="ew")
        controls[k]=(v,s,slider,dig)
        def slide(z):
            stop();value=float(z);assign(k,value if k=="t" else round(value/step)*step);sync(k);schedule()
        def typed(event=None):
            value=parse(s.get(),lo,TMAX*tau(R,C) if k=="t" else hi)
            if value is not None:stop();assign(k,value if k=="t" else round(value,dig))
            sync(k);schedule()
        slider.configure(command=slide);ent.bind("<Return>",typed);ent.bind("<FocusOut>",typed)
    ttk.Label(panel,text="Vorgang",font=("Arial",11,"bold")).pack(anchor="w")
    def switch():
        nonlocal t,lastmode
        if mode.get()==lastmode:return
        lastmode=mode.get();stop();t=0.;sync("t");schedule()
    ttk.Radiobutton(panel,text="Laden (anfangs ungeladen)",variable=mode,value="charge",command=switch).pack(anchor="w")
    ttk.Radiobutton(panel,text="Entladen (anfangs geladen)",variable=mode,value="discharge",command=switch).pack(anchor="w")
    section("Physikalische Größen")
    numeric("U",r"$U_0\,/\,\mathrm{V}$",1,50,.5,1)
    numeric("R",r"$R\,/\,\mathrm{k\Omega}$",.5,100,.5,1)
    numeric("C",r"$C\,/\,\mathrm{\mu F}$",20,1000,10,1)
    section("Zeit")
    numeric("t",r"$t\,/\,\mathrm{s}$",0,TMAX*tau(R,C),.01,3)
    buttons=ttk.Frame(panel);buttons.pack(fill="x",pady=3)
    def toggle():
        nonlocal playing,t,last
        if playing:stop();return
        if t>=TMAX*tau(R,C):t=0.;sync("t")
        playing=True;last=time.monotonic();playbtn.configure(text="Pause");schedule()
    playbtn=ttk.Button(buttons,text="Start",command=toggle);playbtn.pack(side="left",expand=True,fill="x",padx=(0,2))
    def zero():
        nonlocal t
        stop();t=0.;sync("t");schedule()
    ttk.Button(buttons,text="Zeit zurücksetzen",command=zero).pack(side="left",expand=True,fill="x")
    sr=ttk.Frame(panel);sr.pack(fill="x");ttk.Label(sr,text="Tempo").pack(side="left")
    for s in (.5,1.,2.):ttk.Radiobutton(sr,text=fmt(s,1).rstrip("0").rstrip(",")+"×",variable=speed,value=s).pack(side="left",expand=True)
    ttk.Label(panel,text="1×: eine Zeitkonstante pro realer Sekunde.",wraplength=265,font=("Arial",9)).pack(anchor="w")
    section("Auswertung")
    for name in VIEWS:ttk.Radiobutton(panel,text=name,variable=view,value=name,command=schedule).pack(anchor="w")
    measureframe=ttk.Frame(panel)
    ttk.Label(measureframe,text="Messverfahren").pack(anchor="w")
    for m,label in [("half","Halbwertszeit"),("tau","Zeitkonstante")]:ttk.Radiobutton(measureframe,text=label,variable=measure,value=m,command=schedule).pack(anchor="w")
    refbutton=ttk.Checkbutton(panel,variable=reference,command=schedule);refbutton.pack(anchor="w")
    def reset():
        nonlocal U,R,C,t,lastmode
        stop();U,R,C,t=DEFAULT;mode.set("charge");lastmode="charge";view.set(VIEWS[0]);measure.set("half");reference.set(True);speed.set(1.)
        for k in controls:sync(k)
        schedule()
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=6)
    footer=ttk.Label(root,textvariable=status,justify="left",padding=(14,6),wraplength=1100);footer.grid(row=2,column=0,columnspan=2,sticky="ew")
    root.bind("<Configure>",lambda e:footer.configure(wraplength=max(400,root.winfo_width()-32)) if e.widget==root else None)
    def tick():
        nonlocal t,last
        if playing:
            now=time.monotonic();t=min(TMAX*tau(R,C),t+(now-last)*tau(R,C)*speed.get());last=now;sync("t");schedule()
            if t>=TMAX*tau(R,C):stop()
        root.after(100,tick)
    def move(e):
        nonlocal t
        if not drag or not graphs:return
        a=e.inaxes if e.inaxes in graphs else graphs[0];x=a.transData.inverted().transform((e.x,e.y))[0]
        t=min(TMAX*tau(R,C),max(0,float(x)));sync("t");schedule()
    def press(e):
        nonlocal drag
        if e.button==1 and e.inaxes in graphs:stop();drag=True;move(e)
    def release(e):
        nonlocal drag
        drag=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    schedule();root.after(100,tick);root.mainloop()

class Tests(unittest.TestCase):
    def test_initial(self):
        for mode in ("charge","discharge"):
            m=model(10,10,100,0,mode);self.assertEqual(m["uc"],0 if mode=="charge" else 10);self.assertEqual(m["i"],1 if mode=="charge" else -1);self.assertEqual(m["wr"],0)
    def test_random(self):
        rng=np.random.default_rng(17)
        for _ in range(400):
            U,R,C=rng.uniform([1,.5,20],[50,100,1000]);t=rng.uniform(0,6)*tau(R,C)
            for mode in ("charge","discharge"):
                m=model(U,R,C,t,mode)
                self.assertAlmostEqual(m["uc"]+m["ur"],U if mode=="charge" else 0,places=10)
                self.assertAlmostEqual(m["ps"],m["pc"]+m["pr"],places=9)
                self.assertAlmostEqual(m["ws"]+m["w0"],m["wc"]+m["wr"],places=9)
                self.assertGreaterEqual(m["pr"],0);self.assertGreaterEqual(m["wr"],0)
                self.assertAlmostEqual(m["q"],C*m["uc"]/1000,places=10)
    def test_threshold(self):
        for mode in ("charge","discharge"):
            for method in ("half","tau"):
                v,t0=threshold(10,10,100,mode,method);self.assertAlmostEqual(model(10,10,100,t0,mode)["uc"],v);self.assertAlmostEqual(inferred_C(10,t0,method),100)
    def test_integral(self):
        for mode in ("charge","discharge"):
            ts=np.linspace(0,6,50001);m=model(10,10,100,ts,mode);self.assertAlmostEqual(np.sum((m["pr"][1:]+m["pr"][:-1])/2*np.diff(ts)),m["wr"][-1],places=6)
    def test_derivative(self):
        for mode in ("charge","discharge"):
            m1=model(10,10,100,.999999,mode);m2=model(10,10,100,1.000001,mode);m=model(10,10,100,1,mode);self.assertAlmostEqual((m2["q"]-m1["q"])/2e-6,m["i"],places=7)
    def test_limits(self):
        for U,R,C in [(1,.5,20),(50,100,1000)]:
            t=100*tau(R,C)
            for mode in ("charge","discharge"):
                m=model(U,R,C,t,mode);self.assertAlmostEqual(m["i"],0);self.assertAlmostEqual(m["uc"],U if mode=="charge" else 0);self.assertAlmostEqual(m["wr"],.5*C*U*U/1000)
    def test_input(self):
        self.assertEqual(parse("1,5",0,10),1.5)
        for s in ["nan","inf","oops","11",""]:self.assertIsNone(parse(s,0,10))
        self.assertEqual(adaptive(1.0),"1");self.assertNotEqual(adaptive(.0001),"0")
    def test_draw(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for mode in ("charge","discharge"):
            for view in VIEWS:
                f=Figure(figsize=(9,6.4));FigureCanvasAgg(f);draw(f,10,10,100,1,mode,view);f.canvas.draw()
                draw(f,50,100,1000,600,mode,view,"tau",False);f.canvas.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()
