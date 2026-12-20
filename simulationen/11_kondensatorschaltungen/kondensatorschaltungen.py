#!/usr/bin/env python3
"""Kondensatorschaltungen – Kursstufe. Start: python kondensatorschaltungen.py
Selbsttest: python kondensatorschaltungen.py --test
Benötigt Python 3, tkinter, matplotlib, numpy und Pillow.
"""
import math
import random
import sys
import unittest

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter

MODES = ("Reihenschaltung", "Parallelschaltung",
         "Reihe mit Parallelgruppe", "Parallel mit Reihengruppe")
BLUE, RED, GREEN, INK = "#246da3", "#ba3b42", "#21815e", "#253946"

def fmt(x, digits=2):
    return f"{x:.{digits}f}".replace(".", ",")

def topology(mode, n):
    if mode == 0: return ("S", *range(n))
    if mode == 1: return ("P", *range(n))
    if mode == 2: return ("S", 0, ("P", *range(1, n)))
    return ("P", 0, ("S", *range(1, n)))

def capacity(tree, c):
    if isinstance(tree, int): return c[tree]
    vals = [capacity(t, c) for t in tree[1:]]
    return sum(vals) if tree[0] == "P" else 1 / sum(1/v for v in vals)

def solve(tree, c, u):
    """µF, V, µC; each leaf oriented from high to low potential."""
    res = {}
    def descend(t, high, low):
        if isinstance(t, int):
            res[t] = (high-low, c[t]*(high-low), high, low)
            return
        if t[0] == "P":
            for ch in t[1:]: descend(ch, high, low)
        else:
            q = capacity(t, c)*(high-low)
            for ch in t[1:]:
                v = q/capacity(ch, c)
                descend(ch, high, high-v)
                high -= v
    descend(tree, u, 0)
    return capacity(tree,c),res

def formula(tree):
    if isinstance(tree,int): return rf"C_{{{tree+1}}}"
    if tree[0]=="P": return "+".join(formula(t) for t in tree[1:])
    return r"\left("+"+".join(r"\frac{1}{"+formula(t)+"}" for t in tree[1:])+r"\right)^{-1}"

def draw(fig, mode, n, c, u, show_charges=True, quantity="Q", hidden=False):
    fig.clear()
    fig.set_facecolor("white")
    gs=fig.add_gridspec(2,2,width_ratios=[1.15,1],height_ratios=[1.1,1],
                        left=.035,right=.975,bottom=.085,top=.93,wspace=.22,hspace=.40)
    ax=fig.add_subplot(gs[0,0]); eq=fig.add_subplot(gs[0,1])
    tab=fig.add_subplot(gs[1,0]); bar=fig.add_subplot(gs[1,1])
    tree=topology(mode,n); cg,values=solve(tree,c,u); qg=cg*u
    def title(a,s):
        a.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=12)
    def line(a,x1,y1,x2,y2,**kw):
        a.plot([x1,x2],[y1,y2],color=kw.pop("color",INK),lw=kw.pop("lw",1.8),solid_capstyle="round",**kw)
    def text(a,x,y,s,**kw): a.text(x,y,s,ha=kw.pop("ha","center"),va=kw.pop("va","center"),color=kw.pop("color",INK),fontsize=kw.pop("fontsize",10),**kw)
    def node(a,x,y): a.plot(x,y,"o",ms=4,color=INK)
    def point_units(a):
        # Schaltzeichen behalten bei unterschiedlichen Fensterformaten ihre Proportionen.
        box=a.get_window_extent()
        return (a.get_xlim()[1]-a.get_xlim()[0])/box.width*fig.dpi/72, (a.get_ylim()[1]-a.get_ylim()[0])/box.height*fig.dpi/72
    def annotation(a,x,y,label,dx,dy,**kw):
        a.annotate(label,(x,y),xytext=(dx,dy),textcoords="offset points",
                   ha=kw.pop("ha","center"),va=kw.pop("va","center"),
                   fontsize=kw.pop("fontsize",9.5),color=kw.pop("color",INK),**kw)
    def cap(a,x,y,i=None,label=None,charges=False,compact=False,parallel=False):
        px,py=point_units(a)
        gap=3.0*px
        for dx in [-gap,gap]: line(a,x+dx,y-8*py,x+dx,y+8*py,lw=2.2)
        if label is None:
            label=rf"$C_{{{i+1}}}$"+("\n" if compact else " = ")+fmt(c[i],1)+" µF"
        if parallel:
            # Beschriftung seitlich über der Leitung: keine Kollision mit der Nachbarzeile.
            annotation(a,x,y,label,22,4,ha="left",va="bottom",fontsize=9)
        else:
            annotation(a,x,y,label,0,13,va="bottom",fontsize=9,linespacing=1.15)
        if charges and u>0 and not hidden:
            annotation(a,x,y,"+",-12,5,color=RED,fontsize=11,fontweight="bold")
            annotation(a,x,y,"−",12,5,color=BLUE,fontsize=11,fontweight="bold")
    def branch(a,x0,x1,y,ids,parallel=False):
        xs=[x0+(x1-x0)*(j+(.34 if parallel else .5))/len(ids) for j in range(len(ids))]
        gap=3.0*point_units(a)[0]
        prev=x0
        for x,i in zip(xs,ids):
            line(a,prev,y,x-gap,y)
            cap(a,x,y,i,charges=show_charges,compact=len(ids)>=2,parallel=parallel)
            prev=x+gap
        line(a,prev,y,x1,y)
    def group(a,x0,x1,ys,ids):
        for y,i in zip(ys,ids): branch(a,x0,x1,y,[i],parallel=True)
        line(a,x0,min(ys),x0,max(ys)); line(a,x1,min(ys),x1,max(ys))
        for y in ys: node(a,x0,y); node(a,x1,y)
    def source(a,l,r,y,side_label=False):
        x=(l+r)/2
        px,py=point_units(a);gap=3.0*px
        line(a,l,y,x-gap,y);line(a,x+gap,y,r,y)
        line(a,x-gap,y-9*py,x-gap,y+9*py,lw=2.5)
        line(a,x+gap,y-4.5*py,x+gap,y+4.5*py,lw=2.5)
        annotation(a,x,y,"+",-13,5,color=RED,fontsize=11,fontweight="bold")
        annotation(a,x,y,"−",13,5,color=BLUE,fontsize=11,fontweight="bold")
        annotation(a,x,y,rf"$U$ = {fmt(u,1)} V",22 if side_label else 0,-8 if side_label else -13,va="top",ha="left" if side_label else "center")
    ax.set(xlim=(0,10),ylim=(0,6)); ax.axis("off");title(ax,"Schaltung")
    l,r=0.65,9.35; bottom=1.02
    source(ax,l,r,bottom)
    if mode==0:
        y=3.7;branch(ax,l,r,y,list(range(n)));line(ax,l,bottom,l,y);line(ax,r,bottom,r,y)
    elif mode==1:
        ys=np.linspace(5.05,2.02,n); group(ax,l,r,ys,list(range(n)));line(ax,l,bottom,l,min(ys));line(ax,r,bottom,r,min(ys))
    elif mode==2:
        mid=4.0; ys=np.linspace(5.0,2.55,n-1); y=float(np.mean(ys))
        branch(ax,l,mid,y,[0]);group(ax,mid,r,ys,list(range(1,n)))
        node(ax,mid,y);line(ax,l,bottom,l,y);line(ax,r,bottom,r,min(ys))
    else:
        branch(ax,l,r,5.0,[0]);branch(ax,l,r,2.65,list(range(1,n)));line(ax,l,bottom,l,5);line(ax,r,bottom,r,5)
        for x in [l,r]: node(ax,x,2.65)
    eq.set(xlim=(0,10),ylim=(0,6));eq.axis("off");title(eq,"Ersatzschaltung")
    el,er=2,8;ey=4.75;sy=3.40
    gap=3.0*point_units(eq)[0]
    line(eq,el,ey,5-gap,ey);line(eq,5+gap,ey,er,ey);line(eq,el,sy,el,ey);line(eq,er,sy,er,ey)
    cap(eq,5,ey,label=r"$C_{\mathrm{ges}}$"+(" = ?" if hidden else " = "+fmt(cg)+" µF"))
    source(eq,el,er,sy,side_label=True)
    if mode in (0,1):
        text(eq,5,1.62,r"$C_{\mathrm{ges}}="+formula(tree)+"$",fontsize=12)
    else:
        g=tree[2]
        text(eq,5,2.1,r"$C_{\mathrm{G}}="+formula(g)+"$",fontsize=10.5)
        text(eq,5,1.14,(r"$C_{\mathrm{ges}}=\frac{C_1 C_{\mathrm{G}}}{C_1+C_{\mathrm{G}}}$" if mode==2 else r"$C_{\mathrm{ges}}=C_1+C_{\mathrm{G}}$"),fontsize=11)
    text(eq,5,.18,r"$Q_{\mathrm{ges}}=C_{\mathrm{ges}}\cdot U$"+(" = ?" if hidden else " = "+fmt(qg)+" µC"),fontsize=10.5)
    tab.axis("off");title(tab,"Werte der Kondensatoren")
    rows=[[rf"$C_{{{i+1}}}$",fmt(c[i]),"?" if hidden else fmt(values[i][0]),"?" if hidden else fmt(values[i][1])] for i in range(n)]
    rows.append(["Gesamt","?" if hidden else fmt(cg),fmt(u),"?" if hidden else fmt(qg)])
    t=tab.table(cellText=rows,colLabels=["Bauteil","$C$ / µF","$U$ / V","$Q$ / µC"],cellLoc="center",colLoc="center",bbox=[0,.17,.94,.80],colWidths=[.25]*4)
    t.auto_set_font_size(False);t.set_fontsize(10)
    for (row,col),cell in t.get_celld().items():
        cell.set_edgecolor("#d8e0e5")
        if row==0: cell.set_facecolor("#e6eff5");cell.set_text_props(weight="bold",color=INK)
        elif row==n+1: cell.set_facecolor("#e6f4ec");cell.set_text_props(weight="bold",color=INK)
        else: cell.set_facecolor("white" if row%2 else "#f5f7f8")
    text(tab,.0,.06,"Gesamtladung: Ladungsbetrag am Anschluss",ha="left",fontsize=9,transform=tab.transAxes)
    title(bar,"Vergleich: "+{"C":"Kapazitäten","U":"Spannungen","Q":"Ladungsbeträge"}[quantity])
    vals={"C":c[:n],"U":[values[i][0] for i in range(n)],"Q":[values[i][1] for i in range(n)]}[quantity]
    total={"C":cg,"U":u,"Q":qg}[quantity]
    bar.set_xticks(range(n),[rf"$C_{{{i+1}}}$" for i in range(n)])
    bar.set_ylabel({"C":"$C$ / µF","U":"$U$ / V","Q":"$Q$ / µC"}[quantity],labelpad=2)
    bar.yaxis.set_major_formatter(FuncFormatter(lambda x,pos: f"{x:g}".replace(".",",")))
    bar.grid(axis="y",color="#dce3e8",lw=.7);bar.set_axisbelow(True)
    bar.spines[["top","right"]].set_visible(False)
    if hidden: bar.text(.5,.5,"Im Übungsmodus ausgeblendet",transform=bar.transAxes,ha="center",color=INK);bar.set_ylim(0,1);bar.set_yticks([])
    else:
        h=max([total,*vals,1e-9])
        bars=bar.bar(range(n),vals,color=BLUE,width=.55)
        bar.set_ylim(0,h*1.6);bar.bar_label(bars,labels=[fmt(v) for v in vals],padding=3,fontsize=8.5)
        bar.axhline(total,color=GREEN,ls="--",lw=1.5,label={"C":r"$C_{\mathrm{ges}}$","U":r"$U_{\mathrm{ges}}$","Q":r"$Q_{\mathrm{ges}}$"}[quantity]+" = "+fmt(total))
        bar.legend(loc="upper right",fontsize=9)
    return cg,values

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title("Physik · Kondensatorschaltungen")
    root.geometry("1320x830");root.minsize(1000,680)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(16,10));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Reihen- und Parallelschaltung von Kondensatoren",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Idealisierte, anfangs ungeladene Kondensatoren im elektrostatischen Gleichgewicht.").pack(anchor="w")
    sidebar=ttk.Frame(root);sidebar.grid(row=1,column=0,sticky="nsew")
    sidebar.rowconfigure(0,weight=1);sidebar.columnconfigure(0,weight=1)
    scroll=tk.Canvas(sidebar,width=264,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0")
    scrollbar=ttk.Scrollbar(sidebar,orient="vertical",command=scroll.yview)
    scroll.configure(yscrollcommand=scrollbar.set);scroll.grid(row=0,column=0,sticky="nsew");scrollbar.grid(row=0,column=1,sticky="ns")
    panel=ttk.Frame(scroll,padding=(14,6));window=scroll.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:scroll.configure(scrollregion=scroll.bbox("all")))
    scroll.bind("<Configure>",lambda e:scroll.itemconfigure(window,width=e.width))
    def wheel(e): scroll.yview_scroll(-1 if e.delta>0 else 1,"units")
    sidebar.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",wheel))
    sidebar.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    from matplotlib.mathtext import math_to_image
    from PIL import Image,ImageTk
    import io
    label_images=[]
    def math_label(parent, expression):
        buf=io.BytesIO();math_to_image(expression,buf,dpi=100,format="png",color=INK)
        buf.seek(0);im=Image.open(buf).convert("RGBA")
        # math_to_image zeichnet auf weiß; Weiß in eine Alphamaske umwandeln.
        from PIL import ImageChops
        rgb=im.convert("RGB")
        alpha=ImageChops.invert(rgb.convert("L")).point(lambda v:min(255,round(v*255/205)))
        ink=Image.new("RGBA",im.size,INK);ink.putalpha(alpha);im=ink
        photo=ImageTk.PhotoImage(im);label_images.append(photo)
        return ttk.Label(parent,image=photo)
    fig=Figure(figsize=(9,6),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root)
    canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    mode=tk.StringVar(value=MODES[0]); n=tk.IntVar(value=3); kind=tk.StringVar(value="Q")
    charge=tk.BooleanVar(value=True); practice=tk.BooleanVar(value=False); answer=tk.StringVar()
    result=tk.StringVar(); question=tk.StringVar(); status=tk.StringVar()
    controls=[]; task=None; revealed=False; pending=None
    def numeric(label,lo,hi,initial):
        f=ttk.Frame(panel);f.pack(fill="x",pady=3)
        math_label(f,label).grid(row=0,column=0,sticky="w")
        value=tk.DoubleVar(value=initial); s=tk.StringVar(value=fmt(initial,1))
        entry=ttk.Entry(f,textvariable=s,width=7,justify="right");entry.grid(row=0,column=1,sticky="e")
        scale=ttk.Scale(f,from_=lo,to=hi,variable=value,length=206);scale.grid(row=1,column=0,columnspan=2,sticky="ew")
        def slid(v):
            x=round(float(v),1);value.set(x);s.set(fmt(x,1));change()
        def typed(event=None):
            try:
                x=float(s.get().replace(",","."))
                if not math.isfinite(x) or not lo<=x<=hi: raise ValueError
            except ValueError:
                s.set(fmt(value.get(),1));return
            value.set(round(x,1));s.set(fmt(value.get(),1));change()
        scale.configure(command=slid);entry.bind("<Return>",typed);entry.bind("<FocusOut>",typed)
        controls.append((f,value,s,initial))
    def change(*_):
        nonlocal task,revealed,pending
        task=None;revealed=False;answer.set("");result.set("")
        if pending: root.after_cancel(pending)
        pending=root.after_idle(redraw)
    def redraw():
        nonlocal pending,task
        pending=None
        m=MODES.index(mode.get()); min_n=3 if m>=2 else 2
        if n.get()<min_n:n.set(min_n)
        for i,b in enumerate(count_buttons,2): b.configure(state="normal" if i>=min_n else "disabled")
        for i,(f,_,_,__) in enumerate(controls):
            if i==0 or i<=n.get(): f.pack(fill="x",pady=3,before=separator)
            else:f.pack_forget()
        vals=[x[1].get() for x in controls];u=vals[0];c=vals[1:1+n.get()]
        cg,v=draw(fig,m,n.get(),c,u,charge.get(),kind.get(),practice.get() and not revealed)
        if practice.get():
            if task is None:
                idx=random.randrange(n.get())
                task=random.choice([("Ersatzkapazität in µF",cg),(f"Teilspannung an Kondensator {idx+1} in V",v[idx][0]),(f"Ladungsbetrag am Kondensator {idx+1} in µC",v[idx][1])])
            question.set("Gesucht: "+task[0]); exercise.pack(fill="x",pady=5)
        else:exercise.pack_forget()
        status.set(("Reihe: gleiche Ladungsbeträge, Spannungen addieren sich.\n"
                    "Parallel: gleiche Spannung, Ladungsbeträge addieren sich.\n"
                    "Bei Widerständen gelten die umgekehrten Ersatzregeln.") )
        canvas.draw_idle()
    ttk.Label(panel,text="Schaltungstyp",font=("Arial",11,"bold")).pack(anchor="w")
    combo=ttk.Combobox(panel,textvariable=mode,values=MODES,state="readonly",width=27);combo.pack(fill="x",pady=(4,9));combo.bind("<<ComboboxSelected>>",change)
    ttk.Label(panel,text="Anzahl Kondensatoren").pack(anchor="w")
    counts=ttk.Frame(panel);counts.pack(fill="x",pady=(2,6))
    count_buttons=[ttk.Radiobutton(counts,text=str(i),value=i,variable=n,command=change) for i in (2,3,4)]
    for b in count_buttons:b.pack(side="left",expand=True)
    numeric(r"$U\,/\,\mathrm{V}$",0,100,12)
    for i,initial in enumerate([10,20,30,40],1):numeric(rf"$C_{{{i}}}\,/\,\mathrm{{\mu F}}$",1,100,initial)
    separator=ttk.Separator(panel);separator.pack(fill="x",pady=7)
    ttk.Checkbutton(panel,text="Plattenladungen (+/−) anzeigen",variable=charge,command=redraw).pack(anchor="w")
    ttk.Label(panel,text="Diagramm").pack(anchor="w",pady=(8,0))
    kf=ttk.Frame(panel);kf.pack(fill="x")
    for k,l in [("C","Kapazität"),("U","Spannung"),("Q","Ladung")]:
        ttk.Radiobutton(kf,text=l,value=k,variable=kind,command=redraw).pack(anchor="w")
    ttk.Checkbutton(panel,text="Übungsmodus",variable=practice,command=change).pack(anchor="w",pady=(8,0))
    def newtask():
        mode.set(random.choice(MODES)); n.set(random.randint(3 if MODES.index(mode.get())>=2 else 2,4))
        for i,(_,v,s,_) in enumerate(controls):
            x=random.choice([6,12,18,24,36]) if i==0 else random.choice([5,10,15,20,30,40,60])
            v.set(x);s.set(fmt(x,1))
        change()
    def check():
        try:
            a=float(answer.get().replace(",","."))
            if not math.isfinite(a):raise ValueError
            result.set("Richtig!" if abs(a-task[1])<=max(.01,abs(task[1])*.005) else "Noch nicht richtig.")
        except (ValueError,TypeError):result.set("Bitte eine gültige Zahl eingeben.")
    def reveal():
        nonlocal revealed
        revealed=True;result.set("Lösung: "+fmt(task[1]));redraw()
    exercise=ttk.Frame(panel)
    ttk.Label(exercise,textvariable=question,wraplength=232).pack(anchor="w")
    ttk.Entry(exercise,textvariable=answer,width=15).pack(fill="x",pady=3)
    buttons=ttk.Frame(exercise);buttons.pack(fill="x")
    ttk.Button(buttons,text="Prüfen",command=check).pack(side="left")
    ttk.Button(buttons,text="Lösung",command=reveal).pack(side="right")
    ttk.Label(exercise,textvariable=result,wraplength=230).pack(anchor="w")
    ttk.Button(exercise,text="Neue Aufgabe",command=newtask).pack(fill="x")
    def reset():
        mode.set(MODES[0]);n.set(3);kind.set("Q");charge.set(True);practice.set(False)
        for _,v,s,initial in controls:v.set(initial);s.set(fmt(initial,1))
        change()
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=8)
    ttk.Label(root,textvariable=status,justify="left",padding=(16,5)).grid(row=2,column=0,columnspan=2,sticky="ew")
    resize_job=None
    def resize(event):
        nonlocal resize_job
        if resize_job is not None: root.after_cancel(resize_job)
        resize_job=root.after(90,resize_redraw)
    def resize_redraw():
        nonlocal resize_job
        resize_job=None
        redraw()
    canvas.mpl_connect("resize_event",resize)
    redraw();root.mainloop()

class Tests(unittest.TestCase):
    def test_examples(self):
        for m,expected in [(0,60/11),(1,60),(2,25/3),(3,22)]:
            cg,_=solve(topology(m,3),[10,20,30],12)
            self.assertAlmostEqual(cg,expected)
    def test_random(self):
        rng=random.Random(741)
        for m in range(4):
            for n in range(3 if m>=2 else 2,5):
                for _ in range(40):
                    c=[rng.uniform(1,100) for i in range(n)];u=rng.uniform(0,100)
                    t=topology(m,n);cg,v=solve(t,c,u)
                    self.assertAlmostEqual(sum(c[i]*v[i][0]**2 for i in range(n)),cg*u*u,places=7)
                    for i,(ui,qi,hi,lo) in v.items():
                        self.assertAlmostEqual(qi,c[i]*ui);self.assertAlmostEqual(hi-lo,ui)
                    q=cg*u
                    if m==0:
                        self.assertAlmostEqual(sum(x[0] for x in v.values()),u)
                        for x in v.values():self.assertAlmostEqual(x[1],q)
                    elif m==1:
                        self.assertAlmostEqual(sum(x[1] for x in v.values()),q)
                        for x in v.values():self.assertAlmostEqual(x[0],u)
                    elif m==2:
                        self.assertAlmostEqual(v[0][1],q);self.assertAlmostEqual(sum(v[i][1] for i in range(1,n)),q)
                    else:
                        self.assertAlmostEqual(v[0][0],u);self.assertAlmostEqual(v[0][1]+v[1][1],q)
    def test_zero(self):
        for m in range(4):
            _,v=solve(topology(m,3),[10,20,30],0)
            self.assertTrue(all(x[0]==x[1]==0 for x in v.values()))
    def test_draw(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for m in range(4):
            fig=Figure(figsize=(8,5.5));FigureCanvasAgg(fig)
            draw(fig,m,4,[10,20,30,40],12);fig.canvas.draw()
            draw(fig,m,3,[10,20,30,40],0,hidden=True);fig.canvas.draw()
    def test_fmt(self):self.assertEqual(fmt(2.5),"2,50")

if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

