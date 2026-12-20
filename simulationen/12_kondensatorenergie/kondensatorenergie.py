#!/usr/bin/env python3
"""Energie im Kondensatorfeld – Kursstufe. Python 3, tkinter, numpy, matplotlib, Pillow.
Start: python kondensatorenergie.py; Selbsttest: python kondensatorenergie.py --test.
Ideales quasistatisches Modell mit seitlich eingeschobenem Dielektrikum.
"""
import math
import random
import sys
import unittest
from dataclasses import dataclass

import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter

EPS0=8.8541878128e-12
INK="#253946"; BLUE="#246da3"; RED="#ba3b42"; GREEN="#21815e"; ORANGE="#b97536"
DEFAULT=(100.,2.,4.,0.,300.) # cm², mm, relative permittivity, %, V

@dataclass(frozen=True)
class Field:
    A: float
    d: float
    er: float
    f: float
    C: float
    U: float
    Q: float
    W: float
    E: float
    w_air: float
    w_dielectric: float
    w_mean: float
    F_pull: float

def state(A_cm2,d_mm,er,fill_percent,*,U=None,Q=None):
    """SI results, except input A in cm², d in mm, fill in percent."""
    A=A_cm2*1e-4;d=d_mm*1e-3;f=fill_percent/100
    C=EPS0*A/d*(1+(er-1)*f)
    if (U is None)==(Q is None):raise ValueError("Exactly one of U, Q required")
    if U is None:U=Q/C
    else:Q=C*U
    W=.5*C*U**2;E=U/d
    wa=.5*EPS0*E**2;wd=er*wa
    F=.5*U**2*EPS0*(er-1)*math.sqrt(A)/d
    return Field(A,d,er,f,C,U,Q,W,E,wa,wd,(1-f)*wa+f*wd,F)

def compare(A,d,er,f,U0,d0,f0,constant):
    initial=state(A,d0,er,f0,U=U0)
    final=state(A,d,er,f,**({"U":U0} if constant=="U" else {"Q":initial.Q}))
    delta=final.W-initial.W
    source=U0*(final.Q-initial.Q) if constant=="U" else 0.
    mechanical=delta-source  # signed external work on system
    return initial,final,(delta,source,mechanical)

def fmt(x,digits=2):
    if abs(x)<.5*10**(-digits):x=0.
    return f"{x:.{digits}f}".replace(".",",")

def parse(s,lo,hi):
    try:x=float(s.strip().replace(",","."))
    except ValueError:return None
    return x if math.isfinite(x) and lo<=x<=hi else None

def draw(fig,params,mode,constant,d0,f0,show_density=True):
    A,d,er,f,U0=params
    initial,final,balance=compare(A,d,er,f,U0,d0,f0,constant)
    if mode=="charge":final=state(A,d,er,f,U=U0)
    fig.clear();fig.set_facecolor("white")
    gs=fig.add_gridspec(2,2,left=.064,right=.97,bottom=.115,top=.928,
                        width_ratios=[1,1.08],height_ratios=[1.05,1],wspace=.33,hspace=.57)
    ax=fig.add_subplot(gs[0,0]);uq=fig.add_subplot(gs[0,1]);tab=fig.add_subplot(gs[1,0]);energy=fig.add_subplot(gs[1,1])
    def title(a,s):a.set_title(s,loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=10)
    def grid(a):
        a.grid(color="#dce3e8",lw=.7);a.set_axisbelow(True)
        a.spines[["top","right"]].set_visible(False)
        a.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")))
        a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")))
        a.tick_params(labelsize=9)
    # Schematic not to scale: gap is exaggerated for readability.
    ax.set(xlim=(0,10),ylim=(0,6));ax.axis("off");title(ax,"Plattenkondensator")
    left,right=1.0,8.35
    gap=1.5+1.5*(d-.5)/9.5;bottom=2.8-gap/2;top=2.8+gap/2
    ax.add_patch(Rectangle((left,bottom-.13),right-left,.13,color=BLUE))
    ax.add_patch(Rectangle((left,top),right-left,.13,color=RED))
    width=(right-left)*f/100
    if width>0:
        ax.add_patch(Rectangle((left,bottom),width,gap,facecolor="#f4d8ac",edgecolor="#b97536",alpha=.85))
    if final.U>0:
        for x in np.linspace(left+.25,right-.25,11):
            ax.text(x,top+.25,"+",ha="center",va="center",color=RED,fontsize=11)
            ax.text(x,bottom-.28,"−",ha="center",va="center",color=BLUE,fontsize=11)
        for x in np.linspace(left+.45,right-.45,8):
            ax.annotate("",(x,bottom+.17),(x,top-.17),arrowprops=dict(arrowstyle="->",color=GREEN,lw=1.1))
    ax.annotate("",(8.9,top),(8.9,bottom),arrowprops=dict(arrowstyle="<->",color=INK,lw=1.3))
    ax.text(9.03,2.8,r"$d$",va="center",ha="left",fontsize=11)
    ax.text(4.65,5.4,r"$A$ = "+fmt(A,0)+" cm²  |  "+r"$d$ = "+fmt(d,1)+" mm",ha="center",fontsize=10,color=INK)
    ax.text(4.65,.43,"Einfüllfaktor: "+fmt(f,0)+" %  |  "+r"$\varepsilon_{\mathrm{r}}$ = "+fmt(er,1),ha="center",fontsize=10,color=INK)
    if f>0:ax.text(left+width/2,2.8,r"$\varepsilon_{\mathrm{r}}$",ha="center",va="center",color=INK,fontsize=10,bbox=dict(facecolor="#f4d8ac",edgecolor="none",pad=2))
    if f<100:ax.text(left+width+(right-left-width)/2,2.8,"Luft",ha="center",va="center",color=INK,fontsize=9,bbox=dict(facecolor="white",edgecolor="none",pad=1))
    # Charge-voltage relationship: x = Q, y = U; area in nC*V -> nJ.
    title(uq,"Spannung und Ladung");grid(uq)
    q=final.Q*1e9;u=final.U
    q0=initial.Q*1e9;u0=initial.U
    maxq=max(q,q0 if mode=="change" else 0,1.)*1.25
    maxu=max(u,u0 if mode=="change" else 0,1.)*1.25
    if u==0 and (mode=="charge" or u0==0):
        maxu=100.;maxq=final.C*maxu*1e9
    x=np.linspace(0,maxq,150);y=x*1e-9/final.C
    uq.plot(x,y,color=BLUE,lw=2,label="Aktuell")
    uq.fill_between([0,q],[0,u],color=BLUE,alpha=.19)
    uq.plot([q,q],[0,u],color=BLUE,ls=":",lw=1);uq.plot([0,q],[u,u],color=BLUE,ls=":",lw=1);uq.plot(q,u,"o",color=RED,ms=5,zorder=4)
    if mode=="change":
        uq.plot(x,x*1e-9/initial.C,color="#89969e",lw=1.5,ls="--",label="Ausgangszustand")
        uq.plot(q0,u0,"o",mfc="white",mec="#89969e",ms=5);uq.legend(loc="upper left",fontsize=8)
    uq.set(xlim=(0,maxq),ylim=(0,maxu),xlabel=r"$Q$ / nC",ylabel=r"$U$ / V")
    uq.text(.96,.055,r"$W_{\mathrm{el}}=\frac{1}{2}QU$ = "+fmt(final.W*1e6)+" µJ",transform=uq.transAxes,ha="right",va="bottom",fontsize=10,bbox=dict(facecolor="white",edgecolor="#dce3e8",pad=3))
    # Measurement table with explicit units and the initial state when comparing.
    title(tab,"Physikalische Größen");tab.axis("off")
    quantities=[(r"$C$ / pF",1e12,"C"),(r"$U$ / V",1,"U"),(r"$Q$ / nC",1e9,"Q"),(r"$W_{\mathrm{el}}$ / µJ",1e6,"W"),(r"$E$ / kV/m",1e-3,"E")]
    if show_density:quantities += [(r"$w_{\mathrm{Luft}}$ / J/m³",1,"w_air"),(r"$w_{\mathrm{Diel}}$ / J/m³",1,"w_dielectric"),(r"$\overline{w}$ / J/m³",1,"w_mean")]
    rows=[]
    for name,scale,attr in quantities:
        def value(m):
            if attr=="w_air" and m.f>=1:return "–"
            if attr=="w_dielectric" and (m.f<=0):return "–"
            v=getattr(m,attr)*scale
            return fmt(v,1 if abs(v)>=10000 else 2)
        rows.append([name,value(initial),value(final)] if mode=="change" else [name,value(final)])
    cols=["Größe","Ausgang","Aktuell"] if mode=="change" else ["Größe","Aktuell"]
    t=tab.table(cellText=rows,colLabels=cols,cellLoc="center",colWidths=[.40,.30,.30] if mode=="change" else [.6,.4],bbox=[0,.10 if show_density else .03,1,.90 if show_density else .97])
    t.auto_set_font_size(False);t.set_fontsize(9)
    for (r,c),cell in t.get_celld().items():
        cell.set_edgecolor("#d8e0e5");cell.set_facecolor("#e6eff5" if r==0 else "#e6f4ec" if r==4 else "#f5f7f8" if r%2==0 else "white")
        if r==0:cell.set_text_props(weight="bold",color=INK)
    if show_density:
        tab.text(.5,-.025,r"$w=\frac{1}{2}\varepsilon E^2$  |  $W_{\mathrm{el}}=\overline{w}Ad$",transform=tab.transAxes,ha="center",va="bottom",fontsize=9,color=INK)
    if mode=="charge":
        title(energy,"Energie-Spannungs-Diagramm");grid(energy)
        xmax=max(U0,100.)*1.25;xx=np.linspace(0,xmax,200);yy=.5*final.C*xx**2*1e6
        energy.plot(xx,yy,color=GREEN,lw=2);energy.plot(U0,final.W*1e6,"o",color=RED,ms=5)
        energy.set(xlim=(0,xmax),ylim=(0,max(yy)*1.1),xlabel=r"$U$ / V",ylabel=r"$W_{\mathrm{el}}$ / µJ")
        energy.text(.04,.92,r"$W_{\mathrm{el}}=\frac{1}{2}CU^2$",transform=energy.transAxes,va="top",fontsize=11,color=INK)
    else:
        title(energy,"Energiebilanz");grid(energy)
        vals=np.array(balance)*1e6;colors=[BLUE,GREEN,ORANGE]
        bars=energy.bar(range(3),vals,color=colors,width=.52);energy.axhline(0,color=INK,lw=1)
        energy.set_xticks(range(3),[r"$\Delta W_{\mathrm{el}}$",r"$W_{\mathrm{Quelle}}$",r"$W_{\mathrm{mech,ext}}$"])
        energy.set_ylabel("Energie / µJ");h=max(np.max(np.abs(vals)),.05);energy.set_ylim(min(0,min(vals))-.27*h,max(0,max(vals))+.27*h)
        for i,v in enumerate(vals):energy.annotate(fmt(v), (i,v),xytext=(0,4 if v>=0 else -4),textcoords="offset points",ha="center",va="bottom" if v>=0 else "top",fontsize=9)
    return initial,final,balance

def parameter_locked(mode,captured,voltage,index):
    """Geometry while charged; fixed A, material and initial voltage after reference capture."""
    if mode=="charge":return voltage>0 and index<4
    return captured and index in (0,2,4)

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.mathtext import math_to_image
    from PIL import Image,ImageTk,ImageChops
    import io
    root=tk.Tk();root.title("Physik · Energie im Kondensatorfeld");root.geometry("1330x850");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Energie im Kondensatorfeld",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Fläche unter der Ladekurve, Energiedichte und Energiebilanz bei verändertem Kondensator.").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=267,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(9,6),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    mode=tk.StringVar(value="charge");constant=tk.StringVar(value="U");density=tk.BooleanVar(value=True)
    reference=tk.StringVar();status=tk.StringVar();mode_note=tk.StringVar();d0=DEFAULT[1];f0=DEFAULT[3];controls=[];images=[];pending=None;captured=False;widgets=[];previous_mode="charge"
    def ml(parent,expression):
        b=io.BytesIO();math_to_image(expression,b,dpi=100,format="png",color=INK);b.seek(0)
        im=Image.open(b).convert("RGBA");alpha=ImageChops.invert(im.convert("RGB").convert("L")).point(lambda v:min(255,round(v*255/205)))
        image=Image.new("RGBA",im.size,INK);image.putalpha(ImageChops.multiply(alpha,im.getchannel("A")))
        ph=ImageTk.PhotoImage(image);images.append(ph);return ttk.Label(parent,image=ph)
    def schedule(*_):
        nonlocal pending
        if pending is not None:root.after_cancel(pending)
        pending=root.after_idle(redraw)
    def update_controls():
        ischange=mode.get()=="change"
        v=controls[4][1].get()
        for idx,(entry,slider) in enumerate(widgets):
            enabled=not parameter_locked(mode.get(),captured,v,idx)
            entry.configure(state="normal" if enabled else "disabled")
            slider.configure(state="normal" if enabled else "disabled")
        if ischange:
            if not conditions_frame.winfo_manager():conditions_frame.pack(fill="x",before=separator,pady=(4,0))
            discharge_btn.pack_forget()
            if not ref_frame.winfo_manager():ref_frame.pack(fill="x",before=density_btn,pady=(2,0))
        else:
            conditions_frame.pack_forget();ref_frame.pack_forget()
            if not discharge_btn.winfo_manager():discharge_btn.pack(fill="x",before=density_btn,pady=(2,5))
        refbtn.configure(text="Neuen Ausgangszustand festlegen" if captured else "Ausgangszustand übernehmen",state="normal" if captured or v>0 else "disabled")
        discharge_btn.configure(state="normal" if v>0 else "disabled")
    def redraw():
        nonlocal pending
        pending=None
        params=[v.get() for _,v,_,_,_,_ in controls]
        ischange=mode.get()=="change"
        rd,rf=(d0,f0) if captured else (params[1],params[3])
        i,m,b=draw(fig,params,mode.get(),constant.get(),rd,rf,density.get())
        update_controls()
        reference.set(("Ausgang: d = "+fmt(d0,1)+" mm; Füllung = "+fmt(f0,0)+" %") if captured else "Noch kein Ausgangszustand festgelegt.")
        if ischange:
            mode_note.set("Plattenabstand und Einfüllfaktor verändern. Fläche, Material und Ausgangsspannung sind festgelegt." if captured else "Geometrie, Material und eine positive Ausgangsspannung einstellen; dann Ausgangszustand übernehmen.")
        else:
            mode_note.set("Kondensator über den Spannungsregler laden. Kapazitätsparameter sind gesperrt." if params[4]>0 else "Kapazität festlegen, anschließend Spannung erhöhen. Bei U = 0 sind die Kapazitätsparameter frei.")
        if ischange:
            msg="Änderung der Feldenergie = Quellenarbeit + äußere mechanische Arbeit. Positive Arbeit bedeutet Energiezufuhr, negative Arbeit Energieabgabe."
            if 0<m.f<1:msg+="  |  Idealisierte Einzugskraft: "+fmt(m.F_pull*1e6)+" µN (quadratische Platten)."
        else:msg="Die Fläche unter U(Q) entspricht der gespeicherten Energie. Das gilt für quasistatisches Aufladen – nicht für die gesamte Energieabgabe einer konstanten Spannungsquelle beim RC-Laden."
        status.set(msg);canvas.draw_idle()
    def switch_mode():
        nonlocal captured,previous_mode
        if mode.get()==previous_mode:return
        previous_mode=mode.get();captured=False
        if mode.get()=="charge":
            controls[4][1].set(0);controls[4][2].set(fmt(0,0))
        update_controls();schedule()
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w")
    for value,label in [("charge","Herleitung der Energiegleichung"),("change","Energieänderung bei\nveränderter Kapazität")]:
        ttk.Radiobutton(panel,text=label,variable=mode,value=value,command=switch_mode).pack(anchor="w",pady=2)
    conditions_frame=ttk.Frame(panel);conditions_frame.pack(fill="x",pady=(4,0))
    conditions=ttk.Label(conditions_frame,text="Randbedingung",font=("Arial",10,"bold"));conditions.pack(anchor="w",pady=(7,2))
    condition_buttons=[]
    for value,expr in [("U","U konstant (Quelle angeschlossen)"),("Q","Q konstant (isoliert)")]:
        b=ttk.Radiobutton(conditions_frame,text=expr,variable=constant,value=value,command=schedule)
        b.pack(anchor="w",pady=1);condition_buttons.append(b)
    separator=ttk.Separator(panel);separator.pack(fill="x",pady=7)
    def numeric(expr,lo,hi,initial,step,digits):
        f=ttk.Frame(panel);f.pack(fill="x",pady=2);f.columnconfigure(0,weight=1)
        ml(f,expr).grid(row=0,column=0,sticky="w")
        v=tk.DoubleVar(value=initial);s=tk.StringVar(value=fmt(initial,digits))
        ent=ttk.Entry(f,textvariable=s,width=7,justify="right");ent.grid(row=0,column=1,sticky="e")
        slider=ttk.Scale(f,from_=lo,to=hi,variable=v);slider.grid(row=1,column=0,columnspan=2,sticky="ew")
        def slid(x):
            z=min(hi,max(lo,round(float(x)/step)*step));v.set(z);s.set(fmt(z,digits));update_controls();schedule()
        def typed(event=None):
            if ent.instate(["disabled"]):
                s.set(fmt(v.get(),digits));return
            z=parse(s.get(),lo,hi)
            if z is None:z=v.get()
            z=round(z,digits);v.set(z);s.set(fmt(z,digits));update_controls();schedule()
        slider.configure(command=slid);ent.bind("<Return>",typed);ent.bind("<FocusOut>",typed)
        controls.append((f,v,s,initial,step,digits));widgets.append((ent,slider))
    numeric(r"$A\,/\,\mathrm{cm^2}$",25,500,DEFAULT[0],5,0)
    numeric(r"$d\,/\,\mathrm{mm}$",.5,10,DEFAULT[1],.1,1)
    numeric(r"$\varepsilon_{\mathrm{r}}$",1,10,DEFAULT[2],.1,1)
    numeric(r"$f\,/\,\%$",0,100,DEFAULT[3],1,0)
    ttk.Label(panel,text="f: seitlicher Einfüllfaktor",font=("Arial",9)).pack(anchor="w")
    numeric(r"$U\,/\,\mathrm{V}$",0,1000,0,5,0)
    ttk.Label(panel,textvariable=mode_note,wraplength=232,font=("Arial",9)).pack(anchor="w",pady=(2,6))
    def setref():
        nonlocal d0,f0,captured
        if captured:captured=False
        else:
            d0=controls[1][1].get();f0=controls[3][1].get();captured=True
        update_controls();schedule()
    def discharge():
        controls[4][1].set(0);controls[4][2].set(fmt(0,0));update_controls();schedule()
    ref_frame=ttk.Frame(panel);ref_frame.pack(fill="x",pady=(2,0))
    refbtn=ttk.Button(ref_frame,text="Ausgangszustand übernehmen",command=setref);refbtn.pack(fill="x",pady=(2,0))
    ttk.Label(ref_frame,textvariable=reference,wraplength=232,font=("Arial",9)).pack(anchor="w",pady=(3,5))
    discharge_btn=ttk.Button(panel,text="Kondensator entladen",command=discharge)
    density_btn=ttk.Checkbutton(panel,text="Energiedichten anzeigen",variable=density,command=schedule);density_btn.pack(anchor="w")
    def reset():
        nonlocal d0,f0,captured,previous_mode
        captured=False;previous_mode="charge";mode.set("charge");constant.set("U");density.set(True);d0=DEFAULT[1];f0=DEFAULT[3]
        for _,v,s,initial,_,digits in controls:v.set(initial);s.set(fmt(initial,digits))
        update_controls();schedule()
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=7)
    footer=ttk.Label(root,textvariable=status,justify="left",padding=(14,6),wraplength=1100);footer.grid(row=2,column=0,columnspan=2,sticky="ew")
    root.bind("<Configure>",lambda e:footer.configure(wraplength=max(400,root.winfo_width()-32)) if e.widget==root else None)
    redraw();root.mainloop()

class Tests(unittest.TestCase):
    def test_reference(self):
        z=state(100,2,4,0,U=300);self.assertAlmostEqual(z.C,EPS0*.01/.002,places=18)
        self.assertAlmostEqual(z.W,.5*z.Q*z.U,places=15)
    def test_random(self):
        rng=random.Random(741)
        for _ in range(200):
            A=rng.uniform(25,500);d,d0=[rng.uniform(.5,10) for j in range(2)]
            er=rng.uniform(1,10);f,f0=[rng.uniform(0,100) for j in range(2)];u=rng.uniform(0,1000)
            for cond in ("U","Q"):
                i,m,b=compare(A,d,er,f,u,d0,f0,cond)
                self.assertAlmostEqual(m.W,m.w_mean*m.A*m.d,places=14)
                self.assertAlmostEqual(m.W,.5*m.Q*m.U,places=14)
                self.assertAlmostEqual(b[0],b[1]+b[2],places=14)
                if cond=="U":
                    self.assertAlmostEqual(m.U,i.U);self.assertAlmostEqual(b[1],2*b[0],places=14);self.assertAlmostEqual(b[2],-b[0],places=14)
                else:self.assertAlmostEqual(m.Q,i.Q,places=15);self.assertEqual(b[1],0);self.assertAlmostEqual(b[2],b[0],places=14)
    def test_zero(self):
        for cond in ("U","Q"):
            i,m,b=compare(100,4,10,100,0,2,0,cond);self.assertEqual(b,(0,0,0));self.assertEqual(m.W,0)
    def test_insertion_force(self):
        A,d,er,f,u=100,2,4,45,300;h=.001
        for cond in ("U","Q"):
            i,m,b=compare(A,d,er,f+h,u,d,f,cond)
            self.assertAlmostEqual(-b[2]/(h/100*math.sqrt(i.A)),i.F_pull,delta=i.F_pull*1e-4)
    def test_limits(self):
        base=state(100,2,4,0,U=100);full=state(100,2,4,100,U=100)
        self.assertAlmostEqual(full.C/base.C,4);self.assertAlmostEqual(full.W/base.W,4)
        self.assertAlmostEqual(state(100,2,1,100,U=100).C,base.C,places=18)
    def test_input(self):
        for s in ("nan","inf","oops","101",""):self.assertIsNone(parse(s,0,100))
        self.assertEqual(parse("3,5",0,100),3.5)
    def test_parameter_lock(self):
        for i in range(5):
            self.assertFalse(parameter_locked("charge",False,0,i))
            self.assertEqual(parameter_locked("charge",False,300,i),i<4)
            self.assertFalse(parameter_locked("change",False,300,i))
            self.assertEqual(parameter_locked("change",True,300,i),i in (0,2,4))
    def test_graph(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for mode in ("charge","change"):
            for cond in ("U","Q"):
                fig=Figure(figsize=(7.1,5.2));FigureCanvasAgg(fig)
                draw(fig,(500,0.5,10,100,1000),mode,cond,10,0);fig.canvas.draw()
                draw(fig,DEFAULT,mode,cond,2,0);fig.canvas.draw()

if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()

