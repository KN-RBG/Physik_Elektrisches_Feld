#!/usr/bin/env python3
"""Kondensatorkraft und Kirchhoffsche Spannungswaage – Kursstufe.
Start: python kondensatorkraft_spannungswaage.py
Selbsttest: python kondensatorkraft_spannungswaage.py --test
Python 3, tkinter, numpy, matplotlib, Pillow.
Ideale Luftplatten, quasistatische Nullwaage; keine realistische Hochspannungsanleitung.
"""
import math
import random
import sys
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, Polygon
from matplotlib.ticker import FuncFormatter

EPS0=8.8541878128e-12
G=9.81
INK="#253946"; BLUE="#246da3"; RED="#ba3b42"; GREEN="#21815e"; ORANGE="#b97536"
DEFAULT=(100.,2.,600.,10.,10.,0.)
PLOTS=("Spannung","Spannungsquadrat","Plattenabstand","Kehrwert des Abstandsquadrats","Plattenfläche")
RANGES=(100,1000,10000,40000)

def force(A_cm2,d_mm,U):
    A=A_cm2*1e-4;d=d_mm*1e-3
    return .5*EPS0*A*(U/d)**2

def inverse_voltage(A_cm2,d_mm,F):
    return d_mm*1e-3*math.sqrt(2*F/(EPS0*A_cm2*1e-4))

def balance(A,d,U,r_el_cm,r_g_cm,m_mg):
    """F in N; torques in N m; mass in mg; sign: left down positive."""
    F=force(A,d,U);Fg=m_mg*1e-6*G
    re=r_el_cm*.01;rg=r_g_cm*.01
    Mel=F*re;Mg=Fg*rg;required=Mel/(G*rg)*1e6
    F_meas=Fg*rg/re
    U_meas=inverse_voltage(A,d,F_meas)
    return F,Fg,Mel,Mg,required,F_meas,U_meas

def null_status(required,m_mg):
    delta=required-m_mg
    if abs(delta)<=.0500000001:return 0
    return 1 if delta>0 else -1

def fmt(x,digits=2):
    if abs(x)<.5*10**(-digits):x=0
    return f"{x:.{digits}f}".replace(".",",")

def parse(s,lo,hi):
    try:x=float(s.strip().replace(",","."))
    except ValueError:return None
    return x if math.isfinite(x) and lo<=x<=hi else None

def draw(fig,p,mode,plot,hidden=False,reveal=False,mrange=1000):
    A,d,U,re,rg,m=p
    F,Fg,Mel,Mg,required,Fm,Um=balance(A,d,U,re,rg,m)
    null=null_status(required,m)
    fig.clear();fig.set_facecolor("white")
    gs=fig.add_gridspec(2,2,left=.055,right=.97,bottom=.115,top=.93,
                        width_ratios=[1,1],height_ratios=[1.15,1],wspace=.33,hspace=.52)
    a=fig.add_subplot(gs[0,:]);table=fig.add_subplot(gs[1,0]);graph=fig.add_subplot(gs[1,1])
    def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=12,color=INK,pad=9)
    def text(ax,x,y,s,**kw):ax.text(x,y,s,ha=kw.pop("ha","center"),va=kw.pop("va","center"),fontsize=kw.pop("fontsize",10),color=kw.pop("color",INK),**kw)
    def line(ax,x,y,X,Y,**kw):ax.plot([x,X],[y,Y],color=kw.pop("color",INK),lw=kw.pop("lw",1.7),solid_capstyle="round",**kw)
    def arrow(ax,x,y,X,Y,color,label=None,offset=.13):
        ax.annotate("",(X,Y),(x,y),arrowprops=dict(arrowstyle="-|>",color=color,lw=1.8,mutation_scale=12))
        if label:text(ax,(x+X)/2+offset,(y+Y)/2,label,ha="left",color=color)
    def grid(ax):
        ax.grid(color="#dce3e8",lw=.7);ax.set_axisbelow(True);ax.spines[["top","right"]].set_visible(False)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")));ax.tick_params(labelsize=9)
    def plates(x,bottom,top,w):
        a.add_patch(Rectangle((x-w/2,bottom-.10),w,.10,color=BLUE));a.add_patch(Rectangle((x-w/2,top),w,.10,color=RED))
        if U>0:
            for px in np.linspace(x-w*.43,x+w*.43,9):
                text(a,px,top+.23,"+",color=RED,fontsize=10);text(a,px,bottom-.24,"−",color=BLUE,fontsize=10)
        a.annotate("",(x+w/2+.24,top),(x+w/2+.24,bottom),arrowprops=dict(arrowstyle="<->",color=INK,lw=1.1))
        text(a,x+w/2+.39,(top+bottom)/2,r"$d$",ha="left")
    a.axis("off");a.set(xlim=(0,16),ylim=(0,5.5))
    if mode=="force":
        title(a,"Anziehungskraft zwischen den Kondensatorplatten")
        x=4.5;gap=.8+1.15*(d-1)/7;bottom=2.3-gap/2;top=2.3+gap/2;w=4.3
        plates(x,bottom,top,w)
        if U>0:
            for px in np.linspace(x-w*.44,x+w*.44,8):
                arrow(a,px,top-.10,px,bottom+.10,GREEN)
            # Opposite directions on the two plates; arrows outside the active field.
            arrow(a,x-w/2-.65,top+.72,x-w/2-.65,top+.08,RED,r"$F_{\mathrm{el}}$",.12)
            arrow(a,x-w/2-.65,bottom-.72,x-w/2-.65,bottom-.10,RED,r"$F_{\mathrm{el}}$",.12)
        text(a,x,4.35,r"$A$ = "+fmt(A,0)+" cm²   |   "+r"$U$ = "+fmt(U,0)+" V",fontsize=11)
        text(a,x,0.22,"Schematisch, nicht maßstäblich",fontsize=9,color="#647784")
        text(a,11.8,4.2,r"$E=\frac{U}{d}$",fontsize=16)
        text(a,11.8,3.15,r"$F_{\mathrm{el}}=Q\cdot\frac{E}{2}$",fontsize=16)
        text(a,11.8,2.1,r"$F_{\mathrm{el}}=\frac{1}{2}\,\varepsilon_0 A\,\left(\frac{U}{d}\right)^2$",fontsize=15)
        text(a,11.8,.85,"Die jeweils andere Platte erzeugt\nnur die Hälfte der Gesamtfeldstärke.",fontsize=10)
    else:
        title(a,"Kirchhoffsche Spannungswaage – Nullstellung")
        pivot=8.;beam=4.25
        # Positions encode relative arm lengths, not absolute scale.
        xl=pivot-5.0*re/max(re,rg);xr=pivot+5.0*rg/max(re,rg)
        line(a,xl-.25,beam,xr+.25,beam,lw=3)
        a.add_patch(Polygon([(pivot,beam-.05),(pivot-.32,beam-.65),(pivot+.32,beam-.65)],closed=True,facecolor="#bac9d0",edgecolor=INK))
        a.plot(pivot,beam,"o",color=INK,ms=5)
        for x,s in [(xl,r"$r_{\mathrm{el}}$ = "+fmt(re,1)+" cm"),(xr,r"$r_{\mathrm{G}}$ = "+fmt(rg,1)+" cm")]:
            a.annotate("",(x,4.84),(pivot,4.84),arrowprops=dict(arrowstyle="<->",color=INK,lw=.9))
            text(a,(x+pivot)/2,5.14,s,fontsize=9.5)
        gap=.55+.65*(d-1)/7;top=2.37;bottom=top-gap;w=2.2
        line(a,xl,beam,xl,top+.12);plates(xl,bottom,top,w)
        line(a,xr,beam,xr,2.65);line(a,xr-.63,2.65,xr+.63,2.65,lw=2.2)
        a.add_patch(Rectangle((xr-.35,2.69),.70,.47,edgecolor=INK,facecolor="#dce5eb"))
        text(a,xr,2.0,r"$m$ = "+fmt(m,1)+" mg",fontsize=10)
        if U>0:arrow(a,xl-w/2-.42,top+.05,xl-w/2-.42,top-.82,RED,r"$F_{\mathrm{el}}$",.12)
        if m>0:arrow(a,xr+.88,3.2,xr+.88,2.33,BLUE,r"$F_{\mathrm{G}}$",.12)
        text(a,xl,.65,r"$A$ = "+fmt(A,0)+" cm²  |  "+r"$U$ = "+("?" if hidden and not reveal else fmt(U,0)+" V"),fontsize=10)
        text(a,8.,.12,("Gleichgewicht erreicht" if null==0 else "Linkes Ende würde sinken" if null==1 else "Rechtes Ende würde sinken"),color=GREEN if null==0 else ORANGE,fontsize=12,fontweight="bold")
    title(table,"Messwerte");table.axis("off")
    E=U/(d*1e-3);Q=EPS0*(A*1e-4)/(d*1e-3)*U
    if mode=="force":
        rows=[[r"$E$ / kV/m",fmt(E/1e3)],[r"$Q$ / nC",fmt(Q*1e9)],[r"$F_{\mathrm{el}}$ / mN",fmt(F*1e3,3)],[r"$m_{\mathrm{eq}}$ / mg",fmt(F/G*1e6,1)]]
        note="Äquivalente Masse: gleiche Gewichtskraft."
    else:
        visible=not hidden or reveal
        rows=[[r"$F_{\mathrm{G}}$ / mN",fmt(Fg*1e3,3)],
              [r"$M_{\mathrm{G}}$ / mN·m",fmt(Mg*1e3,4)],
              [r"$M_{\mathrm{el}}$ / mN·m",fmt(Mel*1e3,4) if visible else "?" ],
              [r"$F_{\mathrm{el,Mess}}$ / mN",fmt(Fm*1e3,3) if null==0 else "–"],
              [r"$U_{\mathrm{Mess}}$ / V",fmt(Um,1) if null==0 else "–"],
              [r"$U$ / V",fmt(U,1) if visible else "?"]]
        note="Messwerte erst bei Gleichgewicht (0,1 mg Auflösung)."
    tb=table.table(cellText=rows,colLabels=["Größe","Wert"],cellLoc="center",colWidths=[.54,.46],bbox=[0,.16,1,.84]);tb.auto_set_font_size(False);tb.set_fontsize(9.5)
    for (r,c),cell in tb.get_celld().items():
        cell.set_edgecolor("#d8e0e5");cell.set_facecolor("#e6eff5" if r==0 else "#e6f4ec" if (r==3 and mode=="force") or (r==5 and mode=="balance" and null==0) else "#f5f7f8" if r%2==0 else "white")
        if r==0:cell.set_text_props(weight="bold",color=INK)
    text(table,0,.045,note,ha="left",fontsize=8.5,transform=table.transAxes)
    if mode=="force":
        title(graph,"Kraftdiagramm");grid(graph)
        if plot==PLOTS[0]:
            xx=np.linspace(0,1,180);yy=force(A,d,xx*1000)*1e3;x=U/1000;label=r"$U$ / kV"
        elif plot==PLOTS[1]:
            xx=np.linspace(0,1,180);yy=force(A,d,np.sqrt(xx)*1000)*1e3;x=(U/1000)**2;label=r"$U^2$ / kV²"
        elif plot==PLOTS[2]:
            xx=np.linspace(1,8,180);yy=force(A,xx,U)*1e3;x=d;label=r"$d$ / mm"
        elif plot==PLOTS[3]:
            xx=np.linspace(1/64,1,180);yy=force(A,1/np.sqrt(xx),U)*1e3;x=1/d**2;label=r"$1/d^2$ / mm⁻²"
        else:
            xx=np.linspace(25,200,180);yy=force(xx,d,U)*1e3;x=A;label=r"$A$ / cm²"
        graph.plot(xx,yy,color=BLUE,lw=2.3);graph.plot(x,F*1e3,"o",color=RED,ms=6);graph.plot([x,x],[0,F*1e3],color=RED,ls=":",lw=1)
        graph.set(xlim=(xx[0],xx[-1]),ylim=(0,max(max(yy)*1.12,.001)),xlabel=label,ylabel=r"$F_{\mathrm{el}}$ / mN")
    else:
        title(graph,"Drehmomentgleichgewicht")
        if hidden and not reveal:
            graph.axis("off")
            text(graph,.5,.75,r"$F_{\mathrm{el}}\,r_{\mathrm{el}}=mg\,r_{\mathrm{G}}$",fontsize=14,transform=graph.transAxes)
            text(graph,.5,.46,r"$U_{\mathrm{Mess}}=d\sqrt{\frac{2mg\,r_{\mathrm{G}}}{\varepsilon_0 A\,r_{\mathrm{el}}}}$",fontsize=14,transform=graph.transAxes)
            text(graph,.5,.14,"Gegengewicht auf Nullstellung abgleichen.",fontsize=10,transform=graph.transAxes,color=GREEN if null==0 else INK)
        else:
            grid(graph);vals=[Mel*1e3,Mg*1e3]
            bars=graph.bar([0,1],vals,width=.46,color=[RED,BLUE]);graph.bar_label(bars,labels=[fmt(v,4) for v in vals],padding=4,fontsize=10)
            graph.set_xticks([0,1],[r"$M_{\mathrm{el}}$",r"$M_{\mathrm{G}}$"]);graph.set_ylabel("Drehmoment / mN·m");graph.set_ylim(0,max(max(vals)*1.35,.0001))
    return null,required,Um

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.mathtext import math_to_image
    from PIL import Image,ImageTk,ImageChops
    import io
    root=tk.Tk();root.title("Physik · Kondensatorkraft und Spannungswaage");root.geometry("1330x850");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Kondensatorkraft und Kirchhoffsche Spannungswaage",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Idealisierte Luftplatten und tarierte Nullwaage; keine reale Hochspannungsversuchsanordnung.").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=286,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(9,6),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    mode=tk.StringVar(value="force");plot=tk.StringVar(value=PLOTS[0]);unknown=tk.BooleanVar(value=True);reveal=False;secret=600.;massmax=tk.IntVar(value=1000)
    status=tk.StringVar();hint=tk.StringVar();controls=[];images=[];pending=None;previous_mode="force"
    def ml(parent,expression):
        b=io.BytesIO();math_to_image(expression,b,dpi=100,format="png",color=INK);b.seek(0)
        im=Image.open(b).convert("RGBA");alpha=ImageChops.invert(im.convert("RGB").convert("L")).point(lambda v:min(255,round(v*255/205)))
        image=Image.new("RGBA",im.size,INK);image.putalpha(ImageChops.multiply(alpha,im.getchannel("A")))
        ph=ImageTk.PhotoImage(image);images.append(ph);return ttk.Label(parent,image=ph)
    def schedule(*_):
        nonlocal pending
        if pending is not None:root.after_cancel(pending)
        pending=root.after_idle(redraw)
    def setnum(i,v):
        _,var,s,_,digits,_,_,_=controls[i];var.set(v);s.set(fmt(v,digits))
    def redraw():
        nonlocal pending
        pending=None
        isbalance=mode.get()=="balance";hidden=isbalance and unknown.get()
        for i,(frame,*_) in enumerate(controls):
            show=i<2 or i==2 and not hidden or i>=3 and isbalance
            if show:frame.pack(fill="x",pady=2,before=separator)
            else:frame.pack_forget()
        if isbalance:
            plotframe.pack_forget()
            if not balanceframe.winfo_manager():balanceframe.pack(fill="x",before=resetbtn,pady=(4,0))
        else:
            balanceframe.pack_forget()
            if not plotframe.winfo_manager():plotframe.pack(fill="x",before=resetbtn,pady=(4,0))
        newbtn.configure(state="normal" if hidden else "disabled")
        revealbtn.configure(state="normal" if hidden else "disabled",text="Spannung verbergen" if reveal else "Spannung anzeigen")
        p=[v.get() for _,v,_,_,_,_,_,_ in controls]
        if hidden:p[2]=secret
        null,required,Um=draw(fig,p,mode.get(),plot.get(),hidden,reveal,massmax.get())
        if isbalance:
            if null==0:hint.set("Nullstellung erreicht. Spannung aus dem Kräftegleichgewicht berechnet.")
            else:hint.set("Gegengewicht "+("erhöhen" if null==1 else "verringern")+", bis die Nullstellung erreicht ist.")
            status.set("Tarierte Waage: Es werden die zusätzlichen Drehmomente der elektrischen Kraft und des Gegengewichts verglichen. Die Skizze bleibt in der Nullstellung; die Richtung zeigt eine mögliche Auslenkung.")
        else:status.set("Die Anziehungskraft wirkt senkrecht zu den Platten. Bei idealen Luftplatten erzeugt jeweils nur die gegenüberliegende Platte die auf eine Platte wirkende Feldstärke E/2.")
        canvas.draw_idle()
    def switch():
        nonlocal previous_mode,reveal,secret
        if previous_mode!=mode.get():
            previous_mode=mode.get();reveal=False
            if mode.get()=="balance":secret=float(random.randint(180,920));setnum(5,0)
        schedule()
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w")
    for value,label in [("force","Kraftgesetz untersuchen"),("balance","Spannungswaage (Nullmethode)")]:
        ttk.Radiobutton(panel,text=label,variable=mode,value=value,command=switch).pack(anchor="w",pady=1)
    ttk.Separator(panel).pack(fill="x",pady=6)
    def numeric(expr,lo,hi,initial,step,digits):
        f=ttk.Frame(panel);f.pack(fill="x",pady=2);f.columnconfigure(0,weight=1)
        ml(f,expr).grid(row=0,column=0,sticky="w")
        v=tk.DoubleVar(value=initial);s=tk.StringVar(value=fmt(initial,digits))
        ent=ttk.Entry(f,textvariable=s,width=9,justify="right");ent.grid(row=0,column=1,sticky="e")
        slider=ttk.Scale(f,from_=lo,to=hi,variable=v);slider.grid(row=1,column=0,columnspan=2,sticky="ew")
        def slid(x):
            upper=massmax.get() if len(controls)==6 and f==controls[5][0] else hi
            z=min(upper,max(lo,round(float(x)/step)*step));v.set(z);s.set(fmt(z,digits));schedule()
        def typed(event=None):
            z=parse(s.get(),lo,hi)
            if z is None:z=v.get()
            z=round(z,digits)
            if f==controls[-1][0] and len(controls)==6 and z>massmax.get():
                massmax.set(next(r for r in RANGES if r>=z));slider.configure(to=massmax.get())
            v.set(z);s.set(fmt(z,digits));schedule()
        slider.configure(command=slid);ent.bind("<Return>",typed);ent.bind("<FocusOut>",typed)
        controls.append((f,v,s,initial,digits,slider,lo,hi))
    numeric(r"$A\,/\,\mathrm{cm^2}$",25,200,DEFAULT[0],1,0)
    numeric(r"$d\,/\,\mathrm{mm}$",1,8,DEFAULT[1],.1,1)
    numeric(r"$U\,/\,\mathrm{V}$",0,1000,DEFAULT[2],5,0)
    numeric(r"$r_{\mathrm{el}}\,/\,\mathrm{cm}$",5,20,DEFAULT[3],.1,1)
    numeric(r"$r_{\mathrm{G}}\,/\,\mathrm{cm}$",5,20,DEFAULT[4],.1,1)
    numeric(r"$m\,/\,\mathrm{mg}$",0,40000,DEFAULT[5],.1,1);controls[-1][5].configure(to=massmax.get())
    separator=ttk.Separator(panel);separator.pack(fill="x",pady=7)
    plotframe=ttk.Frame(panel);plotframe.pack(fill="x")
    ttk.Label(plotframe,text="x-Achse des Kraftdiagramms",font=("Arial",10,"bold")).pack(anchor="w")
    cb=ttk.Combobox(plotframe,textvariable=plot,values=PLOTS,state="readonly",width=28);cb.pack(fill="x",pady=3);cb.bind("<<ComboboxSelected>>",schedule)
    balanceframe=ttk.Frame(panel)
    def range_changed(*_):
        v=controls[5][1].get();setnum(5,min(v,massmax.get()));controls[5][5].configure(to=massmax.get());schedule()
    ttk.Label(balanceframe,text="Messbereich Masse / mg").pack(anchor="w")
    rc=ttk.Combobox(balanceframe,textvariable=massmax,values=RANGES,state="readonly",width=12);rc.pack(fill="x",pady=2);rc.bind("<<ComboboxSelected>>",range_changed)
    def stepmass(delta):
        v=min(40000,max(0,round(controls[5][1].get()+delta,1)))
        if v>massmax.get():massmax.set(next(r for r in RANGES if r>=v));controls[5][5].configure(to=massmax.get())
        setnum(5,v);schedule()
    stepframe=ttk.Frame(balanceframe);stepframe.pack(fill="x",pady=2)
    for delta,label in [(-1,"−1"),(-.1,"−0,1"),(.1,"+0,1"),(1,"+1")]:
        ttk.Button(stepframe,text=label,width=5,command=lambda d=delta:stepmass(d)).pack(side="left",expand=True)
    def toggle_unknown():
        nonlocal reveal
        reveal=False;schedule()
    ttk.Checkbutton(balanceframe,text="Unbekannte Spannung",variable=unknown,command=toggle_unknown).pack(anchor="w",pady=(4,0))
    def new():
        nonlocal secret,reveal
        secret=float(random.randint(180,920));reveal=False;setnum(5,0);schedule()
    newbtn=ttk.Button(balanceframe,text="Neue unbekannte Spannung",command=new);newbtn.pack(fill="x",pady=2)
    def show():
        nonlocal reveal
        reveal=not reveal;schedule()
    revealbtn=ttk.Button(balanceframe,text="Spannung anzeigen",command=show);revealbtn.pack(fill="x",pady=2)
    ttk.Label(balanceframe,textvariable=hint,wraplength=250,foreground=INK).pack(anchor="w",pady=4)
    def reset():
        nonlocal reveal,secret,previous_mode
        mode.set("force");previous_mode="force";plot.set(PLOTS[0]);unknown.set(True);reveal=False;secret=600.;massmax.set(1000)
        for i,v in enumerate(DEFAULT):setnum(i,v)
        controls[5][5].configure(to=1000);schedule()
    resetbtn=ttk.Button(panel,text="Zurücksetzen",command=reset);resetbtn.pack(fill="x",pady=8)
    footer=ttk.Label(root,textvariable=status,justify="left",padding=(14,6),wraplength=1100);footer.grid(row=2,column=0,columnspan=2,sticky="ew")
    root.bind("<Configure>",lambda e:footer.configure(wraplength=max(400,root.winfo_width()-32)) if e.widget==root else None)
    redraw();root.mainloop()

class Tests(unittest.TestCase):
    def test_force(self):
        self.assertAlmostEqual(force(100,2,600),.5*EPS0*.01*(600/.002)**2)
        self.assertEqual(force(100,2,0),0)
    def test_scaling(self):
        F=force(100,2,500);self.assertAlmostEqual(force(100,2,1000),4*F)
        self.assertAlmostEqual(force(100,4,500),F/4);self.assertAlmostEqual(force(200,2,500),2*F)
    def test_random(self):
        r=random.Random(741)
        for _ in range(400):
            A=r.uniform(25,200);d=r.uniform(1,8);U=r.uniform(0,1000);re=r.uniform(5,20);rg=r.uniform(5,20)
            F,Fg,Me,Mg,m,Fm,Um=balance(A,d,U,re,rg,0)
            self.assertAlmostEqual(inverse_voltage(A,d,F),U,places=10)
            self.assertLess(m,40000)
            F,Fg,Me,Mg,_,Fm,Um=balance(A,d,U,re,rg,m)
            self.assertAlmostEqual(Me,Mg,places=14);self.assertAlmostEqual(Fm,F,places=14);self.assertAlmostEqual(Um,U,places=10)
            self.assertEqual(null_status(m,round(m,1)),0)
    def test_null(self):
        self.assertEqual(null_status(100,99.9),1);self.assertEqual(null_status(100,100.1),-1);self.assertEqual(null_status(100,100.04),0)
    def test_input(self):
        for s in ("nan","inf","oops","101",""):self.assertIsNone(parse(s,0,100))
        self.assertEqual(parse("3,5",0,100),3.5)
    def test_graph(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for mode in ("force","balance"):
            for plot in PLOTS:
                fig=Figure(figsize=(7.1,5.2));FigureCanvasAgg(fig)
                draw(fig,(200,1,1000,20,5,40000),mode,plot,hidden=True);fig.canvas.draw()
                draw(fig,DEFAULT,mode,plot,hidden=False);fig.canvas.draw()

if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()
