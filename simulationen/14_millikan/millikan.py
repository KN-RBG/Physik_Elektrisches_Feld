#!/usr/bin/env python3
"""Millikan-Versuch – Kursstufe. Modell-Simulation, keine Laborgeräte-Nachbildung.
Start: python millikan.py; Selbsttest: python millikan.py --test.
Python 3, tkinter, numpy, matplotlib, Pillow.
"""
import math
import random
import sys
import time
import unittest
from dataclasses import dataclass

import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, Circle
from matplotlib.ticker import FuncFormatter

E0=1.602176634e-19
G=9.81
RHO_OIL=900.
RHO_AIR=1.2
ETA=1.81e-5
INK="#253946"; BLUE="#246da3"; RED="#ba3b42"; GREEN="#21815e"; ORANGE="#b97536"
DEFAULT=(1.,-5.,5.,300.)
PLOTS=("Ort – Zeit","Geschwindigkeit – Zeit","Ladungen der Messreihe")

@dataclass(frozen=True)
class Drop:
    r:float
    q:float
    mass:float
    fg:float
    fa:float
    fe:float
    b:float
    tau:float
    vinf:float
    E:float

def model(r_um,n,d_mm,U,field_on):
    """SI, positive y upward; U = phi_top - phi_bottom, q = n*e."""
    r=r_um*1e-6;d=d_mm*1e-3;q=n*E0
    vol=4*math.pi*r**3/3;mass=RHO_OIL*vol
    fg=-mass*G;fa=RHO_AIR*vol*G
    E=-U/d if field_on else 0.
    fe=q*E;b=6*math.pi*ETA*r
    return Drop(r,q,mass,fg,fa,fe,b,mass/b,(fg+fa+fe)/b,E)

def advance(drop,y,v,dt):
    """Exact solution of linear Stokes equation; no numerical stiffness."""
    z=-math.expm1(-dt/drop.tau)
    newv=v+(drop.vinf-v)*z
    newy=y+drop.vinf*dt+(v-drop.vinf)*drop.tau*z
    return newy,newv

def radius_from_sink(vs):
    return math.sqrt(9*ETA*vs/(2*(RHO_OIL-RHO_AIR)*G))

def charge_from_hover(radius,d_mm,U):
    vol=4*math.pi*radius**3/3
    return -(RHO_OIL-RHO_AIR)*vol*G*(d_mm*1e-3)/U

def hover_voltage(r_um,n,d_mm):
    if n==0:return math.inf
    z=model(r_um,n,d_mm,0,False)
    return (z.fg+z.fa)*(d_mm*1e-3)/z.q

def hovering(drop):
    # 1% of the effective weight: practical null band, not exact zero.
    return abs(drop.fg+drop.fa+drop.fe)<=.01*abs(drop.fg+drop.fa)

def fmt(x,digits=2):
    if abs(x)<.5*10**(-digits):x=0
    return f"{x:.{digits}f}".replace(".",",")

def parse(s,lo,hi):
    try:x=float(s.strip().replace(",","."))
    except ValueError:return None
    return x if math.isfinite(x) and lo<=x<=hi else None

def draw(fig,p,field_on,y,v,t,history,plot,hidden,sink,measured,series,grid_e):
    r,n,d,U=p;z=model(r,n,d,U,field_on)
    fig.clear();fig.set_facecolor("white")
    gs=fig.add_gridspec(2,2,left=.064,right=.97,bottom=.115,top=.93,width_ratios=[1,1.08],height_ratios=[1,1],wspace=.36,hspace=.50)
    a=fig.add_subplot(gs[0,0]);forces=fig.add_subplot(gs[0,1]);motion=fig.add_subplot(gs[1,0]);tab=fig.add_subplot(gs[1,1])
    def title(ax,s):ax.set_title(s,loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=10)
    def grid(ax):
        ax.grid(color="#dce3e8",lw=.7);ax.set_axisbelow(True);ax.spines[["top","right"]].set_visible(False)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")));ax.tick_params(labelsize=9)
    def text(ax,x,y,s,**kw):ax.text(x,y,s,ha=kw.pop("ha","center"),va=kw.pop("va","center"),fontsize=kw.pop("fontsize",10),color=kw.pop("color",INK),**kw)
    title(a,"Öltröpfchen im Kondensator")
    a.set(xlim=(0,10),ylim=(0,6));a.axis("off")
    l,h=1.35,7.9;bottom,top=.85,5.25
    a.add_patch(Rectangle((l,bottom-.12),h-l,.12,color=BLUE if field_on and U>0 else RED if field_on and U<0 else "#8497a4"))
    a.add_patch(Rectangle((l,top),h-l,.12,color=RED if field_on and U>0 else BLUE if field_on and U<0 else "#8497a4"))
    if field_on and U!=0:
        for x in np.linspace(l+.3,h-.3,9):
            text(a,x,top+.23,"+" if U>0 else "−",color=RED if U>0 else BLUE,fontsize=10)
            text(a,x,bottom-.23,"−" if U>0 else "+",color=BLUE if U>0 else RED,fontsize=10)
        for x in [2.,3.1,6.1,7.3]:
            p1=(x,top-.25);p2=(x,bottom+.25)
            if U<0:p1,p2=p2,p1
            a.annotate("",p2,p1,arrowprops=dict(arrowstyle="->",color=GREEN,lw=1.15))
    # Drop location is physical; point size is exaggerated.
    yd=bottom+(top-bottom)*min(1,max(0,y/(d*1e-3)))
    a.plot(4.65,yd,"o",ms=12,mec="#a26824",mfc="#e6ab55",zorder=4)
    if not hidden:text(a,5.05,yd,"−" if n<0 else "+" if n>0 else "0",ha="left",fontsize=14,color=BLUE if n<0 else RED)
    a.annotate("",(8.55,top),(8.55,bottom),arrowprops=dict(arrowstyle="<->",color=INK,lw=1.2))
    text(a,8.75,(top+bottom)/2,r"$d$",ha="left")
    text(a,4.65,.18,"Tröpfchen stark vergrößert | Feld "+("ein" if field_on else "aus"),fontsize=9,color="#647784")
    text(a,.82,yd,fmt(y*1e3,2)+" mm",ha="right",fontsize=8)
    # Force comparison: signed, upward positive. Values may be hidden in measurement mode.
    title(forces,"Kräfte am Tröpfchen")
    vals=np.array([z.fg,z.fa,z.fe,-z.b*v])*1e14
    labels=[r"$F_{\mathrm{G}}$",r"$F_{\mathrm{A}}$",r"$F_{\mathrm{el}}$",r"$F_{\mathrm{R}}$"]
    colors=[INK,ORANGE,RED,BLUE]
    scale=max(np.max(np.abs(vals)),.001)
    if hidden:
        vals=vals/scale
        forces.set_xlabel("Relative Kraft (↑ positiv)")
        forces.set_xticks([])
    else:
        forces.set_xlabel(r"Kraft / $10^{-14}\,\mathrm{N}$ (nach oben positiv)")
        forces.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")))
    bars=forces.barh(range(4),vals,color=colors,height=.5)
    forces.set_yticks(range(4),labels);forces.invert_yaxis();forces.axvline(0,color=INK,lw=1)
    forces.spines[["top","right","left"]].set_visible(False)
    hv=max(np.max(np.abs(vals)),.001);forces.set_xlim(min(0,min(vals))-.26*hv,max(0,max(vals))+.26*hv)
    for i,b in enumerate(bars):
        if not hidden:
            inside=abs(vals[i])>.38*hv
            forces.annotate(fmt(vals[i],3),(vals[i],i),xytext=((-4 if vals[i]>=0 else 4) if inside else (4 if vals[i]>=0 else -4),0),textcoords="offset points",va="center",ha=("right" if vals[i]>=0 else "left") if inside else ("left" if vals[i]>=0 else "right"),fontsize=8.5,color="white" if inside else INK)
    # Motion records or measurement series.
    grid(motion)
    if plot==PLOTS[2]:
        title(motion,"Gemessene Ladungsbeträge")
        if series:
            xx=np.arange(1,len(series)+1);yy=np.abs(np.array(series))*1e19
            motion.scatter(xx,yy,s=27,color=BLUE,zorder=3)
            if grid_e:
                for k in range(1,int(max(yy)/(E0*1e19))+2):
                    motion.axhline(k*E0*1e19,color=GREEN,ls=":",lw=.8,alpha=.7)
            motion.set(xlim=(.5,max(2,len(series))+.5),ylim=(0,max(max(yy)*1.12,2)),xlabel="Messung / Nr.",ylabel=r"$|q|\,/\,10^{-19}\,\mathrm{C}$")
            motion.set_xticks(xx if len(xx)<=10 else np.arange(1,len(xx)+1,2))
        else:
            motion.set(xlim=(0,2),ylim=(0,2),xlabel="Messung / Nr.",ylabel=r"$|q|\,/\,10^{-19}\,\mathrm{C}$")
            text(motion,.5,.5,"Noch keine Ladungen übernommen",transform=motion.transAxes)
    else:
        isvel=plot==PLOTS[1];title(motion,"Geschwindigkeit – Zeit" if isvel else "Ort – Zeit")
        h=np.array(history if history else [(0,y,v)])
        motion.plot(h[:,0],h[:,2 if isvel else 1]*1e3,color=BLUE,lw=2)
        motion.plot(t,(v if isvel else y)*1e3,"o",color=RED,ms=5)
        motion.set_xlim(0,max(t*1.08,1.))
        if isvel:
            lim=max(abs(z.vinf*1e3),abs(v*1e3),max(abs(h[:,2]*1e3)),.01)*1.25
            motion.set_ylim(-lim,lim);motion.axhline(0,color=INK,lw=.8);motion.axhline(z.vinf*1e3,color=GREEN,ls="--",lw=1,label=r"$v_{\infty}$");motion.legend(loc="upper right",fontsize=8)
        else:motion.set_ylim(0,d)
        motion.set(xlabel=r"$t$ / s",ylabel=r"$v_y$ / (mm/s)" if isvel else r"$y$ / mm")
    title(tab,"Mess- und Modellwerte");tab.axis("off")
    rows=[[r"$v_y$ / (mm/s)",fmt(v*1e3,4)],[r"$v_{\infty}$ / (mm/s)",fmt(z.vinf*1e3,4)],[r"$r$ / µm","?" if hidden else fmt(r,3)],[r"$q\,/\,10^{-19}\,\mathrm{C}$","?" if hidden else fmt(z.q*1e19,3)]]
    rows.append([r"$v_{\mathrm{s}}$ / (mm/s)","–" if sink is None else fmt(sink*1e3,4)])
    rows.append([r"$r_{\mathrm{Mess}}$ / µm","–" if sink is None else fmt(radius_from_sink(sink)*1e6,3)])
    rows.append([r"$U_{\mathrm{s}}$ / V","–" if measured is None else fmt(measured[0],1)])
    rows.append([r"$q_{\mathrm{Mess}}\,/\,10^{-19}\,\mathrm{C}$","–" if measured is None else fmt(measured[1]*1e19,3)])
    tb=tab.table(cellText=rows,colLabels=["Größe","Wert"],cellLoc="center",colWidths=[.61,.39],bbox=[0,.03,1,.97])
    tb.auto_set_font_size(False);tb.set_fontsize(9)
    for (rr,c),cell in tb.get_celld().items():
        cell.set_edgecolor("#d8e0e5");cell.set_facecolor("#e6eff5" if rr==0 else "#e6f4ec" if rr in (6,8) else "#f5f7f8" if rr%2==0 else "white")
        if rr==0:cell.set_text_props(weight="bold",color=INK)

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.mathtext import math_to_image
    from PIL import Image,ImageTk,ImageChops
    import io
    root=tk.Tk();root.title("Physik · Millikan-Versuch");root.geometry("1340x850");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Millikan-Versuch – Bestimmung der Elementarladung",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Ideales Stokes-Modell mit Gewichtskraft, Auftrieb, elektrischer Kraft und Reibung.").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=286,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(9,6),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    mode=tk.StringVar(value="model");field_on=tk.BooleanVar(value=False);plot=tk.StringVar(value=PLOTS[0]);speed=tk.IntVar(value=5);grid_e=tk.BooleanVar(value=False)
    status=tk.StringVar();hint=tk.StringVar();stepnote=tk.StringVar();controls=[];images=[];pending=None;running=False;last=time.monotonic();y=DEFAULT[2]*.00065;v=0.;t=0.;hist=[(t,y,v)]
    sink=None;measured=None;series=[];secret=(1.,-5.);show=False;oldmode="model";hit=False;recorded=False
    def ml(parent,expression):
        b=io.BytesIO();math_to_image(expression,b,dpi=100,format="png",color=INK);b.seek(0)
        im=Image.open(b).convert("RGBA");alpha=ImageChops.invert(im.convert("RGB").convert("L")).point(lambda v:min(255,round(v*255/205)))
        image=Image.new("RGBA",im.size,INK);image.putalpha(ImageChops.multiply(alpha,im.getchannel("A")))
        ph=ImageTk.PhotoImage(image);images.append(ph);return ttk.Label(parent,image=ph)
    def p():
        values=[x[1].get() for x in controls]
        if mode.get()=="measure":values[:2]=secret
        return values
    def schedule(*_):
        nonlocal pending
        if pending is None:pending=root.after_idle(redraw)
    def redraw():
        nonlocal pending
        pending=None
        values=p();z=model(*values,field_on.get());measure=mode.get()=="measure"
        hidden=measure and not show
        for i,(frame,*_) in enumerate(controls):
            if i>=2 or not measure:frame.pack(fill="x",pady=2,before=separator)
            else:frame.pack_forget()
        for btn in (newbtn,revealbtn):btn.configure(state="normal" if measure else "disabled")
        revealbtn.configure(text="Modellwerte verbergen" if show else "Modellwerte anzeigen")
        startbtn.configure(text="Pause" if running else "Start",state="disabled" if hit else "normal")
        sinkbtn.configure(state="normal" if not hit and (not field_on.get() or values[3]==0) else "disabled")
        hoverbtn.configure(state="normal" if not hit and field_on.get() and values[3]!=0 and sink is not None and hovering(z) else "disabled")
        storebtn.configure(state="normal" if measured is not None and not recorded else "disabled")
        if hit:hint.set("Platte erreicht – Position zurücksetzen.")
        elif hovering(z) and field_on.get():hint.set("Schwebezustand erreicht (Nullband 1 %).")
        elif z.vinf<0:hint.set("Tröpfchen sinkt.")
        else:hint.set("Tröpfchen steigt.")
        stepnote.set("1. Feld ausschalten; Sinkgeschwindigkeit übernehmen." if sink is None else "2. Feld einschalten und Spannung bis zum Schweben einstellen." if measured is None else "3. Ladung bestimmt; zur Messreihe hinzufügen.")
        status.set("U = Potenzial obere minus untere Platte; positive y-Richtung nach oben. Der übernommene Sinkwert ist der berechnete Stokes-Endwert; der Schwebezustand wird bei höchstens 1 % Restkraft zum effektiven Gewicht erkannt. Keine Brown'sche Bewegung, keine Cunningham-Korrektur.")
        draw(fig,values,field_on.get(),y,v,t,hist,plot.get(),hidden,sink,measured,series,grid_e.get());canvas.draw_idle()
    def setnum(i,val):
        _,vv,s,_,dig=controls[i];vv.set(val);s.set(fmt(val,dig))
    def resetmotion():
        nonlocal y,v,t,hist,hit,running,last
        running=False;hit=False;y=p()[2]*.00065;v=0.;t=0.;hist=[(t,y,v)];last=time.monotonic();schedule()
    def clear_measure():
        nonlocal sink,measured,recorded
        sink=None;measured=None;recorded=False
    def changed(i):
        if i<3:clear_measure();resetmotion()
        schedule()
    def new():
        nonlocal secret,show
        # Every generated droplet has a reachable positive hover voltage.
        while True:
            r=round(random.uniform(.65,1.50),2);n=-random.randint(3,12)
            if hover_voltage(r,n,7)<1450:break
        secret=(r,float(n));show=False;field_on.set(False);clear_measure();resetmotion()
    def switch():
        nonlocal oldmode,show
        if mode.get()==oldmode:return
        oldmode=mode.get();show=False;field_on.set(False);clear_measure()
        if mode.get()=="measure":new()
        else:resetmotion()
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w")
    for value,label in [("model","Modell untersuchen"),("measure","Ladung bestimmen (unbekannt)")]:
        ttk.Radiobutton(panel,text=label,variable=mode,value=value,command=switch).pack(anchor="w",pady=1)
    ttk.Separator(panel).pack(fill="x",pady=5)
    def numeric(expr,lo,hi,initial,step,digits):
        idx=len(controls);f=ttk.Frame(panel);f.pack(fill="x",pady=2);f.columnconfigure(0,weight=1)
        ml(f,expr).grid(row=0,column=0,sticky="w")
        vv=tk.DoubleVar(value=initial);s=tk.StringVar(value=fmt(initial,digits))
        ent=ttk.Entry(f,textvariable=s,width=8,justify="right");ent.grid(row=0,column=1,sticky="e")
        slider=ttk.Scale(f,from_=lo,to=hi,variable=vv);slider.grid(row=1,column=0,columnspan=2,sticky="ew")
        def slid(x):
            z=min(hi,max(lo,round(float(x)/step)*step));vv.set(z);s.set(fmt(z,digits));changed(idx)
        def typed(event=None):
            z=parse(s.get(),lo,hi)
            if z is None:z=vv.get()
            z=round(z,digits);old=vv.get();vv.set(z);s.set(fmt(z,digits))
            if old!=z:changed(idx)
        slider.configure(command=slid);ent.bind("<Return>",typed);ent.bind("<FocusOut>",typed)
        controls.append((f,vv,s,initial,digits))
    numeric(r"$r\,/\,\mathrm{\mu m}$",.5,1.5,DEFAULT[0],.01,2)
    numeric(r"$n\quad(q=n\,e)$",-15,15,DEFAULT[1],1,0)
    numeric(r"$d\,/\,\mathrm{mm}$",3,7,DEFAULT[2],.1,1)
    numeric(r"$U\,/\,\mathrm{V}$",-1500,1500,DEFAULT[3],1,1)
    separator=ttk.Separator(panel);separator.pack(fill="x",pady=5)
    ttk.Checkbutton(panel,text="Elektrisches Feld einschalten",variable=field_on,command=schedule).pack(anchor="w")
    def start():
        nonlocal running,last
        if not hit:running=not running;last=time.monotonic();schedule()
    bf=ttk.Frame(panel);bf.pack(fill="x",pady=2)
    startbtn=ttk.Button(bf,text="Start",command=start);startbtn.pack(side="left",fill="x",expand=True)
    ttk.Button(bf,text="Position zurücksetzen",command=resetmotion).pack(side="left",fill="x",expand=True)
    sf=ttk.Frame(panel);sf.pack(fill="x",pady=2);ttk.Label(sf,text="Zeitfaktor").pack(side="left")
    for s in (1,5,20):ttk.Radiobutton(sf,text=str(s)+"×",variable=speed,value=s).pack(side="left",padx=3)
    ttk.Label(panel,textvariable=hint,wraplength=255,foreground=INK).pack(anchor="w",pady=2)
    ttk.Separator(panel).pack(fill="x",pady=5)
    newbtn=ttk.Button(panel,text="Neues unbekanntes Tröpfchen",command=new);newbtn.pack(fill="x")
    def reveal():
        nonlocal show
        show=not show;schedule()
    revealbtn=ttk.Button(panel,text="Modellwerte anzeigen",command=reveal);revealbtn.pack(fill="x",pady=2)
    ttk.Label(panel,textvariable=stepnote,wraplength=255,font=("Arial",9)).pack(anchor="w",pady=(4,2))
    def takesink():
        nonlocal sink,measured,recorded
        if not hit and (not field_on.get() or p()[3]==0):
            sink=-model(*p(),False).vinf;measured=None;recorded=False;schedule()
    sinkbtn=ttk.Button(panel,text="Sinkgeschwindigkeit übernehmen",command=takesink);sinkbtn.pack(fill="x",pady=2)
    def takehover():
        nonlocal measured,recorded
        z=model(*p(),field_on.get())
        if not hit and sink is not None and field_on.get() and p()[3]!=0 and hovering(z):
            measured=(p()[3],charge_from_hover(radius_from_sink(sink),p()[2],p()[3]));recorded=False;schedule()
    hoverbtn=ttk.Button(panel,text="Schwebespannung übernehmen",command=takehover);hoverbtn.pack(fill="x",pady=2)
    def store():
        nonlocal recorded
        if measured is not None and not recorded:series.append(measured[1]);recorded=True;plot.set(PLOTS[2]);schedule()
    storebtn=ttk.Button(panel,text="Ladung zur Messreihe hinzufügen",command=store);storebtn.pack(fill="x",pady=2)
    def formulas():
        win=tk.Toplevel(root);win.title("Auswerteformeln – Millikan");win.geometry("660x355")
        f=Figure(figsize=(6.6,3.55),dpi=100);f.set_facecolor("white");ax=f.add_axes([.04,.04,.92,.92]);ax.axis("off")
        items=[(.93,"1. Fallen ohne elektrisches Feld"),(.78,r"$6\pi\eta r v_{\mathrm{s}}=\frac{4}{3}\pi r^3(\rho_{\mathrm{Öl}}-\rho_{\mathrm{Luft}})g$"),(.60,r"$r=\sqrt{\frac{9\eta v_{\mathrm{s}}}{2(\rho_{\mathrm{Öl}}-\rho_{\mathrm{Luft}})g}}$"),(.40,"2. Schweben im elektrischen Feld"),(.25,r"$q=-\frac{4\pi r^3(\rho_{\mathrm{Öl}}-\rho_{\mathrm{Luft}})gd}{3U_{\mathrm{s}}}$"),(.06,"Vorzeichen: U = Potenzial obere minus untere Platte.")]
        for yy,txt in items:ax.text(.5,yy,txt,ha="center",va="center",fontsize=13 if txt.startswith("$") else 11,color=INK)
        fc=FigureCanvasTkAgg(f,master=win);fc.get_tk_widget().pack(fill="both",expand=True);fc.draw()
    ttk.Button(panel,text="Auswerteformeln anzeigen",command=formulas).pack(fill="x",pady=2)
    ttk.Separator(panel).pack(fill="x",pady=5)
    ttk.Label(panel,text="Diagramm",font=("Arial",10,"bold")).pack(anchor="w")
    cb=ttk.Combobox(panel,textvariable=plot,values=PLOTS,state="readonly",width=28);cb.pack(fill="x",pady=2);cb.bind("<<ComboboxSelected>>",schedule)
    ttk.Checkbutton(panel,text="Vielfache von e als Raster",variable=grid_e,command=schedule).pack(anchor="w")
    def clearseries():series.clear();schedule()
    ttk.Button(panel,text="Messreihe löschen",command=clearseries).pack(fill="x",pady=2)
    def reset():
        nonlocal oldmode,show,secret
        mode.set("model");oldmode="model";show=False;secret=(1.,-5.);field_on.set(False);plot.set(PLOTS[0]);speed.set(5);grid_e.set(False)
        for i,val in enumerate(DEFAULT):setnum(i,val)
        clear_measure();series.clear();resetmotion()
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=6)
    footer=ttk.Label(root,textvariable=status,justify="left",padding=(14,6),wraplength=1100);footer.grid(row=2,column=0,columnspan=2,sticky="ew")
    root.bind("<Configure>",lambda e:footer.configure(wraplength=max(400,root.winfo_width()-32)) if e.widget==root else None)
    def tick():
        nonlocal y,v,t,last,hit,running,hist
        now=time.monotonic()
        if running:
            dt=min(.25,max(0.,now-last))*speed.get()
            z=model(*p(),field_on.get());newy,newv=advance(z,y,v,dt);d=p()[2]*1e-3
            if newy<=0 or newy>=d:
                # Locate first plate contact inside the time step.
                target=0. if newy<=0 else d;lo,hi=0.,dt
                for _ in range(30):
                    mid=(lo+hi)/2;ym,_=advance(z,y,v,mid)
                    if (target==0 and ym>target) or (target==d and ym<target):lo=mid
                    else:hi=mid
                dt=hi;_,newv=advance(z,y,v,dt);newy=target;running=False;hit=True
            t+=dt;y=newy;v=newv;hist.append((t,y,v))
            if len(hist)>1800:hist=hist[::2]
            schedule()
        last=now;root.after(90,tick)
    redraw();root.after(90,tick);root.mainloop()

class Tests(unittest.TestCase):
    def test_sign(self):
        z=model(1,-5,5,300,True);self.assertLess(z.E,0);self.assertGreater(z.fe,0);self.assertLess(z.fg,0);self.assertGreater(z.fa,0)
        self.assertLess(model(1,-5,5,300,False).vinf,0)
    def test_random(self):
        rng=random.Random(741)
        for _ in range(400):
            r=rng.uniform(.5,1.5);n=rng.choice([*range(-15,0),*range(1,16)]);d=rng.uniform(3,7)
            z=model(r,n,d,0,False);rr=radius_from_sink(-z.vinf)
            self.assertAlmostEqual(rr,z.r,places=14)
            U=hover_voltage(r,n,d);h=model(r,n,d,U,True)
            self.assertTrue(hovering(h));self.assertAlmostEqual(h.vinf,0,places=12)
            self.assertAlmostEqual(charge_from_hover(rr,d,U)/E0,n,places=10)
    def test_advance(self):
        z=model(1,-5,5,300,True);y=.003;v=0.;dt=.5
        yy,vv=advance(z,y,v,dt);self.assertAlmostEqual(vv,z.vinf,places=14)
        y1,v1=advance(z,y,v,dt/2);y2,v2=advance(z,y1,v1,dt/2);self.assertAlmostEqual(yy,y2,places=14);self.assertAlmostEqual(vv,v2,places=14)
    def test_neutral(self):
        z=model(1,0,5,1500,True);self.assertEqual(z.fe,0);self.assertFalse(hovering(z));self.assertTrue(math.isinf(hover_voltage(1,0,5)))
    def test_input(self):
        for s in ("nan","inf","oops","101",""):self.assertIsNone(parse(s,0,100))
        self.assertEqual(parse("3,5",0,100),3.5)
    def test_graph(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for plot in PLOTS:
            for hidden in (False,True):
                fig=Figure(figsize=(7.1,5.2));FigureCanvasAgg(fig)
                draw(fig,DEFAULT,True,.002,0,0,[(0,.002,0)],plot,hidden,.0001,(300,-5*E0),[-5*E0,3*E0],True);fig.canvas.draw()

if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()
