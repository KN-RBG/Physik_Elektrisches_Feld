#!/usr/bin/env python3
"""Radiales Coulomb-Feld und Coulomb-Kraft – Kursstufe.
Start: python coulomb_feld_kraft.py; Selbsttest: python coulomb_feld_kraft.py --test.
Python 3, tkinter, numpy, matplotlib, Pillow.
Ideale isolierte leitende Kugel bzw. zwei Punktladungen im Vakuum/Luft-Näherung.
"""
import math
import random
import sys
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from matplotlib.ticker import FuncFormatter

EPS0=8.8541878128e-12
K=1/(4*math.pi*EPS0)
INK="#253946"; BLUE="#246da3"; RED="#ba3b42"; GREEN="#21815e"
DEFAULT=(20.,-10.,3.,9.,0.)
FIELD_PLOTS=("E gegen r","E gegen 1/r²","E gegen Q","E gegen Kugelradius")
FORCE_PLOTS=("F gegen r","F gegen 1/r²","F gegen Ladung 1","F gegen Ladung 2")
MAXR=20.

def field_radial(Q_nC,R_cm,r_cm):
    """Signed outward component, V/m. Surface convention: just outside."""
    if r_cm<R_cm or r_cm==0:return 0.
    return K*Q_nC*1e-9/(r_cm*.01)**2

def force_radial(Q_nC,q_nC,r_cm):
    """Signed outward component on charge 2, N; reaction opposite."""
    return K*Q_nC*q_nC*1e-18/(r_cm*.01)**2

def components(radial,angle_deg):
    theta=math.radians(angle_deg)
    return radial*math.cos(theta),radial*math.sin(theta)

def radial_xy(r,angle):
    return components(r,angle)

def xy_to_polar(x,y,minr=0,maxr=MAXR,oldangle=0):
    raw=math.hypot(x,y)
    angle=math.degrees(math.atan2(y,x))%360 if raw>1e-10 else oldangle
    return min(maxr,max(minr,raw)),angle

def fmt(x,digits=2):
    if abs(x)<.5*10**(-digits):x=0
    return f"{x:.{digits}f}".replace(".",",")

def parse(s,lo,hi):
    try:x=float(s.strip().replace(",","."))
    except ValueError:return None
    return x if math.isfinite(x) and lo<=x<=hi else None

def draw(fig,p,mode,plot,show_lines=True,show_vectors=True):
    Q,q,R,r,angle=p;isfield=mode=="field"
    field=field_radial(Q,R,r) if isfield else None
    F=None if isfield else force_radial(Q,q,r)
    value=field/1000 if isfield else F*1000
    vx,vy=components(value,angle);x,y=radial_xy(r,angle)
    fig.clear();fig.set_facecolor("white")
    gs=fig.add_gridspec(2,2,left=.095,right=.973,bottom=.115,top=.93,width_ratios=[1.05,1],height_ratios=[1,1],wspace=.40,hspace=.58)
    ax=fig.add_subplot(gs[:,0]);graph=fig.add_subplot(gs[0,1]);tab=fig.add_subplot(gs[1,1])
    def title(a,s):a.set_title(s,loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=10)
    def grid(a):
        a.grid(color="#dce3e8",lw=.7);a.set_axisbelow(True);a.spines[["top","right"]].set_visible(False)
        a.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")))
        a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")));a.tick_params(labelsize=9)
    title(ax,"Radiales Feld" if isfield else "Coulomb-Kräfte")
    ax.set(xlim=(-24,24),ylim=(-24,24),xlabel=r"$x$ / cm",ylabel=r"$y$ / cm",aspect="equal")
    ax.set_xticks([-20,-10,0,10,20]);ax.set_yticks([-20,-10,0,10,20]);grid(ax)
    ax.axhline(0,color="#b8c5ce",lw=.9);ax.axvline(0,color="#b8c5ce",lw=.9)
    def color(charge):return RED if charge>0 else BLUE if charge<0 else "#8497a4"
    def sign(charge):return "+" if charge>0 else "−" if charge<0 else "0"
    def point(a,x,y,charge,label,offset=(0,-16)):
        a.plot(x,y,"o",ms=8.5 if r<4 else 13,color=color(charge),zorder=5,mec="white",mew=.7)
        a.annotate(sign(charge),(x,y),ha="center",va="center",color="white",fontsize=7 if r<4 else 10,fontweight="bold",zorder=6)
        a.annotate(label,(x,y),xytext=offset,textcoords="offset points",ha="center",va="center",fontsize=9.5,color=INK,zorder=7,bbox=dict(facecolor="white",edgecolor="none",alpha=.92,pad=1))
    def vector(start,end,label,clr=GREEN,offset=(0,8)):
        ax.annotate("",end,start,arrowprops=dict(arrowstyle="-|>",color=clr,lw=2,mutation_scale=7 if r<4 else 12,shrinkA=0,shrinkB=0),zorder=8)
        ax.annotate(label,end,xytext=offset,textcoords="offset points",ha="center",va="bottom" if offset[1]>0 else "top",fontsize=10,color=clr,zorder=9,bbox=dict(facecolor="white",edgecolor="none",pad=1))
    # Separation is defined between centers (or source center and probe).
    ax.plot([0,x],[0,y],ls=":",color="#697b86",lw=1.3,zorder=2)
    if r>2:
        mx,my=x*.57,y*.57
        ax.annotate(r"$r$",(mx,my),xytext=(-8,6),textcoords="offset points",ha="center",fontsize=10,color=INK,bbox=dict(facecolor="white",edgecolor="none",pad=1))
    if isfield:
        if show_lines and Q!=0:
            # 2D radial cross-section; number of rays not a measure of field magnitude.
            for th in np.linspace(0,2*math.pi,16,endpoint=False):
                ux,uy=math.cos(th),math.sin(th);limit=23/max(abs(ux),abs(uy))
                ax.plot([R*ux,limit*ux],[R*uy,limit*uy],color="#8aa7b8",lw=.8,zorder=1)
                re=R+.52*(limit-R);delta=2.2*(1 if Q>0 else -1)
                ax.annotate("",((re+delta/2)*ux,(re+delta/2)*uy),((re-delta/2)*ux,(re-delta/2)*uy),arrowprops=dict(arrowstyle="->",color="#7196ad",lw=1,mutation_scale=10),zorder=2)
        ax.add_patch(Circle((0,0),R,facecolor="#f8e5e6" if Q>0 else "#e1edf6" if Q<0 else "#e9eef0",edgecolor=color(Q),lw=2,zorder=3))
        if Q!=0:
            for th in np.linspace(0,2*math.pi,8,endpoint=False):
                if R>=2:ax.text(.73*R*math.cos(th),.73*R*math.sin(th),sign(Q),ha="center",va="center",color=color(Q),fontsize=8,zorder=4)
        ax.annotate(r"$Q$ = "+fmt(Q,1)+" nC",(0,-R),xytext=(0,-10),textcoords="offset points",ha="center",va="top",fontsize=9.5,color=INK,zorder=5,bbox=dict(facecolor="white",edgecolor="none",alpha=.9,pad=1))
        ax.plot(x,y,"o",ms=7,mfc="white",mec=GREEN,mew=1.8,zorder=7)
        ax.annotate("Sonde",(x,y),xytext=(0,-12 if y>=0 else 8),textcoords="offset points",ha="center",fontsize=8.5,color=GREEN,zorder=8,bbox=dict(facecolor="white",edgecolor="none",pad=1))
        if show_vectors and value!=0:
            ux,uy=components(3.2 if value>0 else -3.2,angle);vector((x,y),(x+ux,y+uy),r"$\vec{E}$")
    else:
        point(ax,0,0,Q,r"$Q_1$ = "+fmt(Q,1)+" nC",(-4,-29))
        point(ax,x,y,q,r"$Q_2$ = "+fmt(q,1)+" nC",(5,28))
        if show_vectors and value!=0:
            length=min(3.2,max(.65,.39*r)) if value<0 else 3.2
            ux,uy=components(length if value>0 else -length,angle)
            vector((x,y),(x+ux,y+uy),r"$\vec{F}_2$",GREEN,(0,-8))
            vector((0,0),(-ux,-uy),r"$\vec{F}_1$",GREEN)
    # Diagram uses radial signed components, not magnitude.
    title(graph,"Feldstärkediagramm" if isfield else "Kraftdiagramm");grid(graph);graph.axhline(0,color="#8d9ca5",lw=.9)
    marker=None;xl="";note=""
    if isfield:
        if plot==FIELD_PLOTS[0]:
            xx=np.linspace(R,MAXR,240);yy=K*Q*1e-9/(xx*.01)**2/1000
            graph.plot([0,R],[0,0],color=BLUE,lw=2);graph.plot(xx,yy,color=BLUE,lw=2)
            graph.plot([R,R],[0,yy[0]],color="#89969e",ls=":",lw=1.4)
            if Q!=0:graph.plot(R,0,"o",mfc="white",mec=BLUE,ms=4)
            graph.axvline(R,color="#89969e",ls=":",lw=1)
            graph.annotate(r"$R$",(R,.97),xycoords=("data","axes fraction"),xytext=(3,0),textcoords="offset points",va="top",fontsize=9,color=INK)
            graph.set_xlim(0,MAXR);marker=(r,value);xl=r"$r$ / cm";note="Leiterinneres: E = 0; Oberfläche: Außenwert."
        elif plot==FIELD_PLOTS[1]:
            xx=np.linspace(0,1/R**2,200);yy=K*Q*1e-9*xx*1e4/1000
            graph.plot(xx,yy,color=BLUE,lw=2);graph.set_xlim(0,1/R**2)
            if r>=R:marker=(1/r**2,value)
            xl=r"$1/r^2$ / cm⁻²";note="Nur Außenbereich (r ≥ R)." if r>=R else "Sonde im Leiter; kein Außenwert."
        elif plot==FIELD_PLOTS[2]:
            xx=np.linspace(-50,50,201);yy=np.array([field_radial(z,R,r)/1000 for z in xx]);graph.plot(xx,yy,color=BLUE,lw=2);marker=(Q,value);xl=r"$Q$ / nC";note="Abstand und Kugelradius konstant."
        else:
            xx=np.linspace(1,8,201)
            if 1<=r<8:
                yout=field_radial(Q,1,r)/1000
                graph.plot([1,r],[yout,yout],color=BLUE,lw=2);graph.plot([r,8],[0,0],color=BLUE,lw=2)
                graph.plot([r,r],[0,yout],color="#89969e",ls=":",lw=1.4)
                if Q!=0:graph.plot(r,0,"o",mfc="white",mec=BLUE,ms=4)
            else:graph.plot(xx,[field_radial(Q,R1,r)/1000 for R1 in xx],color=BLUE,lw=2)
            graph.set_xlim(1,8);marker=(R,value);xl=r"$R$ / cm";note="Ladung und Sondenabstand konstant."
    else:
        if plot==FORCE_PLOTS[0]:
            xx=np.linspace(2,MAXR,240);yy=K*Q*q*1e-18/(xx*.01)**2*1000;marker=(r,value);xl=r"$r$ / cm"
        elif plot==FORCE_PLOTS[1]:
            xx=np.linspace(0,1/4,200);yy=K*Q*q*1e-18*xx*1e4*1000;marker=(1/r**2,value);xl=r"$1/r^2$ / cm⁻²"
        elif plot==FORCE_PLOTS[2]:
            xx=np.linspace(-50,50,200);yy=K*xx*q*1e-18/(r*.01)**2*1000;marker=(Q,value);xl=r"$Q_1$ / nC"
        else:
            xx=np.linspace(-50,50,200);yy=K*Q*xx*1e-18/(r*.01)**2*1000;marker=(q,value);xl=r"$Q_2$ / nC"
        graph.plot(xx,yy,color=BLUE,lw=2);graph.set_xlim(xx[0],xx[-1]);note="Positive Werte: Abstoßung; negative: Anziehung."
    if marker:graph.plot(*marker,"o",color=RED,ms=5,zorder=5)
    graph.set(xlabel=xl,ylabel=r"$E_r$ / (kV/m)" if isfield else r"$F_{2,r}$ / mN")
    graph.text(.5,-.35,note,transform=graph.transAxes,ha="center",fontsize=8,color=INK)
    title(tab,"Messwerte");tab.axis("off")
    if isfield:
        rows=[[r"$Q$ / nC",fmt(Q,1)],[r"$R$ / cm",fmt(R,1)],[r"$r$ / cm",fmt(r,2)],[r"$E_r$ / (kV/m)",fmt(value)],[r"$E_x$ / (kV/m)",fmt(vx)],[r"$E_y$ / (kV/m)",fmt(vy)],[r"$|\vec{E}|$ / (kV/m)",fmt(abs(value))]]
        note2="Im Leiter (E = 0)" if r<R else "Außenwert an der Oberfläche" if abs(r-R)<1e-8 else "Außenfeld: "+r"$E_r=\frac{Q}{4\pi\varepsilon_0r^2}$"
    else:
        rows=[[r"$Q_1$ / nC",fmt(Q,1)],[r"$Q_2$ / nC",fmt(q,1)],[r"$r$ / cm",fmt(r,2)],[r"$F_{2,r}$ / mN",fmt(value,3)],[r"$F_{2,x}$ / mN",fmt(vx,3)],[r"$F_{2,y}$ / mN",fmt(vy,3)],[r"$|\vec{F}_1|=|\vec{F}_2|$ / mN",fmt(abs(value),3)]]
        note2=r"$\vec{F}_1=-\vec{F}_2$  |  "+("Abstoßung" if value>0 else "Anziehung" if value<0 else "keine Kraft")
    tb=tab.table(cellText=rows,colLabels=["Größe","Wert"],cellLoc="center",colWidths=[.60,.40],bbox=[0,.21,1,.79])
    tb.auto_set_font_size(False);tb.set_fontsize(9)
    for (rr,c),cell in tb.get_celld().items():
        cell.set_edgecolor("#d8e0e5");cell.set_facecolor("#e6eff5" if rr==0 else "#e6f4ec" if rr in (4,7) else "#f5f7f8" if rr%2==0 else "white")
        if rr==0:cell.set_text_props(weight="bold",color=INK)
    tab.text(.5,.02,note2,transform=tab.transAxes,ha="center",va="bottom",fontsize=9,color=INK)
    return ax

def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.mathtext import math_to_image
    from PIL import Image,ImageTk,ImageChops
    import io
    root=tk.Tk();root.title("Physik · Coulomb-Feld und Coulomb-Kraft");root.geometry("1330x850");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Radiales Coulomb-Feld und Coulomb-Kraft",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Idealisierte leitende Kugel im elektrostatischen Gleichgewicht und zwei Punktladungen.").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=286,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    sb=ttk.Scrollbar(side,orient="vertical",command=sc.yview);sb.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=sb.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(9,6),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    mode=tk.StringVar(value="field");plot=tk.StringVar(value=FIELD_PLOTS[0]);lines=tk.BooleanVar(value=True);vectors=tk.BooleanVar(value=True)
    status=tk.StringVar();controls=[];images=[];pending=None;fieldax=None;dragging=False;previous="field"
    def ml(parent,expression):
        b=io.BytesIO();math_to_image(expression,b,dpi=100,format="png",color=INK);b.seek(0)
        im=Image.open(b).convert("RGBA");alpha=ImageChops.invert(im.convert("RGB").convert("L")).point(lambda v:min(255,round(v*255/205)))
        image=Image.new("RGBA",im.size,INK);image.putalpha(ImageChops.multiply(alpha,im.getchannel("A")))
        ph=ImageTk.PhotoImage(image);images.append(ph);return ttk.Label(parent,image=ph)
    def schedule(*_):
        nonlocal pending
        if pending is None:pending=root.after_idle(redraw)
    def setnum(i,x):
        _,vv,s,_,dig,_,_=controls[i];vv.set(x);s.set(fmt(x,dig))
    def redraw():
        nonlocal pending,fieldax
        pending=None;isfield=mode.get()=="field"
        for i,(frame,*_) in enumerate(controls):
            show=i not in (1,2) or (i==1 and not isfield) or (i==2 and isfield)
            if show:frame.pack(fill="x",pady=3,before=separator)
            else:frame.pack_forget()
        linebtn.configure(state="normal" if isfield else "disabled")
        p=[v.get() for _,v,_,_,_,_,_ in controls]
        fieldax=draw(fig,p,mode.get(),plot.get(),lines.get(),vectors.get());canvas.draw_idle()
        status.set("Feldstärke als radiale Komponente: positiv nach außen, negativ nach innen. Im idealen Leiterinneren verschwindet das Feld; an der Oberfläche wird der äußere Grenzwert angezeigt. Feldlinien qualitativ; Vektorlängen normiert." if isfield else "Punktladungen: Die Kraft auf Ladung 2 ist radial positiv bei Abstoßung, negativ bei Anziehung. Die Kraft auf Ladung 1 ist entgegengesetzt gleich groß. Vektorlängen normiert.")
    def switch():
        nonlocal previous
        if mode.get()==previous:return
        previous=mode.get();isfield=mode.get()=="field";combo.configure(values=FIELD_PLOTS if isfield else FORCE_PLOTS);plot.set((FIELD_PLOTS if isfield else FORCE_PLOTS)[0])
        old_r=controls[3][1].get()
        controls[3][5].configure(from_=0 if isfield else 2)
        setnum(3,max(0 if isfield else 2,old_r))
        # Source label switches between Q and Q_1.
        controls[0][6].configure(image=source_images[0] if isfield else source_images[1])
        schedule()
    ttk.Label(panel,text="Untersuchung",font=("Arial",11,"bold")).pack(anchor="w")
    for value,label in [("field","Feld einer geladenen Kugel"),("force","Kraft zwischen Punktladungen")]:
        ttk.Radiobutton(panel,text=label,variable=mode,value=value,command=switch).pack(anchor="w",pady=2)
    ttk.Separator(panel).pack(fill="x",pady=7)
    def numeric(expr,lo,hi,initial,step,digits):
        idx=len(controls);f=ttk.Frame(panel);f.pack(fill="x",pady=3);f.columnconfigure(0,weight=1)
        lbl=ml(f,expr);lbl.grid(row=0,column=0,sticky="w")
        vv=tk.DoubleVar(value=initial);s=tk.StringVar(value=fmt(initial,digits))
        ent=ttk.Entry(f,textvariable=s,width=8,justify="right");ent.grid(row=0,column=1,sticky="e")
        slider=ttk.Scale(f,from_=lo,to=hi,variable=vv);slider.grid(row=1,column=0,columnspan=2,sticky="ew")
        def minimum():return 2 if idx==3 and mode.get()=="force" else lo
        def slid(x):
            z=min(hi,max(minimum(),round(float(x)/step)*step));vv.set(z);s.set(fmt(z,digits));schedule()
        def typed(event=None):
            z=parse(s.get(),minimum(),hi)
            if z is None:z=vv.get()
            z=round(z,digits);old=vv.get();vv.set(z);s.set(fmt(z,digits))
            if old!=z:schedule()
        slider.configure(command=slid);ent.bind("<Return>",typed);ent.bind("<FocusOut>",typed)
        controls.append((f,vv,s,initial,digits,slider,lbl))
    numeric(r"$Q\,/\,\mathrm{nC}$",-50,50,DEFAULT[0],.5,1)
    source_images=[images[-1]];dummy=ml(panel,r"$Q_1\,/\,\mathrm{nC}$");source_images.append(images[-1]);dummy.destroy()
    numeric(r"$Q_2\,/\,\mathrm{nC}$",-50,50,DEFAULT[1],.5,1)
    numeric(r"$R\,/\,\mathrm{cm}$",1,8,DEFAULT[2],.1,1)
    numeric(r"$r\,/\,\mathrm{cm}$",0,MAXR,DEFAULT[3],.1,2)
    numeric(r"$\alpha\,/\,{}^\circ$",0,360,DEFAULT[4],1,1)
    separator=ttk.Separator(panel);separator.pack(fill="x",pady=7)
    linebtn=ttk.Checkbutton(panel,text="Radiale Feldlinien anzeigen",variable=lines,command=schedule);linebtn.pack(anchor="w",pady=2)
    ttk.Checkbutton(panel,text="Vektoren anzeigen",variable=vectors,command=schedule).pack(anchor="w",pady=2)
    ttk.Label(panel,text="Diagramm",font=("Arial",10,"bold")).pack(anchor="w",pady=(8,0))
    combo=ttk.Combobox(panel,textvariable=plot,values=FIELD_PLOTS,state="readonly",width=28);combo.pack(fill="x",pady=3);combo.bind("<<ComboboxSelected>>",schedule)
    def reset():
        nonlocal previous
        mode.set("field");previous="field";plot.set(FIELD_PLOTS[0]);combo.configure(values=FIELD_PLOTS);lines.set(True);vectors.set(True);controls[3][5].configure(from_=0);controls[0][6].configure(image=source_images[0])
        for i,x in enumerate(DEFAULT):setnum(i,x)
        schedule()
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=9)
    ttk.Label(panel,text="Die Sonde bzw. die zweite Ladung kann auch direkt im Feld verschoben werden.",wraplength=255,font=("Arial",9)).pack(anchor="w")
    footer=ttk.Label(root,textvariable=status,justify="left",padding=(14,6),wraplength=1100);footer.grid(row=2,column=0,columnspan=2,sticky="ew")
    root.bind("<Configure>",lambda e:footer.configure(wraplength=max(400,root.winfo_width()-32)) if e.widget==root else None)
    def move(event):
        if fieldax is None:return
        if event.inaxes is not fieldax and not dragging:return
        # Current axes transform, also when dragging outside the axes.
        x,y=fieldax.transData.inverted().transform((event.x,event.y))
        rr,theta=xy_to_polar(x,y,0 if mode.get()=="field" else 2,MAXR,controls[4][1].get())
        setnum(3,round(rr,2));setnum(4,round(theta,1)%360);schedule()
    def press(event):
        nonlocal dragging
        if event.button==1 and event.inaxes is fieldax:dragging=True;move(event)
    def motion(event):
        if dragging:move(event)
    def release(event):
        nonlocal dragging
        dragging=False
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",motion);canvas.mpl_connect("button_release_event",release)
    redraw();root.mainloop()

class Tests(unittest.TestCase):
    def test_examples(self):
        self.assertAlmostEqual(field_radial(1,1,1),K*1e-5)
        self.assertEqual(field_radial(1,2,1),0)
        self.assertEqual(field_radial(-10,2,0),0)
        self.assertAlmostEqual(force_radial(10,-10,5),-K*100e-18/.0025)
    def test_random(self):
        rng=random.Random(741)
        for _ in range(400):
            Q,q=[rng.uniform(-50,50) for i in range(2)];R=rng.uniform(1,8);r=rng.uniform(R,20);angle=rng.uniform(0,360)
            E=field_radial(Q,R,r);F=force_radial(Q,q,r)
            self.assertAlmostEqual(F,E*q*1e-9,places=14)
            self.assertAlmostEqual(field_radial(Q,R,r*2),E/4,places=8)
            self.assertAlmostEqual(field_radial(Q,R*.5,r),E,places=8)
            self.assertAlmostEqual(math.hypot(*components(E,angle)),abs(E),places=8)
            self.assertAlmostEqual(math.hypot(*components(F,angle)),abs(F),places=14)
            self.assertEqual(field_radial(Q,R,R*.9),0)
    def test_surface(self):
        self.assertEqual(field_radial(10,3,2.999999),0)
        self.assertGreater(field_radial(10,3,3),0)
        self.assertLess(field_radial(-10,3,3),0)
    def test_zero(self):
        self.assertEqual(force_radial(0,10,2),0);self.assertEqual(field_radial(0,3,3),0)
    def test_polar(self):
        for r,a in [(2,0),(12,90),(9,225),(20,359)]:
            x,y=radial_xy(r,a);rr,aa=xy_to_polar(x,y,0,20);self.assertAlmostEqual(rr,r);self.assertAlmostEqual(aa,a)
        self.assertEqual(xy_to_polar(30,0), (20,0));self.assertEqual(xy_to_polar(0,0,2,20,90),(2,90))
    def test_input(self):
        for s in ("nan","inf","oops","101",""):self.assertIsNone(parse(s,0,100))
        self.assertEqual(parse("-3,5",-50,50),-3.5)
    def test_graph(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for mode,plots in [("field",FIELD_PLOTS),("force",FORCE_PLOTS)]:
            for plot in plots:
                fig=Figure(figsize=(7.1,5.2));FigureCanvasAgg(fig)
                draw(fig,DEFAULT,mode,plot);fig.canvas.draw()
                draw(fig,(-50,50,8,2,270),mode,plot);fig.canvas.draw()
        fig=Figure(figsize=(7.1,5.2));FigureCanvasAgg(fig);draw(fig,(50,0,3,0,0),"field",FIELD_PLOTS[1]);fig.canvas.draw()

if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()
