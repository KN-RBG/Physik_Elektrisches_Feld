#!/usr/bin/env python3
"""Überlagerung elektrischer Felder, Kursstufe. Python 3, tkinter, numpy, matplotlib, Pillow.
Start: python feldueberlagerung.py. Selbsttest: python feldueberlagerung.py --test.
Punktladungen im Vakuum, Positionen in cm, Ladungen in nC, Feldstärken in kV/m.
"""
import math
import sys
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter, MaxNLocator

K=1/(4*math.pi*8.8541878128e-12)*1e-8
LIMIT=20.
EXCLUSION=.25
COLORS=("#246da3","#ba7135","#8658a1","#008b9b")
GREEN="#21815e"; INK="#253946"
PRESETS={
    "Zwei gleichnamige Ladungen": ([(-8,0,20),(8,0,20)],(0,7)),
    "Zwei ungleichnamige Ladungen": ([(-8,0,20),(8,0,-20)],(0,7)),
    "Zwei unterschiedlich große Ladungen": ([(-8,0,30),(8,0,-10)],(0,7)),
    "Drei Ladungen": ([(-9,-5,20),(9,-5,20),(0,9,-15)],(0,0)),
    "Vier gleiche Ladungen": ([(-9,-9,20),(9,-9,20),(9,9,20),(-9,9,20)],(0,6)),
}
DEFAULT=next(iter(PRESETS))
def fmt(v,n=2):
    if abs(v)<.5*10**(-n):v=0.
    return f"{v:.{n}f}".replace(".",",")
def parse(s,lo,hi):
    try:v=float(s.replace(",",".").strip())
    except ValueError:return None
    return v if np.isfinite(v) and lo<=v<=hi else None
def individual(charges,probe,exclusion=EXCLUSION):
    c=np.asarray(charges,float); delta=np.asarray(probe,float)-c[:,:2]
    r=np.linalg.norm(delta,axis=1); active=c[:,2]!=0
    if np.any((r<exclusion)&active):return None
    v=np.zeros_like(delta);v[active]=K*c[active,2,None]*delta[active]/r[active,None]**3
    return v
def combine(charges):
    """Merge mathematically coincident sources; omit zero net charges."""
    groups={}
    for x,y,q in charges:groups[(x,y)]=groups.get((x,y),0)+q
    return np.array([[x,y,q] for (x,y),q in groups.items() if q!=0],float).reshape(-1,3)
def neutral_points(charges,limit=LIMIT):
    """Exact for two effective charges, numerical finite-window search for 3/4.
    Returns (points, status). No roots at active point charges or infinity.
    """
    c=combine(charges)
    if len(c)==0:return [],"everywhere"
    if len(c)==1:return [],"exact"
    if len(c)==2:
        a,b=c;d=b[:2]-a[:2];u=math.sqrt(abs(a[2]));v=math.sqrt(abs(b[2]))
        if a[2]*b[2]>0:t=u/(u+v)
        elif abs(u-v)<1e-12:return [],"exact"
        else:t=u/(u-v)
        p=a[:2]+t*d
        return ([p] if max(abs(p))<=limit and np.min(np.linalg.norm(c[:,:2]-p,axis=1))>=EXCLUSION else []),"exact"
    # Vectorized, damped Newton from a regular search grid; not a completeness guarantee.
    grid=np.linspace(-limit,limit,25)
    pts=np.array([(x,y) for x in grid for y in grid],float)
    for _ in range(55):
        d=pts[:,None,:]-c[None,:,:2];r=np.linalg.norm(d,axis=2)
        r=np.maximum(r,1e-8)
        f=np.sum(c[None,:,2,None]*d/r[:,:,None]**3,axis=1)
        J=np.sum(c[None,:,2,None,None]*(np.eye(2)[None,None,:,:]/r[:,:,None,None]**3-3*d[:,:,:,None]*d[:,:,None,:]/r[:,:,None,None]**5),axis=1)
        a,b=J[:,0,0],J[:,0,1];cc,dd=J[:,1,0],J[:,1,1]
        det=a*dd-b*cc;valid=abs(det)>1e-24
        step=np.zeros_like(pts)
        step[valid,0]=(dd[valid]*f[valid,0]-b[valid]*f[valid,1])/det[valid]
        step[valid,1]=(-cc[valid]*f[valid,0]+a[valid]*f[valid,1])/det[valid]
        step*=np.minimum(1,2.5/np.maximum(np.linalg.norm(step,axis=1),1e-10))[:,None]
        pts=np.clip(pts-step,-limit-3,limit+3)
    roots=[]
    for p in pts:
        if np.max(abs(p))>limit+1e-7:continue
        vs=individual(c,p)
        if vs is None:continue
        scale=np.sum(np.linalg.norm(vs,axis=1))
        if scale and np.linalg.norm(vs.sum(axis=0))<=1e-8*scale and not any(np.linalg.norm(p-r)<.02 for r in roots):
            roots.append(p.copy())
    roots.sort(key=lambda p:(p[0],p[1]))
    return roots,"numeric"

def axes_grid(ax,xlabel,ylabel):
    ax.grid(color="#dce3e8",lw=.7);ax.set_axisbelow(True)
    ax.spines[["top","right"]].set_visible(False)
    ax.axhline(0,color="#aab9c4",lw=.9,zorder=1);ax.axvline(0,color="#aab9c4",lw=.9,zorder=1)
    ax.set_xlabel(xlabel);ax.set_ylabel(ylabel);ax.tick_params(labelsize=9)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}".replace(".",",")))
def arrow(ax,start,v,color,lw=2,style="-|>",z=5):
    v=np.asarray(v);start=np.asarray(start)
    if np.linalg.norm(v)<=1e-10:return
    ax.annotate("",start+v,start,arrowprops=dict(arrowstyle=style,color=color,lw=lw,mutation_scale=12,shrinkA=0,shrinkB=0),zorder=z)
def draw(fig,charges,probe,selected,method="chain",show_single=True,show_total=True,roots=(),root_status=None):
    fig.clear();fig.set_facecolor("white")
    gs=fig.add_gridspec(2,2,left=.095,right=.98,bottom=.10,top=.93,width_ratios=[1.06,1],height_ratios=[1.5,1],wspace=.36,hspace=.5)
    field=fig.add_subplot(gs[:,0]);vec=fig.add_subplot(gs[0,1]);tab=fig.add_subplot(gs[1,1])
    def title(ax,label):ax.set_title(label,loc="left",fontweight="bold",fontsize=11.5,color=INK,pad=10)
    title(field,"Ladungen und Messsonde")
    field.set(xlim=(-28,28),ylim=(-28,28),aspect="equal")
    field.set_xticks(range(-20,21,10));field.set_yticks(range(-20,21,10));axes_grid(field,r"$x$ / cm",r"$y$ / cm")
    for i,(x,y,q) in enumerate(charges):
        color="#ba3b42" if q>0 else "#246da3" if q<0 else "#8497a4"
        field.plot(x,y,"o",ms=11,mfc=color,mec="white",mew=.7,zorder=4)
        if i==selected:field.plot(x,y,"o",ms=16,mfc="none",mec=INK,mew=1.4,zorder=4)
        field.text(x,y,"+" if q>0 else "−" if q<0 else "0",color="white",weight="bold",fontsize=9,ha="center",va="center",zorder=5)
        field.annotate(r"$Q_{%d}$"% (i+1),(x,y),xytext=(0,-15),textcoords="offset points",ha="center",fontsize=9,color=INK,zorder=6,bbox=dict(fc="white",ec="none",alpha=.92,pad=1))
    for j,p in enumerate(roots):
        field.plot(*p,"x",color="#21815e",ms=9,mew=2,zorder=6)
    field.plot(*probe,"o",ms=7,mfc="white",mec=GREEN,mew=1.8,zorder=8)
    vals=individual(charges,probe)
    title(vec,"Pfeilkette" if method=="chain" else "Vektorparallelogramm")
    axes_grid(vec,r"$E_x$ / (kV/m)",r"$E_y$ / (kV/m)")
    vec.set_aspect("equal",adjustable="box")
    vec.xaxis.set_major_locator(MaxNLocator(5));vec.yaxis.set_major_locator(MaxNLocator(5))
    title(tab,"Feldstärken an der Sonde");tab.axis("off")
    if vals is None:
        vec.set(xlim=(-1,1),ylim=(-1,1));vec.text(.5,.5,"Sonde zu nahe an einer Punktladung",transform=vec.transAxes,ha="center",va="center",fontsize=9,bbox=dict(fc="white",ec="none"))
        tab.text(.5,.6,"Keine Messung im Nahbereich (< 0,25 cm).",transform=tab.transAxes,ha="center",fontsize=9)
        return field
    total=vals.sum(axis=0);norms=np.linalg.norm(vals,axis=1)
    maximum=max(float(max(norms)),float(np.linalg.norm(total)),1e-20)
    # A common scale at the probe; absolute scale in the independent component diagram.
    scale=7./maximum
    if show_single:
        for i,v in enumerate(vals):arrow(field,probe,v*scale,COLORS[i],1.6)
    if show_total:arrow(field,probe,total*scale,GREEN,2.6,z=7)
    if np.linalg.norm(total)<1e-10*maximum:field.plot(*probe,"o",ms=4,color=GREEN,zorder=9)
    # Chain starts at the origin; parallelogram is available only for two sources.
    points=np.vstack([np.zeros(2),np.cumsum(vals,axis=0)])
    if method=="parallel" and len(vals)==2:
        shape=np.vstack([np.zeros(2),vals[0],vals[1],total])
        if show_single:
            for i,v in enumerate(vals):arrow(vec,(0,0),v,COLORS[i])
            vec.plot([vals[0,0],total[0]],[vals[0,1],total[1]],"--",color=COLORS[1],lw=1.3)
            vec.plot([vals[1,0],total[0]],[vals[1,1],total[1]],"--",color=COLORS[0],lw=1.3)
    else:
        shape=points
        if show_single:
            for i,v in enumerate(vals):arrow(vec,points[i],v,COLORS[i])
    if show_total:arrow(vec,(0,0),total,GREEN,2.6,z=6)
    if np.linalg.norm(total)<1e-10*maximum:vec.plot(0,0,"o",color=GREEN,ms=5,zorder=8)
    mn=shape.min(axis=0);mx=shape.max(axis=0);width=max(float(max(mx-mn)),1e-9)*1.25
    if width<1e-7:width=2.
    center=(mn+mx)/2;vec.set(xlim=(center[0]-width/2,center[0]+width/2),ylim=(center[1]-width/2,center[1]+width/2))
    rows=[[r"$\vec{E}_{%d}$"%(i+1),fmt(charges[i][2],1),fmt(v[0]),fmt(v[1]),fmt(np.linalg.norm(v))] for i,v in enumerate(vals)]
    rows.append([r"$\vec{E}_{\mathrm{ges}}$","—",fmt(total[0]),fmt(total[1]),fmt(np.linalg.norm(total))])
    tbl=tab.table(cellText=rows,colLabels=["Vektor",r"$Q_i$ / nC",r"$E_x$",r"$E_y$",r"$|\vec{E}|$"],cellLoc="center",colWidths=[.19,.24,.19,.19,.19],bbox=[0,.18,1,.80])
    tbl.auto_set_font_size(False);tbl.set_fontsize(9)
    for (r,c),cell in tbl.get_celld().items():
        cell.set_edgecolor("#d8e0e5");cell.set_facecolor("#e6eff5" if r==0 else "#e6f4ec" if r==len(rows) else "#f5f7f8" if r%2==0 else "white")
        if r==0 or r==len(rows):cell.set_text_props(weight="bold")
        if c==0 and r>0:cell.get_text().set_color(GREEN if r==len(rows) else COLORS[r-1])
    tab.text(.5,.025,"Alle Feldstärken in kV/m",transform=tab.transAxes,ha="center",fontsize=9,color=INK)
    return field

def formula_image(expression):
    """Render a math label with a transparent background for native widgets."""
    import io
    from matplotlib import rc_context
    from matplotlib.mathtext import math_to_image
    from PIL import Image
    b=io.BytesIO()
    with rc_context({"savefig.transparent":True}):
        math_to_image(expression,b,dpi=100,format="png",color=INK)
    b.seek(0)
    return Image.open(b).convert("RGBA")


def launch():
    import tkinter as tk
    from tkinter import ttk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from PIL import ImageTk
    root=tk.Tk();root.title("Physik · Überlagerung elektrischer Felder");root.geometry("1350x850");root.minsize(1000,700)
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    head=ttk.Frame(root,padding=(14,9));head.grid(row=0,column=0,columnspan=2,sticky="ew")
    ttk.Label(head,text="Überlagerung elektrischer Felder",font=("Arial",19,"bold")).pack(anchor="w")
    ttk.Label(head,text="Einzelfeldstärken und ihre vektorielle Summe an einer frei verschiebbaren Messsonde.").pack(anchor="w")
    side=ttk.Frame(root);side.grid(row=1,column=0,sticky="nsew");side.rowconfigure(0,weight=1)
    sc=tk.Canvas(side,width=296,highlightthickness=0,background=ttk.Style().lookup("TFrame","background") or "#f0f0f0");sc.grid(row=0,column=0,sticky="nsew")
    scroll=ttk.Scrollbar(side,orient="vertical",command=sc.yview);scroll.grid(row=0,column=1,sticky="ns");sc.configure(yscrollcommand=scroll.set)
    panel=ttk.Frame(sc,padding=(12,3));win=sc.create_window((0,0),window=panel,anchor="nw")
    panel.bind("<Configure>",lambda e:sc.configure(scrollregion=sc.bbox("all")));sc.bind("<Configure>",lambda e:sc.itemconfigure(win,width=e.width))
    side.bind("<Enter>",lambda e:root.bind_all("<MouseWheel>",lambda e:sc.yview_scroll(-1 if e.delta>0 else 1,"units")))
    side.bind("<Leave>",lambda e:root.unbind_all("<MouseWheel>"))
    fig=Figure(figsize=(9,6),dpi=100);canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().grid(row=1,column=1,sticky="nsew",padx=(0,8))
    charges=[list(c) for c in PRESETS[DEFAULT][0]];probe=list(PRESETS[DEFAULT][1]);selected=0
    preset=tk.StringVar(value=DEFAULT);count=tk.IntVar(value=2);sel=tk.StringVar(value="Ladung 1")
    method=tk.StringVar(value="chain");single=tk.BooleanVar(value=True);total=tk.BooleanVar(value=True)
    neutral=tk.BooleanVar(value=False);status=tk.StringVar();neutralmsg=tk.StringVar()
    controls={};images=[];charge_labels={};indexed_images={};pending=None;fieldax=None;drag=None;cachekey=None;roots=[];rootstatus=None
    def photo(expression):
        ph=ImageTk.PhotoImage(formula_image(expression));images.append(ph);return ph
    def ml(parent,expression):
        return ttk.Label(parent,image=photo(expression))
    for k,symbol,unit in [("Q","Q","nC"),("x","x","cm"),("y","y","cm")]:
        indexed_images[k]=[photo(r"$%s_{%d}\,/\,\mathrm{%s}$"%(symbol,i,unit)) for i in range(1,5)]
    def section(label):
        ttk.Separator(panel).pack(fill="x",pady=6);ttk.Label(panel,text=label,font=("Arial",10,"bold")).pack(anchor="w")
    def schedule(*_):
        nonlocal pending
        if pending is None:pending=root.after_idle(redraw)
    def redraw():
        nonlocal pending,fieldax,cachekey,roots,rootstatus
        pending=None
        if len(charges)!=2 and method.get()=="parallel":method.set("chain")
        parallel.configure(state="normal" if len(charges)==2 else "disabled")
        if neutral.get():
            key=tuple(tuple(c) for c in charges)
            if key!=cachekey:roots,rootstatus=neutral_points(charges);cachekey=key
            if rootstatus=="everywhere":neutralmsg.set("Das Gesamtfeld verschwindet überall außerhalb aktiver Quellen.")
            elif rootstatus=="numeric":neutralmsg.set(f"{len(roots)} Neutralpunkt(e) im Einstellbereich (±20 cm) näherungsweise gefunden.")
            else:neutralmsg.set(f"{len(roots)} Neutralpunkt(e) im Einstellbereich (±20 cm).")
        else:neutralmsg.set("")
        snapbtn.configure(state="normal" if neutral.get() and roots else "disabled")
        fieldax=draw(fig,charges,probe,selected,method.get(),single.get(),total.get(),roots if neutral.get() else [],rootstatus)
        canvas.draw_idle()
        status.set("Grüner Kreis: Sonde; grünes Kreuz: Neutralpunkt. Feldbild: gemeinsamer, automatisch angepasster Pfeilmaßstab. Vektordiagramm: Komponenten in kV/m. Nahbereich < 0,25 cm von aktiven Ladungen ausgeschlossen.")
    def get(k):
        return {"Q":charges[selected][2],"x":charges[selected][0],"y":charges[selected][1],"xp":probe[0],"yp":probe[1]}[k]
    def sync(k):
        v,s,_,dig=controls[k];v.set(get(k));s.set(fmt(get(k),dig))
    def refresh():
        selbox.configure(values=[f"Ladung {i+1}" for i in range(len(charges))]);sel.set(f"Ladung {selected+1}");count.set(len(charges))
        for k in controls:sync(k)
        for k,label in charge_labels.items():label.configure(image=indexed_images[k][selected])
        schedule()
    def assign(k,v):
        if k in ("xp","yp"):probe[0 if k=="xp" else 1]=v
        elif k=="Q":charges[selected][2]=v
        else:
            arr=charges[selected].copy();arr[0 if k=="x" else 1]=v
            if any(i!=selected and math.hypot(arr[0]-c[0],arr[1]-c[1])<.5 for i,c in enumerate(charges)):return
            charges[selected]=arr
        if k not in ("xp","yp"):preset.set("Benutzerdefiniert")
    def numeric(k,expr,lo,hi,step,dig):
        f=ttk.Frame(panel);f.pack(fill="x",pady=2);f.columnconfigure(0,weight=1)
        if k in indexed_images:
            label=ttk.Label(f,image=indexed_images[k][selected]);charge_labels[k]=label
        else:label=ml(f,expr)
        label.grid(row=0,column=0,sticky="w")
        v=tk.DoubleVar(value=get(k));s=tk.StringVar(value=fmt(get(k),dig))
        ent=ttk.Entry(f,textvariable=s,width=8,justify="right");ent.grid(row=0,column=1,sticky="e")
        slider=ttk.Scale(f,from_=lo,to=hi,variable=v);slider.grid(row=1,column=0,columnspan=2,sticky="ew")
        controls[k]=(v,s,slider,dig)
        def slide(z):
            assign(k,min(hi,max(lo,round(float(z)/step)*step)));sync(k);schedule()
        def typed(event=None):
            z=parse(s.get(),lo,hi)
            if z is not None:assign(k,round(z,dig))
            sync(k);schedule()
        slider.configure(command=slide);ent.bind("<Return>",typed);ent.bind("<FocusOut>",typed)
    ttk.Label(panel,text="Ladungsanordnung",font=("Arial",11,"bold")).pack(anchor="w")
    pc=ttk.Combobox(panel,textvariable=preset,values=list(PRESETS)+["Benutzerdefiniert"],state="readonly",width=26);pc.pack(fill="x",pady=3)
    def choose(_=None):
        nonlocal charges,probe,selected
        if preset.get() in PRESETS:
            c,p=PRESETS[preset.get()];charges=[list(a) for a in c];probe=list(p);selected=0;refresh()
    pc.bind("<<ComboboxSelected>>",choose)
    rr=ttk.Frame(panel);rr.pack(fill="x")
    ttk.Label(rr,text="Anzahl").pack(side="left")
    def change_count():
        nonlocal selected
        n=count.get()
        while len(charges)>n:charges.pop()
        while len(charges)<n:
            x,y=next((x,y) for x,y in [(0,10),(0,-10),(10,10),(-10,10),(10,-10),(-10,-10),(0,0)] if all(math.hypot(x-c[0],y-c[1])>=.5 for c in charges))
            charges.append([x,y,10.])
        selected=min(selected,n-1);preset.set("Benutzerdefiniert");refresh()
    for n in (2,3,4):ttk.Radiobutton(rr,text=str(n),variable=count,value=n,command=change_count).pack(side="left",expand=True)
    selbox=ttk.Combobox(panel,textvariable=sel,state="readonly");selbox.pack(fill="x",pady=3)
    def select(_=None):
        nonlocal selected
        selected=selbox.current();refresh()
    selbox.bind("<<ComboboxSelected>>",select)
    numeric("Q",r"$Q_i\,/\,\mathrm{nC}$",-50,50,.5,1)
    numeric("x",r"$x_i\,/\,\mathrm{cm}$",-20,20,.1,2)
    numeric("y",r"$y_i\,/\,\mathrm{cm}$",-20,20,.1,2)
    section("Messsonde")
    numeric("xp",r"$x\,/\,\mathrm{cm}$",-20,20,.1,2)
    numeric("yp",r"$y\,/\,\mathrm{cm}$",-20,20,.1,2)
    section("Vektoraddition")
    ttk.Radiobutton(panel,text="Pfeilkette",variable=method,value="chain",command=schedule).pack(anchor="w")
    parallel=ttk.Radiobutton(panel,text="Parallelogramm (2 Ladungen)",variable=method,value="parallel",command=schedule);parallel.pack(anchor="w")
    ttk.Checkbutton(panel,text="Einzelvektoren anzeigen",variable=single,command=schedule).pack(anchor="w")
    ttk.Checkbutton(panel,text="Resultierenden Vektor anzeigen",variable=total,command=schedule).pack(anchor="w")
    section("Neutralpunkte")
    ttk.Checkbutton(panel,text="Neutralpunkte anzeigen",variable=neutral,command=schedule).pack(anchor="w")
    def snap():
        if not roots:return
        p=min(roots,key=lambda p:np.linalg.norm(p-probe));probe[:]=p.tolist();sync("xp");sync("yp");schedule()
    snapbtn=ttk.Button(panel,text="Sonde zum nächsten Neutralpunkt",command=snap);snapbtn.pack(fill="x",pady=3)
    ttk.Label(panel,textvariable=neutralmsg,wraplength=263,font=("Arial",9)).pack(anchor="w")
    def reset():
        preset.set(DEFAULT);choose();method.set("chain");single.set(True);total.set(True);neutral.set(False);schedule()
    ttk.Button(panel,text="Zurücksetzen",command=reset).pack(fill="x",pady=5)
    ttk.Label(panel,text="Ladungen mit der Maus ziehen. Freie Stelle anklicken, um die Sonde zu versetzen.",wraplength=265,font=("Arial",9)).pack(anchor="w")
    footer=ttk.Label(root,textvariable=status,justify="left",padding=(14,6),wraplength=1100);footer.grid(row=2,column=0,columnspan=2,sticky="ew")
    root.bind("<Configure>",lambda e:footer.configure(wraplength=max(400,root.winfo_width()-32)) if e.widget==root else None)
    def move(event):
        if drag is None or fieldax is None:return
        x,y=np.clip(fieldax.transData.inverted().transform((event.x,event.y)),-LIMIT,LIMIT);x,y=round(float(x),2),round(float(y),2)
        if drag=="probe":probe[:]=[x,y];sync("xp");sync("yp")
        else:
            if all(i==drag or math.hypot(x-c[0],y-c[1])>=.5 for i,c in enumerate(charges)):
                charges[drag][:2]=[x,y];sync("x");sync("y");preset.set("Benutzerdefiniert")
        schedule()
    def press(event):
        nonlocal drag,selected
        if event.button!=1 or event.inaxes is not fieldax:return
        close=[math.hypot(event.xdata-c[0],event.ydata-c[1]) for c in charges]
        i=int(np.argmin(close))
        # Probe takes priority if visibly near it.
        if math.hypot(event.xdata-probe[0],event.ydata-probe[1])<=1.2:drag="probe"
        elif close[i]<=1.5:selected=i;drag=i;refresh()
        else:drag="probe"
        move(event)
    def release(event):
        nonlocal drag
        drag=None
    canvas.mpl_connect("button_press_event",press);canvas.mpl_connect("motion_notify_event",move);canvas.mpl_connect("button_release_event",release)
    refresh();root.mainloop()

class Tests(unittest.TestCase):
    def test_symmetric(self):
        c=[(-8,0,20),(8,0,20)];v=individual(c,(0,0));np.testing.assert_allclose(v.sum(axis=0),[0,0],atol=1e-13)
        p,s=neutral_points(c);np.testing.assert_allclose(p,[[0,0]],atol=1e-12)
    def test_dipole(self):
        c=[(-8,0,20),(8,0,-20)];v=individual(c,(0,0));self.assertGreater(v.sum(axis=0)[0],0);self.assertEqual(neutral_points(c)[0],[])
    def test_unequal(self):
        for c in [[(-4,0,20),(4,0,5)],[(-4,0,20),(4,0,-5)],[(0,-4,-5),(0,4,20)]]:
            p,s=neutral_points(c);self.assertEqual(len(p),1);np.testing.assert_allclose(individual(c,p[0]).sum(axis=0),[0,0],atol=1e-12)
    def test_random(self):
        rng=np.random.default_rng(16)
        for _ in range(400):
            q=rng.uniform(-50,50,4);pos=rng.uniform(-20,20,(4,2));p=rng.uniform(-20,20,2);c=np.column_stack([pos,q]);vs=individual(c,p)
            if vs is None:continue
            expected=np.array([K*qi*(p-z)/np.linalg.norm(p-z)**3 for qi,z in zip(q,pos)])
            np.testing.assert_allclose(vs,expected,rtol=1e-12,atol=1e-12)
            np.testing.assert_allclose(individual(c[:,[0,1,2]],p+np.array([0,0])),vs)
            np.testing.assert_allclose(individual(c[::-1],p).sum(axis=0),vs.sum(axis=0),atol=1e-10)
    def test_singular(self):
        self.assertIsNone(individual([(0,0,10),(1,0,0)],(0,0)))
        np.testing.assert_allclose(individual([(0,0,0),(1,0,0)],(0,0)),np.zeros((2,2)))
        self.assertEqual(neutral_points([(0,0,0),(1,0,0)])[1],"everywhere")
    def test_numeric(self):
        c=PRESETS["Vier gleiche Ladungen"][0];p,s=neutral_points(c);self.assertEqual(s,"numeric")
        self.assertTrue(any(np.linalg.norm(r)<1e-5 for r in p))
        for r in p:
            v=individual(c,r);self.assertLess(np.linalg.norm(v.sum(axis=0)),1e-7*np.sum(np.linalg.norm(v,axis=1)))
    def test_input(self):
        self.assertEqual(parse("-3,5",-20,20),-3.5)
        for s in ["nan","inf","oops","21",""]:self.assertIsNone(parse(s,-20,20))
    def test_formula_image(self):
        for i in range(1,5):
            for symbol,unit in [("Q","nC"),("x","cm"),("y","cm")]:
                im=formula_image(r"$%s_{%d}\,/\,\mathrm{%s}$"%(symbol,i,unit))
                self.assertEqual(im.mode,"RGBA")
                self.assertEqual(im.getextrema()[3],(0,255))
                self.assertEqual(im.getpixel((0,0))[3],0)
    def test_draw(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for c,p in PRESETS.values():
            for method in ["chain"]+(["parallel"] if len(c)==2 else []):
                fig=Figure(figsize=(9,6));FigureCanvasAgg(fig);roots,_=neutral_points(c);draw(fig,c,p,0,method,roots=roots);fig.canvas.draw()
        fig=Figure(figsize=(7,5));FigureCanvasAgg(fig);draw(fig,[(0,0,10),(4,0,10)],(0,0),0);fig.canvas.draw()
if __name__=="__main__":
    if "--test" in sys.argv:unittest.main(argv=[sys.argv[0]])
    else:launch()
