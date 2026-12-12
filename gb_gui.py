"""Tkinter front end for the cubic symmetric tilt bicrystal generator."""
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from pathlib import Path
import math
import threading
import queue
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from generate_gb import MATERIALS, EAM_ARGS, STANDARD_ELEMENTS, material_warning, validate_material, generate, plot_model, save_model, model_tag, STRUCTURES, NEW_STRUCTURES, role_mapping, composition, DEFAULT_MATERIAL

from boundary_geometry import PRESETS, geometry, title

class App(ttk.Frame):
    def __init__(self,root):
        super().__init__(root,padding=12); self.pack(fill='both',expand=True)
        root.title('GB Generator v1.5 — Cubic [001]/[110]/[111] symmetric tilt'); root.geometry('1120x940'); root.minsize(880,870)
        self.columnconfigure(1,weight=1); self.rowconfigure(0,weight=1)
        self.v={k:tk.StringVar(value=str(v)) for k,v in dict(axis='001',structure='FCC',element='Al',arg='Mishin',potential='EAM',a=4.049,m=3,n=1,nx=2,ny=2,nz=3,sx=0,sy=0,gap=0,cutoff=1.8).items()}
        self.advanced=tk.BooleanVar(value=False); self.model=None; self.busy=False; self.q=queue.Queue()
        left=ttk.Frame(self); left.grid(row=0,column=0,sticky='ns',padx=(0,14))
        right=ttk.Frame(self); right.grid(row=0,column=1,sticky='nsew'); right.rowconfigure(0,weight=1); right.columnconfigure(0,weight=1)
        def frame(name):
            f=ttk.LabelFrame(left,text=name,padding=7); f.pack(fill='x',pady=(0,7)); f.columnconfigure(1,weight=1); return f
        def field(f,row,label,key,choices=None):
            ttk.Label(f,text=label).grid(row=row,column=0,sticky='w',padx=(0,10),pady=1)
            w=ttk.Combobox(f,textvariable=self.v[key],values=choices,state='readonly',width=13) if choices else ttk.Entry(f,textvariable=self.v[key],width=15)
            w.grid(row=row,column=1,sticky='ew',pady=1); return w
        f=frame('Crystal and material')
        st=field(f,0,'Crystal structure','structure',list(STRUCTURES)); self.elementbox=field(f,1,'Material / site roles','element',STANDARD_ELEMENTS['FCC']); self.argbox=field(f,2,'Potential ARG','arg',list(EAM_ARGS)); field(f,3,'Lattice constant (Å)','a'); self.potbox=field(f,6,'Potential','potential')
        st.bind('<<ComboboxSelected>>',self.structure_changed)
        self.elementbox.bind('<<ComboboxSelected>>',self.material_changed)
        ttk.Checkbutton(f,text='Allow non-standard structures',variable=self.advanced,command=self.mode_changed).grid(row=4,column=0,columnspan=2,sticky='w')
        self.warning=tk.StringVar(); ttk.Label(f,textvariable=self.warning,foreground='#a34e00',wraplength=300).grid(row=5,column=0,columnspan=2,sticky='w')
        f=frame('Boundary geometry')
        axisbox=field(f,0,'Rotation axis','axis',list(PRESETS)); axisbox.bind('<<ComboboxSelected>>',self.axis_changed)
        self.preset=ttk.Combobox(f,state='readonly',values=[title(*p) for p in PRESETS["001"]],width=32); self.preset.grid(row=1,column=0,columnspan=2,sticky='ew',pady=3); self.preset.current(0); self.preset.bind('<<ComboboxSelected>>',self.select_preset)
        field(f,2,'m','m'); field(f,3,'n','n'); self.geom=tk.StringVar(); ttk.Label(f,textvariable=self.geom,wraplength=300).grid(row=4,column=0,columnspan=2,sticky='w')
        f=frame('Cell repeats (x: GB, y: axis, z: per grain)')
        for i,k in enumerate(('nx','ny','nz')): field(f,i,k,k)
        f=frame('Interface settings (Å)')
        for i,(label,k) in enumerate([('Shift x','sx'),('Shift y','sy'),('Extra gap per interface','gap'),('Removal cutoff (0 = off)','cutoff')]): field(f,i,label,k)
        self.summary=tk.StringVar(); ttk.Label(left,textvariable=self.summary,wraplength=310,justify='left').pack(fill='x',pady=3)
        self.gen=ttk.Button(left,text='Generate / preview',command=self.start); self.gen.pack(fill='x',pady=3)
        self.save=ttk.Button(left,text='Save CONFIG + XYZ + CSV + PNG + JSON',command=self.export,state='disabled'); self.save.pack(fill='x',pady=3)
        self.status=tk.StringVar(value='Set parameters, then generate.'); ttk.Label(right,textvariable=self.status,wraplength=630,justify='left').grid(row=2,column=0,sticky='ew',pady=5)
        self.fig=Figure(figsize=(6,5),dpi=100); self.ax=self.fig.add_subplot(); self.ax.set_axis_off(); self.ax.text(.5,.5,'Generated atom positions will appear here',ha='center',va='center',transform=self.ax.transAxes)
        self.canvas=FigureCanvasTkAgg(self.fig,master=right); self.canvas.get_tk_widget().grid(row=0,column=0,sticky='nsew'); toolbar=ttk.Frame(right); toolbar.grid(row=1,column=0,sticky='ew'); NavigationToolbar2Tk(self.canvas,toolbar)
        for var in self.v.values(): var.trace_add('write',self.changed)
        self.material_changed(initial=True); self.changed(); self.after(100,self.poll)
    def structure_changed(self,event=None):
        # SC is a deliberately hypothetical geometry, available in advanced mode.
        if self.v['structure'].get() == 'SC': self.advanced.set(True)
        self.refresh_elements(reset=True)
    def mode_changed(self):
        if not self.advanced.get() and self.v['structure'].get() == 'SC':
            self.v['structure'].set('FCC')
        self.refresh_elements()
    def refresh_elements(self,reset=False):
        st=self.v['structure'].get()
        choices=STANDARD_ELEMENTS[st] if st in NEW_STRUCTURES else (list(EAM_ARGS['GEAM']) if self.advanced.get() else STANDARD_ELEMENTS[st])
        self.elementbox.configure(values=choices,state='normal' if self.advanced.get() and st in NEW_STRUCTURES else 'readonly')
        old=self.v['element'].get()
        default=DEFAULT_MATERIAL[st]
        if old not in choices or (reset and not self.advanced.get()):
            self.v['element'].set(default)
        self.material_changed(initial=(old==self.v['element'].get()))
        if reset: self.v['cutoff'].set('0' if st in NEW_STRUCTURES else '1.8')
    def material_changed(self,event=None,initial=False):
        el=self.v['element'].get(); st=self.v['structure'].get()
        if st in NEW_STRUCTURES:
            self.argbox.configure(values=['UNSET'],state='normal'); self.potbox.configure(state='normal')
            if not initial:
                self.v['arg'].set('UNSET'); self.v['potential'].set('UNSET')
                if el in MATERIALS: self.v['a'].set(str(MATERIALS[el]))
            roles=', '.join(sorted({row[0] for row in STRUCTURES[st].basis}))
            self.warning.set(f'Geometry only. Custom material: enter {roles} symbols separated by commas. Sigma refers to parent Bravais lattice.')
        else:
            choices=[k for k,v in EAM_ARGS.items() if el in v]; self.argbox.configure(values=choices,state='readonly'); self.potbox.configure(state='readonly'); self.v['potential'].set('EAM')
            if self.v['arg'].get() not in choices: self.v['arg'].set(choices[0])
            if not initial: self.v['a'].set(str(MATERIALS[el]))
            self.warning.set(material_warning(st,el))
    def axis_changed(self,event=None):
        axis=self.v["axis"].get(); self.preset.configure(values=[title(*p,axis) for p in PRESETS[axis]]); self.preset.current(0); self.select_preset()
    def select_preset(self,event=None):
        m,n=PRESETS[self.v["axis"].get()][self.preset.current()]; self.v['m'].set(str(m)); self.v['n'].set(str(n))
    def params(self):
        v=self.v; d={k:int(v[k].get()) for k in ('m','n','nx','ny','nz')}; d.update({k:float(v[k].get()) for k in ('a','gap','cutoff')}); d['structure']=v['structure'].get(); d['axis']=v['axis'].get(); d['shift']=(float(v['sx'].get()),float(v['sy'].get())); return d
    def changed(self,*args):
        self.save.configure(state='disabled'); self.model=None
        if not self.busy: self.status.set('Parameters changed. Generate a new model.')
        try:
            d=self.params(); m,n,a=d['m'],d['n'],d['a']; axis=d['axis']; geo=geometry(m,n,axis)
            assert a>0 and min(d['nx'],d['ny'],d['nz'])>=1 and d['gap']>=0
            px,py,pz=[a*x for x in geo['lengths']]; self.geom.set(title(m,n,axis)); self.preset.set(title(m,n,axis) if (m,n) in PRESETS[axis] else 'Custom (m,n)'); self.summary.set(f"Cell: {d['nx']*px:.2f} × {d['ny']*py:.2f} × {2*d['nz']*pz+2*d['gap']:.2f} Å\nAtoms before removal: {2*len(STRUCTURES[d['structure']].basis)*d['nx']*d['ny']*d['nz']*geo['volume']:,}\nTwo periodic interfaces; rotation axis = y.")
        except (ValueError,AssertionError,OverflowError): self.geom.set('Use coprime nonnegative m,n; [001]: m >= n.'); self.summary.set('Invalid or incomplete input.')
    def start(self):
        if self.busy:return
        try:
            d=self.params(); mat=(self.v['element'].get(),self.v['potential'].get(),self.v['arg'].get()); role_mapping(d['structure'],mat[0])
            if d['structure'] not in NEW_STRUCTURES: validate_material(*mat)
            if not self.advanced.get() and mat[0] not in STANDARD_ELEMENTS[d['structure']]: raise ValueError('Enable advanced mode for non-standard structures.')
        except Exception as e: messagebox.showerror('Invalid input',str(e)); return
        self.busy=True; self.gen.configure(state='disabled'); self.save.configure(state='disabled'); self.status.set('Generating…'); snapshot=tuple(v.get() for v in self.v.values())
        def work():
            try: self.q.put((generate(**d),d,mat,snapshot,None))
            except Exception as e: self.q.put((None,d,mat,snapshot,str(e)))
        threading.Thread(target=work,daemon=True).start()
    def poll(self):
        try:
            model,d,mat,snapshot,err=self.q.get_nowait(); self.busy=False; self.gen.configure(state='normal')
            if err: self.status.set('Generation failed.'); messagebox.showerror('Generation failed',err)
            elif snapshot!=tuple(v.get() for v in self.v.values()): self.status.set('Inputs changed during generation. Generate again.')
            else:
                self.model=(model,d,mat); r,g,H,info=model; self.ax.set_axis_on(); plot_model(self.ax,r,g,H,info,d['a']); self.fig.subplots_adjust(left=.15,right=.94,bottom=.13,top=.90); self.canvas.draw()
                self.status.set(f"Generated {info['atoms']:,} atoms; removed {info['removed']}. Minimum distance: {info['min_before_A']:.3f} → {info['min_after_A']:.3f} Å. Unrelaxed structure."); _,before,after=composition(info,mat[0]); self.status.set(self.status.get()+f'\nComposition (before → after): {before} → {after}'+ ('\nCAUTION: relative composition changed.' if len(before)>1 and any(before[k]*sum(after.values())!=after[k]*sum(before.values()) for k in before) else '')); self.save.configure(state='normal')
        except queue.Empty: pass
        self.after(100,self.poll)
    def export(self):
        if self.model is None:return
        folder=filedialog.askdirectory(title='Select output directory');
        if not folder:return
        (r,g,H,info),d,mat=self.model
        tag=model_tag(info,mat[0],mat[2]); files=[Path(folder)/f'CONFIG.{tag}']+[Path(folder)/f'{tag}.{ext}' for ext in ('csv','png','json','xyz')]
        if any(p.exists() for p in files) and not messagebox.askyesno('Overwrite files?','Existing model files will be replaced. Continue?'):return
        try: path=save_model(folder,r,g,H,info,d['a'],*mat); self.status.set(f'Saved: {path}'); messagebox.showinfo('Saved',str(path))
        except Exception as e: messagebox.showerror('Save failed',str(e))

if __name__=='__main__':
    root=tk.Tk(); App(root); root.mainloop()
