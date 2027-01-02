"""Optional plot. Run from simulations with Matplotlib installed."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from nova_20261226_vehicles import dot, form, probe, step, K, RANGE, SITES

mpl.rcParams.update({'svg.hashsalt': 'vehicles', 'svg.fonttype': 'none',
                     'font.family': 'DejaVu Sans', 'font.size': 10,
                     'text.color': '#192f40', 'axes.labelcolor': '#192f40',
                     'xtick.color': '#425969', 'ytick.color': '#425969'})
p, h = form(1024, 444415, .01, K, RANGE, .65)
i = np.flatnonzero(probe(p, h, .01, K, RANGE, .65)[0])[0]
p, h = p[[i]], h[[i]]
rot = np.exp(-1j*np.angle(h.mean()))
p, h = (p-p.mean())*rot, h*rot
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={'width_ratios':[4, 6]})
fig.subplots_adjust(left=.03, right=.97, bottom=.21, top=.74, wspace=.28)
fig.text(.04,.9,'Two straight drives, one steering response',fontsize=17,weight='bold')
fig.text(.04,.824,'First passing pair   /   seed 444415   /   the field reverses every three time units')
a.set_aspect('equal')
a.set(xlim=(-2.2, 2.2), ylim=(-1.5, 1.5))
a.axis('off')
for x, u in zip(p[0], h[0]):
    color = '#b24426' if x.imag>0 else '#076764'
    for z in x+SITES*u:
        a.add_patch(Circle((z.real, z.imag), .5, fc=color, ec='white', lw=1))
    a.arrow(x.real-.65, x.imag, 1.3 if x.imag>0 else .87, 0, color='white',
            width=.032, head_width=.19, head_length=.18, length_includes_head=True)
a.text(0,1.16,'Higher input  /  faster drive',color='#b24426',ha='center',weight='bold')
a.text(0,-1.3,'Lower input  /  slower drive',color='#076764',ha='center',weight='bold')
fig.text(.2,.08,'Geometry at the start of the probe',ha='center')
for k, color in [(0, '#82929b'), (K, '#173f65')]:
    q, u = p.copy(), h.copy()
    values = [0.]
    for j, direction in enumerate([1,-1,1,-1]):
        if k:
            b.axvspan(j*3,j*3+3,color=('#fcece7' if direction>0 else '#e0f3ef'))
            b.text(j*3+1.5, 1.5,'Left high' if direction>0 else 'Right high',ha='center',fontsize=9)
        for _ in range(300):
            step(q,u,.01,k,1+np.tanh(dot(q,.30j*direction)))
            values.append(np.angle(u.mean(), deg=True))
    b.plot(np.arange(1201)*.01,values,color=color,lw=2.4 if k else 1.5,
           ls='-' if k else '--',label='Intact' if k else 'Attraction removed')
b.set(xlim=(0,12),ylim=(-12,3),xticks=[0,3,6,9,12],yticks=[-10,-5,0],
      ylabel='Heading change (degrees)',xlabel='Time from probe onset')
b.spines[['top','right','bottom','left']].set_visible(False)
b.legend(loc='lower center',bbox_to_anchor=(.5,.99),ncol=2,frameon=False,fontsize=9)
fig.savefig(Path(__file__).with_suffix('.svg'), metadata={'Date':None})
