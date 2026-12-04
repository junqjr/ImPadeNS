#!/usr/bin/env python3
"""Regenerate the figures of the documentation (run from docs/images)."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
# staggered grid
fig, ax = plt.subplots(figsize=(7.6,4.2))
for i in range(0,4):
    ax.plot([i-0.5,i-0.5],[-0.5,2.9],color='0.75',lw=0.8)
for j in range(0,4):
    ax.plot([-0.5,2.9],[j-0.5,j-0.5],color='0.75',lw=0.8)
I,J=np.meshgrid(range(0,3),range(0,3))
ax.plot(I.ravel(),J.ravel(),'o',color='k',ms=7,label=r'rho-node $(i,j)$: $\sqrt{g}\rho,\ \sqrt{g}E$')
ax.plot((I-0.5).ravel(),J.ravel(),'>',color='C0',ms=7,label=r'u-node $(i-\frac{1}{2},j)$: $\sqrt{g}\rho u^1$')
ax.plot(I.ravel(),(J-0.5).ravel(),'^',color='C3',ms=7,label=r'v-node $(i,j-\frac{1}{2})$: $\sqrt{g}\rho u^2$')
ax.plot((I-0.5).ravel(),(J-0.5).ravel(),'s',color='C2',ms=5,mfc='none',label=r'corner $(i-\frac{1}{2},j-\frac{1}{2})$: $\tau^{12}$')
ax.fill_between([-0.6,3.0],-0.62,-0.5,color='0.3')
ax.text(1.2,-0.78,r'wall at $j=\frac{1}{2}$ (v-node row $j=1$)',ha='center',fontsize=9)
ax.set_xlim(-0.8,3.0); ax.set_ylim(-0.95,2.95); ax.set_aspect('equal')
ax.set_xticks([0,1,2]); ax.set_xticklabels(['i=1','i=2','i=3'])
ax.set_yticks([0,1,2]); ax.set_yticklabels(['j=1','j=2','j=3'])
ax.set_xlabel(r'$\xi^1$'); ax.set_ylabel(r'$\xi^2$')
ax.legend(loc='center left',bbox_to_anchor=(1.02,0.5),fontsize=8,ncol=1,frameon=False)
fig.tight_layout()
for ext in ('svg','pdf'): fig.savefig(f'staggered_grid.{ext}',bbox_inches='tight')
# hermite cell
fig, ax = plt.subplots(figsize=(4.4,4.0))
ax.plot([-.5,.5,.5,-.5,-.5],[-.5,-.5,.5,.5,-.5],'k-')
for (x,y,lab) in [(-.5,-.5,r'$(i_p,j_p)$'),(.5,-.5,r'$(i_p{+}1,j_p)$'),(-.5,.5,r'$(i_p,j_p{+}1)$'),(.5,.5,r'$(i_p{+}1,j_p{+}1)$')]:
    ax.plot(x,y,'ko',ms=8)
    ax.annotate('',xy=(x+0.18,y),xytext=(x,y),arrowprops=dict(arrowstyle='->',color='C0'))
    ax.annotate('',xy=(x,y+0.18),xytext=(x,y),arrowprops=dict(arrowstyle='->',color='C3'))
    ax.text(x, y-0.12 if y<0 else y+0.08, lab, ha='center',fontsize=8)
ax.plot(0,0,'+',color='0.5'); ax.plot(0.18,0.27,'*',color='C2',ms=12)
ax.text(0.22,0.3,r'receiver $(\xi,\eta)$',fontsize=9,color='C2')
ax.text(0.02,-0.06,'cell centre',fontsize=7,color='0.4')
ax.text(-0.33,-0.38,r'$f,\ \partial f/\partial\xi,\ \partial f/\partial\eta$ at each corner',fontsize=8)
ax.set_xlim(-.8,.8); ax.set_ylim(-.75,.75); ax.set_aspect('equal'); ax.axis('off')
fig.tight_layout()
for ext in ('svg','pdf'): fig.savefig(f'hermite_cell.{ext}',bbox_inches='tight')
# overset NACA0012 grid picture, drawn by the case generator
import os, shutil, subprocess, sys, tempfile
here = os.path.dirname(os.path.abspath(__file__))
gen = os.path.join(here, '..', '..', 'cases', 'naca0012', 'make_naca0012_overset.py')
with tempfile.TemporaryDirectory() as d:
    subprocess.run([sys.executable, gen, '--preset', 'supersonic', '-o', d], check=True, stdout=subprocess.DEVNULL)
    shutil.copy(os.path.join(d, 'overset_grid.png'), 'overset_naca0012.png')
