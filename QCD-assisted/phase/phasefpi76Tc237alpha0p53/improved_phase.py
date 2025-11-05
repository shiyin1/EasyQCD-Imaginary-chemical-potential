#!/usr/bin/env python
# -*- coding: utf-8 -*-
# sphinx_gallery_thumbnail_number = 3

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter  # useful for `logit` scale
import matplotlib.ticker as ticker
import matplotlib as mpl

mpl.style.use('classic')

# Data for plotting
Tc_fit=np.loadtxt('Tc.dat')
Tup=np.loadtxt('Tminup.dat')
Tdown=np.loadtxt('Tmindown.dat')
muBfit=np.loadtxt('muBfit_data.dat')
muB=np.loadtxt('muB_data.dat')

# Create figure
fig=plt.figure(figsize=(4.5, 3.5))
#fig=plt.figure()
ax1=fig.add_subplot(111)
ax1.fill_between(muB,Tup,Tdown,edgecolor='None',facecolor='b',alpha=0.5,label=r'$\mathrm{QCD}-\mathrm{assisted\,\,LEFT\,\,crossover}$')
ax1.scatter(647,99,marker='*',color='r',s=50,alpha=1,label=r'$\mathrm{Critical\,\,end\,\,point}$')

ax1.axis([0,1000,0.,250])

ax1.set_xlabel('$\mu_B\,[\mathrm{MeV}]$', fontsize=14, color='black')
ax1.set_ylabel('$T\,[\mathrm{MeV}]$', fontsize=14, color='black')

ax1.legend(loc=0,fontsize=8,frameon=True,shadow=True,handlelength=3.,borderpad=0.5,borderaxespad=1,numpoints=1,scatterpoints=1)

for label in ax1.xaxis.get_ticklabels():
    label.set_fontsize(10)
for label in ax1.yaxis.get_ticklabels():
    label.set_fontsize(10)

fig.subplots_adjust(top=0.9, bottom=0.17, left=0.16, right=0.95, hspace=0.35,
                    wspace=0.35)

fig.savefig("improved_phase.pdf")
