"""Build the research figure from the checked summary tables."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

ROOT=Path(__file__).resolve().parent


def load(name):
    return np.atleast_1d(np.genfromtxt(ROOT/name,delimiter=',',names=True,encoding='utf8',dtype=None))


def point(ax,x,y,lo,hi,**kwargs):
    ax.errorbar(x,y,yerr=np.array([y-lo,hi-y]).reshape(2,-1),fmt='o',capsize=3,lw=1.4,**kwargs)


def plot():
    orig=load('larger-width-results.csv')
    confirm=load('confirmation-128-results.csv')[0]
    old=load('../signals/confirmation_bounds.csv')[-1]
    pairs=load('paired-results.csv')
    fig,axes=plt.subplots(1,2,figsize=(9.2,3.9),layout='constrained')
    ax=axes[0]
    ax.axhline(.6,color='#6c7380',ls='--',lw=1)
    point(ax,0,old['agreement'],old['lower'],old['upper'],color='#64748b')
    point(ax,np.arange(1,4),orig['agreement'],orig['lower'],orig['upper'],color='#14796f')
    point(ax,4,confirm['agreement'],confirm['lower'],confirm['upper'],color='#734d97')
    ax.set(xticks=range(5),xticklabels=['64\nprior','80','96','128','128\nfresh'],ylim=(.44,.78),
           ylabel='Median-label agreement',xlabel='Mesh width',title='First connected 16-fuse crack')
    ax=axes[1]
    ax.axhline(.2,color='#6c7380',ls='--',lw=1)
    for L,offset,color in ((32,-.08,'#14796f'),(64,.08,'#734d97')):
        rows=pairs[pairs['L']==L]
        point(ax,np.arange(3)+offset,rows['flip'],rows['lower'],rows['upper'],color=color,label=f'Width {L}')
    ax.set(xticks=range(3),xticklabels=['Four-fuse\nrun','8 × 8 tile','16 × 16 tile'],ylim=(0,.48),
           ylabel='Global label flips',xlabel='Replacement region',title='Changing a hidden weak region')
    ax.legend(loc='upper left',frameon=False)
    for ax in axes:
        ax.spines[['top','right']].set_visible(False)
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.grid(axis='y',alpha=.12)
        ax.set_axisbelow(True)
    fig.savefig(ROOT/'inspection-results.png',dpi=190)
    plt.close(fig)


if __name__=='__main__':
    plot()
