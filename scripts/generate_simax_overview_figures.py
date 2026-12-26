"""IE-20. Illustrations of order expressions, not safe bit thresholds.
Nima Sahraneshinsamani
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

out=Path(__file__).resolve().parents[1]/'figures'
ink='#132f44'
sea='#00716d'
rust='#b84e1d'
grey='#496479'
pale='#e6f4f2'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#869da9',
    'xtick.color':grey,'ytick.color':grey,'legend.frameon':False,
    'axes.titleweight':'bold','axes.titlecolor':ink,'axes.titlepad':11,
    'mathtext.fontset':'dejavusans'})
def sheet(number,title,subtitle):
    fig=plt.figure(figsize=(12,5.9))
    fig.text(.067,.941,'IE-20    /    KRYLOV FIELD GUIDE                                      '+number,
             fontsize=10,color=sea,weight='bold')
    fig.text(.067,.86,title,weight='bold',fontsize=18)
    fig.text(.067,.803,subtitle,fontsize=11,color=grey)
    return fig
def save(fig,file,note):
    fig.text(.067,.039,note,color=grey,fontsize=10)
    fig.savefig(out/(file+'.png'),dpi=180,facecolor='white',metadata={'Author':'Nima Sahraneshinsamani'})
    plt.close(fig)
def inner(s,v):
    return np.minimum(1,np.sqrt(np.maximum(s,0)/(1+v)))
def charts():
    f=sheet('01    /    SCALING','Where the short expression stops',
            'Three growth scales and the transition factor in Theorem 1.1')
    a=f.add_axes([.08,.195,.38,.48])
    b=f.add_axes([.57,.195,.395,.48])
    x=np.arange(4,22)
    n=2.**x
    for curve,c,lab in [(np.log2(n),ink,r'$\log_2 n$'),(n,sea,r'$n$'),
                        (n*np.log2(n),rust,r'$n\,\log_2 n$')]:
        a.semilogy(x,curve,color=c,label=lab,lw=2.4)
    a.legend(loc='upper left')
    a.set(xlim=(4,21),xlabel=r'$\log_2 n$',ylabel='Reference scale')
    a.set_title('A    Dimension dependence',loc='left')
    s=np.linspace(-.5,4.5,1001)
    for v,c,lab in [(0,rust,r'$\nu\to 0$'),(1,sea,r'$\nu=1$'),(3,ink,r'$\nu=3$')]:
        b.plot(s,inner(s,v),color=c,label=lab,lw=2.4)
    b.axvline(0,color=grey,lw=.9,ls=':')
    b.legend(loc='lower right')
    b.set(xlim=(-.5,4.5),ylim=(-.04,1.08),xlabel=r'Log distance $\sigma$',ylabel=r'$C_\sigma$')
    b.set_title('B    Dimensionless transition factor',loc='left')
    for ax in [a,b]:ax.grid(axis='y',color='#dde6e7',lw=.8)
    save(f,'ie20_simax_unbounded_collapse',
         r'At $K=n^3,\ \varepsilon=n^{-2}$ the outer term raises the order to $n\log n$. The transition factor alone is bounded by one.')
    f=sheet('02    /    PARAMETER MAP','Inside and outside the transition band',
            r'$n=1{,}000$     •     Solid lines use the exact definition of $m_*$. The dashed horizon and the color field use a proxy.')
    a=f.add_axes([.08,.195,.74,.535])
    x,y=np.meshgrid(np.linspace(2,12,601),np.linspace(1,16,601))
    K,eps,n=10.**x,10.**(-y),1000.
    k=np.sqrt(K)
    v=n/k
    z=1/(eps*k**1.5)
    ms=np.minimum(k*np.log(2+z),eps**(-2/3))
    U=np.minimum(z/v**1.5,(np.log(3+z*np.sqrt(v))/v)**2)
    assert np.max(U[n>=ms/15])<900 and U.max()>900
    log_inv=2*(n+1)*np.arctanh(1/k)+1.5*np.log(np.minimum(n,k))
    proxys=-np.log(eps)-log_inv
    expr=np.log2(n*K/eps)+n*inner(proxys,v)+n*np.maximum(0,np.log(U/900))
    cmap=LinearSegmentedColormap.from_list('field',[pale,'#abd4cd','#5fa89f','#2a717c',ink])
    im=a.pcolormesh(x,y,np.log2(expr),cmap=cmap,shading='auto',rasterized=True)
    a.contour(x,y,ms/n,levels=[1/3,15],colors=[ink,'white'],linewidths=2)
    a.contour(x,y,proxys,levels=[0],colors=['#faab48'],linestyles='--',linewidths=2.1)
    for x0,y0,txt in [(4.55,2.4,r'$n\geq 3m_*$'),(4.85,12,'Band'),(9.3,13,r'$n\leq m_*/15$')]:
        a.text(x0,y0,txt,fontsize=11,ha='center',va='center',bbox=dict(fc='white',ec='none',alpha=.95,pad=4))
    a.set(xlim=(2,12),ylim=(1,16),xlabel=r'$\log_{10} K$',ylabel=r'$-\log_{10}\varepsilon$')
    cb=f.colorbar(im,cax=f.add_axes([.847,.195,.019,.535]))
    cb.set_label(r'$\log_2$ of illustrative order expression',labelpad=9)
    save(f,'ie20_simax_Keps_lookup',
         r'Proxy $\widehat E=\min(n,\sqrt{K})^{-3/2}\exp[-2(n+1)\,\mathrm{artanh}(1/\sqrt{K})]$. Includes the outer term. No certified bit thresholds.')
if __name__=='__main__':charts()
