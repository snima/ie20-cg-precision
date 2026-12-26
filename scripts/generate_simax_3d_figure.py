"""IE-20. Illustrative transition surface. Nima Sahraneshinsamani."""
from generate_simax_overview_figures import np, sheet, inner, save, ink, sea, rust, grey
def profile(x,s):
    # K = n^2, illustrative horizon n^(-3/2), eps = horizon * exp(-s).
    return 4.5*x+s/np.log(2)+2.**x*inner(s,1)
def main():
    f=sheet('03    /    NEAR THE HORIZON','One transition, several dimensions',
            r'$K=n^2,\quad |\sigma|\leq 1$     •     Illustrative normalization $\widehat E=n^{-3/2},\ \varepsilon=\widehat E\,e^{-\sigma}$. The comparison constants are unknown.')
    a=f.add_axes([.018,.135,.48,.61],projection='3d',computed_zorder=False)
    x,s=np.meshgrid(np.linspace(5,11,97),np.linspace(-1,1,125))
    a.plot_surface(x,s,profile(x,s),cmap='viridis',edgecolor='none',alpha=.93,zorder=2)
    a.plot_surface(x,s,x*0+53,color=rust,alpha=.19,edgecolor='none',zorder=3)
    a.set(xlabel=r'$\log_2 n$',ylabel=r'$\sigma$',zlabel='Order expression',xlim=(5,11),ylim=(-1,1))
    a.set_box_aspect((1.3,1,.75),zoom=.9)
    a.view_init(24,-55)
    a.tick_params(labelsize=8,pad=1)
    b=f.add_axes([.558,.205,.405,.51])
    s=np.linspace(-1,1,1001)
    for x,c in [(5,ink),(9,sea),(11,'#744988')]:
        b.plot(s,profile(x,s),color=c,lw=2.3,label=rf'$n={2**x}$')
    b.axhline(53,lw=1.5,ls='--',color=rust)
    b.axhline(1024,color=grey,lw=.9,ls=":")
    b.text(-.94,1080,"1,024",color=grey)
    b.text(-.94,130,'53 bits',color=rust)
    b.set(xlim=(-1,1),ylim=(0,1630),xlabel=r'Log distance $\sigma$',ylabel='Illustrative order expression')
    b.set_yticks([0,400,800,1200,1600])
    b.grid(axis='y',color='#dfe6ea')
    b.legend(loc='upper left')
    save(f,'ie20_simax_3d_surface',
        r'The 53-bit plane marks the binary64 significand for orientation only. A crossing does not predict success or failure.')
if __name__=='__main__':main()
