"""Same figure templates as the pooled paper, evaluated for three fitted comparisons."""
import csv
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon
from matplotlib.ticker import PercentFormatter, ScalarFormatter
from matplotlib.backends.backend_pdf import PdfPages

root=Path(__file__).resolve().parents[1]/'results'
for folder in ('preview','figures'):
    (root/folder).mkdir(exist_ok=True)
def read(name):
    with (root/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))
est={r['key']:r for r in read('estimates')}
conf=read('confounding')
checks=read('timing_checks')
assert [r['key'] for r in conf]==['behavior','gay','behavior_het']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':11,'svg.fonttype':'none','pdf.fonttype':42})
shares=[.01,.015,.025,.05,.10]
navy='#25364B'
styles=[(0,(12,3)),(0,(8,3)),(0,(5,2.5)),(0,(3,2)),(0,(1,2))]
band_colors=['#E5F0ED','#CDDFDA','#AFCBC3','#8FB5AA','#6E9C90','#4E8074']
blue=['#E6EDF3','#CBDCE8','#A8C3D7','#7FA5C1','#557F9F','#365B78']
edges=[0,.1,.25,.5,.75,.9,1.]
labels=['90% before 18','75% before 18','50% each','75% adult','90% adult']
behavior='lifetime male–male sexual behavior'
names=['Lifetime male–male sexual behavior','Gay versus heterosexual identity',
       'Lifetime male–male sexual behavior\namong heterosexual-identifying men']
def style(ax):
    ax.grid(False)
    ax.spines[['top','right']].set_visible(False)
    ax.spines[['left','bottom']].set_color('#9AA3AA')

def timing_pair(b,a,j,joined):
    item=conf[j]
    k=item['key']
    m=float(item['circumcised'])
    common=float(est[k]['estimate'])
    q=m/(m+common*(1-m))
    def R(x):
        return (x/(1-x))*((1-q)/q)
    def prob(A):
        return A*q/(1-q+A*q)
    def boundary(x,t):
        if t==0:return np.full_like(x,m)
        if t==1:return np.full_like(x,q)
        return m-t*(m-q)*(x-m)/(x-q-t*(m-q))
    # Work in probability space. The second branch is the transpose with
    # complementary excess fractions. Map both to ORs with the same weights.
    for is_or,ax in enumerate((b,a)):
        xmax=prob(250.) if is_or else 1
        ymax=prob([1.62,1.95,2.0][j]) if is_or else [.07,.034,.029][j]
        X=R if is_or else (lambda z:100*z)
        for side in [0,1]:
            u=np.linspace(m,xmax if side==0 else ymax,1900)
            B=[boundary(u,t) for t in (edges if side==0 else list(reversed(edges)))]
            for v,w,c in zip(B,B[1:],band_colors):
                if side==0:ax.fill_between(X(u),X(v),X(w),color=c,alpha=.65,lw=0,zorder=0)
                else:ax.fill_betweenx(X(u),X(v),X(w),color=c,alpha=.65,lw=0,zorder=0)
            for i,v in enumerate(B[1:-1]):
                x,y=(u,v) if side==0 else (v,u)
                f=(m-y[1:])/(x[1:]-y[1:])
                assert np.allclose(f*(x[1:]-q)/(m-q),edges[i+1],atol=1e-9)
                ax.plot(X(x),X(y),color='#777777',lw=.65,zorder=1)
                if side:continue
                below=i in [2,3]
                # Preserve the old labels, moving only those crossed by a new curve.
                right=235 if is_or else 98
                if j==1 and not is_or and i==3:below=False
                if j==1 and not is_or and i==4:below=True
                if j==2 and not is_or and i==4:right=85
                if j in (1,2) and is_or and i==4:right=104
                label=labels[i]
                if not is_or and i==0:
                    label='90% of modeled excess comes from\ncircumcision before age 18'
                offset=(X(ymax)-X(q))*(.011 if below else .009)
                if j==1 and not is_or and i==3:offset*=2.25
                ax.text(right,np.interp(right,X(x),X(y))+(-offset if below else offset),
                        label,fontsize=8,color='#555555',ha='right',va='top' if below else 'bottom')
        for s,ls in zip(shares,styles):
            endpoint=q+(m-q)/s
            x=np.unique(np.r_[np.linspace(q,min(xmax,endpoint),1201),m])
            y=(m-s*x)/(1-s)
            assert y.min()>=q-1e-12 and np.max(abs(s*x+(1-s)*y-m))<1e-12
            v=next(a0 for a0 in checks if a0['key']==k and float(a0['assumed_adult_share'])==s)
            assert np.isclose(float(v['before18_only_OR']),R(y[0]))
            if endpoint<=1:
                assert np.isclose(endpoint,float(v['adult_only_required']))
                assert np.isclose(R(endpoint),float(v['adult_only_OR']))
            else: assert v['adult_only_feasible']=='FALSE'
            ax.plot(X(x),X(y),color=navy,lw=1.8,ls=ls)
            if not is_or or endpoint<=xmax:
                ax.plot(X(x[-1]),X(y[-1]),'o',color=navy,ms=4.5,clip_on=False,zorder=6)
            else:
                ax.annotate('',xy=(260,X(y[-1])),xytext=(220,X((m-s*prob(220))/(1-s))),
                            annotation_clip=False,zorder=6,arrowprops=dict(arrowstyle='->',color=navy,lw=1.8,mutation_scale=17,clip_on=False))
        style(ax)
        ax.set_xlim(X(q),X(xmax))
        ax.set_ylim(X(q),X(ymax))
    a.set_xscale('log')
    a.set_xticks([1,2,5,10,20,50,100,250])
    a.xaxis.set_major_formatter(ScalarFormatter())
    a.minorticks_off()
    a.set_xlabel('Odds ratio among men circumcised as adults\n(logarithmic scale)')
    a.set_ylabel('Odds ratio among men circumcised before 18')
    b.set_xticks([5,20,40,60,80,100])
    b.set_yticks([[5,5.5,6,6.5,7],[1.8,2.2,2.6,3,3.4],[1.5,1.8,2.1,2.4,2.7]][j])
    b.xaxis.set_major_formatter(PercentFormatter(100,decimals=0))
    b.yaxis.set_major_formatter(PercentFormatter(100,decimals=1))
    b.set_xlabel('Probability among men circumcised as adults')
    b.set_ylabel('Probability among men circumcised before 18')
    pair=['AB','CD','EF'][j if joined else 0]
    comparison=['lifetime male–male sexual behavior\nin circumcised men',
                'gay versus heterosexual identity\nin circumcised men',
                'lifetime male–male sexual behavior\nin circumcised heterosexual-identifying men'][j]
    contrast=['lifetime male–male sexual behavior\nin circumcised men versus intact men',
              'gay versus heterosexual identity\nin circumcised men versus intact men',
              'lifetime male–male sexual behavior\nin circumcised versus intact heterosexual-identifying men'][j]
    b.set_title(pair[0]+'  Adjusted probability of '+comparison,fontsize=12,pad=14)
    a.set_title(pair[1]+'  Adjusted odds ratio of '+contrast,fontsize=12,pad=14)

def timing(indices):
    n=len(indices)
    fig,axes=plt.subplots(n,2,figsize=(15.8,5.8*n),squeeze=False)
    fig.subplots_adjust(left=.065,right=.84,bottom=.16/n,top=1-.15/n,wspace=.25,hspace=.31/.69)
    for (b,a),j in zip(axes,indices):
        timing_pair(b,a,j,n>1)
    cl=[Line2D([0],[0],color=navy,lw=1.8,ls=ls,label=f'{100*f:g}%'+('*' if f==.015 else '')) for f,ls in zip(shares,styles)]
    legend=fig.legend(handles=cl,loc='center left',bbox_to_anchor=(.865,.5+.01/n),ncol=1,frameon=False,
        title='Assumed percentage of\ncircumcisions performed\nin adulthood',fontsize=10,title_fontsize=10,handlelength=4,labelspacing=1.8,borderaxespad=0)
    legend.get_title().set_multialignment('center')
    legend.get_title().set_horizontalalignment('center')
    fig.canvas.draw()
    box=legend.get_window_extent().transformed(fig.transFigure.inverted())
    fig.text((box.x0+box.x1)/2,.5-.265/n,'*Extrapolated from 1996\nU.S. procedure counts\n(Owings & Kozak, 1998; NCHS).',
             ha='center',multialignment='center',va='top',fontsize=8,color='#4B555F',linespacing=1.4)
    return fig

def clip(poly,fun):
    result=[]
    for u,v in zip(poly,poly[1:]+poly[:1]):
        a,b=fun(*u),fun(*v)
        if a>=0: result.append(u)
        if (a>=0)!=(b>=0): result.append(u+(v-u)*a/(a-b))
    return result

def draw_factor(ax,j,joined):
    a,b,gap=[float(conf[j][k]) for k in ('intact','circumcised','gap')]
    levels=[100*gap,5,10,20,40,80,100]
    ax.set_facecolor('#E9ECEF')
    # Exact vector polygons for the original six increase bands.
    poly=[np.array(x,dtype=float) for x in ((0,0),(1,0),(1,1),(0,1))]
    feas=clip(clip(poly,lambda x,y:a*y-b*x),lambda x,y:(1-a)*y-(1-b)*x-gap)
    for lo,hi,c in zip(levels,levels[1:],blue):
        band=clip(clip(feas,lambda x,y:hi*(y-x)-100*gap),lambda x,y:100*gap-lo*(y-x))
        for x,y in band:
            d=gap/(y-x)
            assert lo-1e-7<=100*d<=hi+1e-7 and a-x*d>=-1e-9 and a+(1-x)*d<=1+1e-9
        ax.add_patch(Polygon(band,fc=c,lw=0))
    for pp in levels[1:-1]:
        d=pp/100
        lo=max(0,(a+d-1)/d)
        hi=min(1-gap/d,a/d)
        qi=np.linspace(lo,hi,700)
        qc=qi+gap/d
        p=a-qi*d
        assert np.allclose((1-qc)*p+qc*(p+d),b)
        assert min(p)>=-1e-10 and max(p+d)<=1+1e-10
        ax.plot(qi,qc,color='#81878D',lw=.55)
    ax.set_xlim(0,1)
    ax.set_ylim(0,1)
    ax.set_aspect('equal',adjustable='box')
    ax.set_xticks(np.arange(0,1.01,.2))
    ax.set_yticks(np.arange(0,1.01,.2))
    ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    style(ax)
    ax.set_xlabel('Percentage of intact men\nwith the unmeasured characteristic',labelpad=10)
    if not joined or j==0:
        ax.set_ylabel('Percentage of circumcised men\nwith the unmeasured characteristic',labelpad=10)
    if joined:
        title='ABC'[j]+'  '+names[j]
    else:
        subtitle=['Probability-space illustration','Gay versus heterosexual identity','Lifetime male–male sexual behavior among heterosexual-identifying men'][j]
        title='Confounding scenarios explaining the full adjusted gap\n'+subtitle
    ax.set_title(title,fontsize=12,pad=18)

def confounding(indices):
    n=len(indices)
    fig,axs=plt.subplots(1,n,figsize=(10.8 if n==1 else 19.5,7),squeeze=False)
    if n==1:
        fig.subplots_adjust(left=.105,right=.71,bottom=.15,top=.84)
        j=indices[0]
        first=f"{100*float(conf[j]['gap']):.2f}–5"
        title=['of reported lifetime male–male\nsexual behavior with the characteristic',
               'of identifying as gay rather than\nheterosexual with the characteristic',
               'of reported lifetime male–male\nsexual behavior with the characteristic'][j]
    else:
        fig.subplots_adjust(left=.073,right=.883,bottom=.15,top=.84,wspace=.15)
        first='Up to 5'
        title='of the outcome with\nthe characteristic'
    for ax,j in zip(axs[0],indices):draw_factor(ax,j,n>1)
    labels=[first,'5–10','10–20','20–40','40–80','80–100']
    handles=[Patch(facecolor=c,label=label) for c,label in zip(blue,labels)]
    handles.append(Patch(facecolor='#E9ECEF',label='Infeasible'))
    leg=fig.legend(handles=handles,loc='center',bbox_to_anchor=(.82 if n==1 else .941,.51),frameon=False,
        title=('Required increase in probability\n' if n==1 else 'Required increase\nin the probability\n')+title+'\n(percentage points)',
        title_fontsize=9.5,fontsize=10,labelspacing=1.4)
    leg.get_title().set_multialignment('center')
    return fig

def save(fig,basename,book):
    book.savefig(fig)
    for ext in ['pdf','svg','png']:
        fig.savefig(root/'figures'/f'{basename}.{ext}',dpi=300,facecolor='white')
    fig.savefig(root/'preview'/f'{basename}.png',dpi=86,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    with PdfPages(root/'Figures.pdf') as book:
        save(timing(range(3)),'Timing',book)
        save(confounding(range(3)),'Confounding',book)
    with PdfPages(root/'By_outcome.pdf') as book:
        for j,k in enumerate(('all_men','gay_identity','heterosexual_men')):
            save(timing([j]),'Timing_'+k,book)
            save(confounding([j]),'Confounding_'+k,book)
