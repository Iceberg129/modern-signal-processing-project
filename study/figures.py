"""Six study figures at a printed width of 146 mm. All data are computed by the accompanying experiments."""
import os
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from radar import FS,FU,AU,phasor,spectrum,pursuit
from stats import root,read,ci,prop
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import NullLocator
import argparse
data=root/"data"

dest=root/'figures';dest.mkdir(exist_ok=True)
# Use an installed CJK TrueType font for portable, searchable embedded PDF glyphs.
fontfile=Path(os.getenv('CJK_TTF',''))
if fontfile.is_file():
    fm.fontManager.addfont(str(fontfile))
    cjk=fm.FontProperties(fname=str(fontfile)).get_name()
else:
    choices=['Arial Unicode MS','Microsoft YaHei','SimHei','WenQuanYi Zen Hei','Noto Sans SC','Droid Sans Fallback','Noto Sans CJK SC','Noto Sans CJK JP']
    cjk=next((s for s in choices if s in {f.name for f in fm.fontManager.ttflist}),None)
    if not cjk: raise RuntimeError('Set CJK_TTF to a full Chinese .ttf font file')
sans='Liberation Sans' if 'Liberation Sans' in {f.name for f in fm.fontManager.ttflist} else 'Arial'
ink='#22292f'; blue='#0066A3'; orange='#C44D1D'; teal='#007E71'; slate='#606F83'; gray='#9CAAB8'
mpl.rcParams.update({'font.family':[sans,cjk],'font.size':8.2,'axes.labelsize':8.3,'legend.fontsize':7.4,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'lines.linewidth':1.25,
 'axes.labelcolor':ink,'text.color':ink,'axes.edgecolor':ink,'xtick.color':ink,'ytick.color':ink,
 'xtick.labelsize':7.6,'ytick.labelsize':7.6,'xtick.major.width':.65,'ytick.major.width':.65,
 'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.pad':2,'ytick.major.pad':2,
 'axes.labelpad':3,'legend.frameon':False,'legend.handlelength':1.55,'legend.handletextpad':.48,
 'legend.columnspacing':1.2,'legend.borderaxespad':0,'legend.borderpad':0,'legend.labelspacing':.4,
 'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.dpi':600,
 'figure.facecolor':'white','axes.facecolor':'white','lines.markersize':3.5,'axes.unicode_minus':True})
mm=1/25.4
def canvas(h):
    f=plt.figure(figsize=(146/25.4,h/25.4))
    return f
def panel(f,x,y,w,h,char,grid=True):
    H=f.get_figheight()/mm
    a=f.add_axes([x/146,y/H,w/146,h/H])
    if grid:
        a.set_axisbelow(True);a.grid(axis='y',lw=.42,color='#dfe6eb')
    f.text((x-14.2)/146,(y+h+2.2)/H,char,fontsize=10.5,weight='bold',va='bottom',ha='left')
    return a
def pair(top=15,h=44,grids=(True,True)):
    f=canvas(top+h+14)
    return f,panel(f,15,14,55,h,'a',grids[0]),panel(f,88,14,55,h,'b',grids[1])
def export(f,stem):
    f.canvas.draw()
    bounds=np.array([a.get_window_extent(f.canvas.get_renderer()).bounds for a in f.axes])
    assert np.allclose(bounds[-1,1:],bounds[-2,1:],atol=.25)
    assert abs(f.get_figwidth()/mm-146)<.01
    f.savefig(dest/(stem+'.svg'),dpi=600,facecolor='white')
    f.savefig(dest/(stem+'.png'),dpi=600,facecolor='white')
    f.savefig(dest/(stem+'.pdf'),dpi=600,facecolor='white')
    plt.close(f)
def legend(ax,n=2,y=1.075,**kw):
    ax.legend(loc='lower left',ncol=n,bbox_to_anchor=(0,y),**kw)
def pct(a):
    a.set(ylim=(-4,104),yticks=[0,25,50,75,100])
def power(x):
    n=x.shape[-1];w=np.hamming(n)
    v=abs(np.fft.fftshift(np.fft.fft(x*w,4096,axis=-1),axes=-1))**2/(FS*sum(w*w))
    return np.fft.fftshift(np.fft.fftfreq(4096,1/FS)),v
def decibel(p):
    assert (p>0).all()
    return 10*np.log10(p)
def interval(a,x,b,c,label,mark='o',line='-',off=0):
    y,lo,hi=prop(b,axis=1)
    a.errorbar(np.asarray(x)+off,y,yerr=np.maximum([y-lo,hi-y],0),label=label,color=c,ls=line,
         marker=mark,ms=3.5,capsize=1.8,lw=1.1,elinewidth=.72,mew=.7)
def ecdf(a,v,col,lab,style='-',lw=1.22):
    v=np.sort(v);y=100*np.arange(1,len(v)+1)/len(v)
    a.step(np.r_[min(.05,v[0]),v,500],np.r_[0,y,100],where='post',color=col,lw=lw,label=lab,ls=style)
def f1():
    # A common PSD scale for the before/after comparison, plus one prespecified waveform.
    s=r['signals'][5]
    f=canvas(119)
    a=panel(f,15,76,128,31,'a');b=panel(f,15,14,55,35,'b');c=panel(f,88,14,55,35,'c')
    for k,co,nm in [(0,slate,'对消前'),(1,blue,'四级 MWF 输出')]:
        u,p=power(s[:,k,:]);a.plot(u,decibel(p.mean(0)),color=co,lw=1.35,label=nm)
    a.set(xlim=(-145,240),xticks=[-100,-50,0,40,100,150,200],ylim=(-51,20),yticks=[-40,-20,0,20],
          xlabel='基带频率 (Hz)',ylabel='功率谱密度 (dB/Hz)')
    legend(a,y=1.09)
    a.annotate('近邻边带',xy=(185,-13),xytext=(153,6),fontsize=7.6,ha='center',
        arrowprops=dict(arrowstyle='-',lw=.65,color=slate))
    tt=np.arange(64)
    for ax,k,col,lab in [(b,0,slate,'对消前'),(c,1,blue,'对消后')]:
        ax.plot(tt,s[0,k,:64].real,color=col,lw=1.25,label=lab)
        ax.plot(tt,s[0,2,:64].real,color=orange,lw=.92,ls=(0,(3,1.4)),label='无噪目标')
        ax.set(xlim=(0,64),xticks=[0,16,32,48,64],xlabel='时间 (ms)',ylabel='同相分量 (a.u.)')
        legend(ax)
    b.set(ylim=(-15,23),yticks=[-10,0,10,20]);c.set(ylim=(-3,3),yticks=[-3,-1.5,0,1.5,3],yticklabels=['−3','−1.5','0','1.5','3'])
    export(f,'Fig1_cancellation')
def f2():
    u=read('training',data);f,a,b=pair(17,45)
    # Direct estimates with confidence intervals (same training prefixes).
    for i,(idx,label,col,mark,ls) in enumerate([(0,'32 点',slate,'s',':'),(1,'64 点',orange,'^','--'),
                             (2,'128 点',teal,'D','-.'),(5,'1 024 点',blue,'o','-')]):
        m,l,h=ci(u['sinr'][:,idx,:5]);x=np.arange(5)
        a.plot(x,m,ls=ls,color=col,marker=mark,label=label,ms=3.7,mew=.45,mec='white')
        a.fill_between(x,l,h,color=col,lw=0,alpha=.13)
    a.set(xlim=(-.25,4.3),xticks=np.arange(5),xticklabels=['1','2','3','4','全秩'],xlabel='MWF 级数与全秩对照',
          ylim=(-14,13),yticks=[-12,-6,0,6,12],ylabel='测试信干噪比 (dB)')
    legend(a)
    z=r['signals'][5]
    mat=phasor(FU,np.arange(128)/FS)
    coeff=lambda y:np.linalg.lstsq(mat,y.T,rcond=None)[0].T
    gain=coeff(z[:,1])/coeff(z[:,2]);idx=[3,0,1,2]
    b.axhline(1,color=slate,ls='--',lw=.78)
    q=abs(gain[:,idx]); m=abs(gain.mean(0)[idx])
    bot,top=np.quantile(q,[.1,.9],axis=0);x=np.arange(4)
    b.vlines(x,bot,top,color=blue,lw=1.1)
    for y in (bot,top):b.hlines(y,x-.09,x+.09,color=blue,lw=1.)
    b.scatter(x,m,color=blue,marker='o',s=17,zorder=4,label='相干增益')
    b.set(xlim=(-.53,3.53),xticks=x,xticklabels=['−100','40','180','191'],xlabel='真实频率 (Hz)',
          ylim=(.9,1.10),yticks=[.90,.95,1,1.05,1.10],ylabel='幅度增益')
    b.legend(handles=[Line2D([],[],marker='o',ls='none',color=blue,label='相干增益',ms=4),
              Line2D([],[],ls='--',lw=.78,color=slate,label='单位增益')],ncol=2,bbox_to_anchor=(0,1.075),loc='lower left')
    export(f,'Fig2_rank_gain')
def f3():
    f,a,b=pair(16,41,(True,False));x=r['signals'][5,0,1,:64]
    z=np.fft.fftshift(np.fft.fftfreq(4096,1/FS))
    for w,lab,c,style in [(np.ones(64),'矩形窗',slate,'--'),(np.hamming(64),'海明窗',teal,'-')]:
        p=abs(np.fft.fftshift(np.fft.fft(w*x,4096)))**2
        a.plot(z,decibel(p/p.max()),lw=1.28,ls=style,color=c,label=lab)
    for fq in [180,191]:a.axvline(fq,color='#8396a5',lw=.78,ls=':',zorder=0)
    a.set(xlim=(158,212),ylim=(-32,2),xticks=[160,170,180,191,200,210],yticks=[-30,-20,-10,0],
          xlabel='频率 (Hz)',ylabel='相对功率 (dB)')
    legend(a)
    v=np.sort(pursuit(x,4))[-2:];g=r['freq'][5,0,0,-1,1:3]
    for freq,y,co,marker in [(v,2,orange,'s'),(g,1,blue,'o'),(np.array([180.,191.]),0,slate,'D')]:
        b.hlines(y,174,202,colors='#e2e8ed',lw=.6)
        b.scatter(freq,[y]*2,c=co,s=19,marker=marker,zorder=4)
        for fq in freq:
            b.text(fq,y+.16,f'{fq:.2f}' if y else f'{fq:.0f}',fontsize=7.6,color=co,ha='center',va='bottom')
    b.set(xlim=(174,202),ylim=(-.45,2.66),xticks=[175,180,185,191,195,200],
          yticks=[0,1,2],yticklabels=['真值','拟合后','初值'],xlabel='频率 (Hz)')
    b.tick_params(axis='y',length=0)
    b.spines['left'].set_visible(False)
    b.text(.0,1.085,'同一帧的双频估计',transform=b.transAxes,fontsize=8.2)
    export(f,'Fig3_line_fit')
def f4():
    f,a,b=pair(18,45)
    for k,lab,col,m,ls in [(0,'矩形窗',slate,'s',':'),(1,'TLS-ESPRIT',orange,'^','--'),(2,'OMP + 拟合',blue,'o','-')]:
        e=[ctrl['errors'][:,:,0,0,1:3],r['errors'][:,:,0,2,1:3],r['errors'][:,:,0,5,1:3]][k].max(-1)
        interval(a,r['snr'],e<5.5,col,lab,m,ls)
        assert np.min(e[5])>0
        ecdf(b,e[5],col,lab,ls)
    a.set(xticks=np.arange(0,19,3),xlim=(-.7,18.7),xlabel='输入信噪比 (dB)',ylabel='双频分辨成功率 (%)')
    b.set_xscale('log');b.xaxis.set_minor_locator(NullLocator())
    b.axvline(5.5,color=ink,lw=.8,ls=(0,(3,2)))
    b.set(xticks=[.1,1,5.5,30,200],xticklabels=['0.1','1','5.5','30','200'],xlim=(.05,500),
          xlabel='双频最大绝对误差 (Hz)',ylabel='累积比例 (%)')
    for ax in (a,b):pct(ax);legend(ax)
    export(f,'Fig4_resolution')
def f5():
    f,a,b=pair(16,39,(False,True))
    e=r['errors'][:,:,:,5,1:3].max(-1)
    # Columns are paired SNR conditions, rows are paired prefixes of each record.
    values=100*(e<2).mean(1).T
    cm=LinearSegmentedColormap.from_list('sea',['#f4f8fa','#9cd4d6','#218593','#004469'])
    a.imshow(values,cmap=cm,vmin=0,vmax=100,interpolation='none',aspect='auto')
    for i,row in enumerate(values):
        for j,val in enumerate(row):
            a.text(j,i,f'{val:g}',color='white' if val>=60 else ink,ha='center',va='center',fontsize=7.15)
    a.set(xticks=np.arange(7),xticklabels=r['snr'],yticks=np.arange(3),yticklabels=[64,96,128],xlabel='输入信噪比 (dB)',ylabel='观测长度 (点)')
    a.text(0,1.09,'两条频率误差均小于 2 Hz 的比例 (%)',transform=a.transAxes,fontsize=7.55)
    a.tick_params(length=0,pad=4)
    for spine in a.spines.values():spine.set_visible(False)
    g=read('varied',data);gap=g['params'][:,2];bins=np.arange(8,18,2)
    for k,lab,col,m,off in [(1,'TLS-ESPRIT',orange,'^',-.17),(4,'OMP + 拟合',blue,'o',.17)]:
        v=g['errors'][:,k,1:3].max(-1)<gap/2
        y,l,h=np.array([prop(v[(gap>=i)&(gap<i+2)]) for i in bins]).T
        b.errorbar(bins+1+off,y,yerr=np.maximum([y-l,h-y],0),fmt=m,color=col,ms=4,capsize=2,elinewidth=.85,mew=.8,label=lab)
    b.set(xlim=(8,18),xticks=np.arange(8,19,2),ylim=(-4,105),yticks=[0,25,50,75,100],
          xlabel='真实频率间隔 (Hz)',ylabel='双频分辨成功率 (%)')
    b.xaxis.grid(True,lw=.48,color='#e2e8ed')
    legend(b)
    export(f,'Fig5_bandwidth')
def f6():
    f,a,b=pair(18,45)
    c=read('classification',data);z=c['scores'];cut=c['cut']
    for y,col,lab,sty in [(0,teal,'飞鸟','--'),(1,blue,'无人机','-')]:
        v=z[2,y,:,1,3]
        # Empirical distribution for the complete held-out set.
        v=np.sort(v);a.step(np.r_[-.03,v,1.71],np.r_[0,np.arange(1,len(v)+1)/len(v)*100,100],
                 color=col,label=lab,ls=sty,where='post',lw=1.3)
    a.axvline(cut[1,3],color=ink,ls=':',lw=.95)
    a.set_xscale('asinh',linear_width=.08)
    a.xaxis.set_minor_locator(NullLocator())
    a.set(xlim=(-.03,1.71),ylim=(-4,105),xticks=[0,.05,.1,.2,.4,.8,1.6],xticklabels=['0','0.05','0.1','0.2','0.4','0.8','1.6'],yticks=[0,25,50,75,100],xlabel='远端频带能量比',ylabel='累积比例 (%)')
    a.annotate('判别阈值',xy=(cut[1,3],57),xytext=(.21,77),fontsize=7.5,arrowprops=dict(arrowstyle='-',lw=.7,color=slate))
    legend(a)
    # Nominal conditions and held-out 0 dB stress test. All 1,000 labels are counted.
    for k,lab,col,m,off in [(1,'对消前 · 频带',slate,'D',-.16),(2,'对消后 · 单峰',orange,'s',0),(3,'对消后 · 频带',blue,'o',.16)]:
        p=z[:,:,:,1,k]>cut[1,k]
        acc=100*(p==np.arange(2)[None,:,None]).mean((1,2))
        b.plot(np.arange(3)+off,acc,m,color=col,ms=4.1,label=lab)
    b.set(xticks=np.arange(3),xticklabels=[0,6,15],xlim=(-.52,2.52),ylim=(45,104),yticks=[50,60,70,80,90,100],
          xlabel='输入信噪比 (dB)',ylabel='分类正确率 (%)')
    legend(b,2,columnspacing=.64,handlelength=.82)
    export(f,'Fig6_classification')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--data',type=Path,default=data);p.add_argument('--out',type=Path,default=dest)
    args=p.parse_args();data=args.data;dest=args.out;dest.mkdir(exist_ok=True,parents=True)
    r=read('resolution',data);ctrl=read('control',data)
    for plot in (f1,f2,f3,f4,f5,f6):plot()
