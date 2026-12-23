"""Six quantitative figures. Final type size refers to the 146 mm print width.
F1 DDC and PSD. F2 adaptation and signal fidelity. F3 hold-out baselines.
F4 white-noise resolution. F5 classification vs reconstruction. F6 stress test.
"""
import os
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.io import loadmat
from summarize import root, old, data, ci, wilson

dest=root/'figures';dest.mkdir(exist_ok=True)
# Use an installed CJK TrueType font for portable, searchable embedded PDF glyphs.
fontfile=Path(os.getenv("CJK_TTF",""))
if fontfile.is_file():
    fm.fontManager.addfont(str(fontfile))
    cjk=fm.FontProperties(fname=str(fontfile)).get_name()
else:
    choices=['Arial Unicode MS','Microsoft YaHei','SimHei','WenQuanYi Zen Hei','Noto Sans SC','Droid Sans Fallback','Noto Sans CJK SC','Noto Sans CJK JP']
    cjk=next((s for s in choices if s in {f.name for f in fm.fontManager.ttflist}),None)
    if not cjk: raise RuntimeError('Set CJK_TTF to a full Chinese .ttf font file')
sans='Liberation Sans' if 'Liberation Sans' in {f.name for f in fm.fontManager.ttflist} else 'Arial'
ink='#22292f'; blue='#006AA6'; orange='#C85219'; teal='#008577'; slate='#667581'; gray='#a0acb5'
mpl.rcParams.update({'font.family':[sans,cjk],'font.size':8.0,'axes.labelsize':8.3,'legend.fontsize':7.4,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'lines.linewidth':1.25,
 'axes.labelcolor':ink,'text.color':ink,'axes.edgecolor':ink,'xtick.color':ink,'ytick.color':ink,
 'xtick.labelsize':7.6,'ytick.labelsize':7.6,'xtick.major.width':.65,'ytick.major.width':.65,
 'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.pad':2,'ytick.major.pad':2,
 'axes.labelpad':3,'legend.frameon':False,'legend.handlelength':1.55,'legend.handletextpad':.48,
 'legend.columnspacing':1.2,'legend.borderaxespad':0,'legend.borderpad':0,'legend.labelspacing':.4,
 'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.dpi':600,
 'figure.facecolor':'white','axes.facecolor':'white','lines.markersize':3.5,'axes.unicode_minus':True})
mm=1/25.4
def panels(height=70,rows=1,top=13,bottom=14,mid=26):
    w=146; f=plt.figure(figsize=(w*mm,height*mm))
    hh=(height-top-bottom-mid*(rows-1))/rows
    axes=[]
    for row in range(rows):
        for col in range(2):
            x=15+col*73; y=height-top-hh-row*(hh+mid)
            a=f.add_axes([x/w,y/height,55/w,hh/height])
            a.set_axisbelow(True);a.grid(axis='y',lw=.42,color='#e1e6e9')
            f.text((x-14.5)/w,(y+hh+2.0)/height,chr(97+len(axes)),fontsize=10.6,weight='bold',va='bottom')
            axes.append(a)
    return f,axes
def export(f,stem):
    f.canvas.draw(); boxes=[a.get_window_extent(f.canvas.get_renderer()).bounds for a in f.axes]
    for i in range(0,len(boxes),2):
        assert np.allclose(boxes[i][1:],boxes[i+1][1:],atol=.25)
        if i: assert np.allclose(np.array(boxes[i:i+2])[:,[0,2]],np.array(boxes[0:2])[:,[0,2]],atol=.25)
    f.savefig(dest/f'{stem}.pdf',dpi=600,facecolor='white')
    f.savefig(dest/f'{stem}.svg',dpi=600,facecolor='white')
    f.savefig(dest/f'{stem}.png',dpi=600,facecolor='white')
    plt.close(f)
def leg(a,n=2,y=1.07):
    a.legend(ncol=n,loc='lower left',bbox_to_anchor=(0,y))
def series(a,x,y,name,color,m='o',style='-',band=False):
    a.plot(x,y,marker=m,ls=style,color=color,label=name,mec='white',mew=.45,clip_on=False)
    if band:
        lo,hi=wilson(np.rint(y*3),300)
        a.fill_between(x,lo,hi,color=color,alpha=.15,lw=0)
def rates(a,x,values,off,name,color,marker='o',horizontal=False):
    k=np.array(values,dtype=int); y=100*k/300;lo,hi=wilson(k,300)
    err=np.maximum([y-lo,hi-y],0)
    kw=dict(fmt=marker,color=color,ms=4.0,capsize=1.9,elinewidth=.85,mew=.8,label=name)
    if horizontal:a.errorbar(y,x+off,xerr=err,**kw)
    else:a.errorbar(x+off,y,yerr=err,**kw)
def psd(x,fs=1000,nfft=4096):
    win=np.hamming(len(x))
    power=abs(np.fft.fftshift(np.fft.fft(x*win,nfft)))**2/(fs*sum(win**2))
    assert (power>0).all()
    return np.fft.fftshift(np.fft.fftfreq(nfft,1/fs)),10*np.log10(power)
def p1():
    a,b=old(1),old(2)['e2e']
    f,(l,r)=panels()
    for y,lab,c in [(a['u_bb_main'],'对消前',gray),(b['e_mwf_full'],'四级 MWF',blue)]:
        x,v=psd(y[-512:]);l.plot(x,v,color=c,lw=.63,label=lab)
    l.set(xlim=(-160,250),xticks=[-100,0,100,200],ylim=(-78,26),yticks=[-60,-40,-20,0,20],
          xlabel='基带频率 (Hz)',ylabel='功率谱密度 (dB/Hz)')
    for y,lab,c,ls in [(a['u_sig_ideal'],'同步',blue,'-'),(a['u_sig_cfo'],'本振偏高 12 Hz',orange,'--')]:
        x,v=psd(y);r.plot(x,v,color=c,ls=ls,lw=1.05,label=lab)
    r.set(xlim=(19,49),ylim=(-102,4),xticks=[20,28,34,40,48],yticks=[-100,-80,-60,-40,-20,0],
          xlabel='基带频率 (Hz)',ylabel='功率谱密度 (dB/Hz)')
    for ax in (l,r):leg(ax)
    export(f,'Fig1_receiver')
def p2():
    d=old(2); b=d['learn'];g=d['amp_preserve']
    f,(l,r)=panels(73,top=17)
    for nm,lab,c,ls in [('lms','LMS',slate,'--'),('vss','变步长 LMS',orange,':'),('nlms','NLMS',blue,'-')]:
        # Nonoverlapping bins of eight, average on linear scale.
        y=10**(b['mse_'+nm+'_db']/10);v=10*np.log10(y.reshape(-1,8).mean(1))
        l.plot(np.arange(4.5,256,8),v[:32],color=c,ls=ls,label=lab)
    l.set(xlim=(0,256),ylim=(2,27),xticks=[0,64,128,192,256],yticks=[5,10,15,20,25],
          xlabel='迭代次数',ylabel='平均输出功率 (dB)')
    r.axhline(1,lw=.78,color=gray,ls='--')
    for i,(key,lab,co,m) in enumerate([('gain_mwf','四级 MWF',blue,'o'),('gain_nlms','在线 NLMS',orange,'s'),('gain_nlms_frozen','冻结 NLMS',teal,'^'),('gain_lp3_emp','三阶预测',slate,'D')]):
        r.plot(np.arange(4)+.16*(i-1.5),g[key][[3,0,1,2]],ls='none',marker=m,color=co,label=lab,ms=4)
    r.set(xlim=(-.55,3.55),ylim=(0,1.23),xticks=range(4),xticklabels=['−100','40','180','191'],
          yticks=[0,.25,.5,.75,1],xlabel='目标频率 (Hz)',ylabel='相干幅度增益')
    leg(l);leg(r);export(f,'Fig2_fidelity')
def p3():
    d=loadmat(data/'holdout.mat',simplify_cells=True); v=d['score']; x=d['ns'].astype(float)
    assert (x>0).all()
    f,(l,r)=panels(75,top=17)
    for i,(label,c,m,st) in enumerate([('最小范数',slate,'D',':'),('对角加载',orange,'s','--'),('三级 MWF',teal,'^','-.'),('四级 MWF',blue,'o','-')]):
        mval,h=ci(v[:,:,i])
        series(l,x,mval,label,c,m,st);l.fill_between(x,mval-h,mval+h,alpha=.13,lw=0,color=c)
    r.axhline(0,color=slate,ls='--',lw=.7)
    for i,(w,lab,c,m) in enumerate([(v[:,:,2]-v[:,:,0],'三级 MWF − 最小范数',teal,'^'),(v[:,:,3]-v[:,:,1],'四级 MWF − 对角加载',blue,'o')]):
        y,h=ci(w)
        r.errorbar(x*2**(.13*(i-.5)),y,yerr=h,fmt=m,color=c,ms=3.8,capsize=1.8,elinewidth=.9,mew=.75,label=lab)
    for a in (l,r):
        a.set_xscale('log',base=2)
        a.set(xlim=(16,1320),xticks=x,xticklabels=[str(int(i)) for i in d['ns']],xlabel='训练长度 (点)')
        a.tick_params(axis='x',labelsize=7)
    l.set(ylim=(-17,13),yticks=[-15,-10,-5,0,5,10],ylabel='测试集信干噪比 (dB)')
    r.set(ylim=(-3.1,5.1),yticks=[-3,-1,1,3,5],ylabel='配对差值 (dB)')
    leg(l);leg(r,1);export(f,'Fig3_training')
def p4():
    d=old(4); h=old(3); s=d['snr_sweep'];sp=h['spec_filt']; x=d['snr_list'].astype(float)
    f,(a,b,c,e)=panels(133,rows=2,top=17,mid=31)
    for freq in (180,191):a.axvline(freq,color=gray,lw=.8,ls=':')
    for key,lab,col,sty in [('S_welch_db','Welch',slate,'--'),('P_mvdr_db','MVDR',orange,'-.'),('P_music_db','MUSIC',blue,'-')]:
        a.plot(h['f_hz'],sp[key],color=col,ls=sty,label=lab)
    a.set(xlim=(161,210),xticks=[165,180,191,205],ylim=(-38,2),yticks=[-30,-20,-10,0],
          xlabel='基带频率 (Hz)',ylabel='相对谱值 (dB)')
    for name,lab,col,m,ls in [('music','MUSIC',slate,'s',':'),('esprit','TLS-ESPRIT',orange,'^','--'),('rootmusic','Root-MUSIC',blue,'o','-')]:
        series(b,x,s[name]['p_res'],lab,col,m,ls,True)
        series(c,x,s[name]['rmse_pair_all'],lab,col,m,ls)
    c.plot(x,s['crlb_pair_rmse'],color=ink,lw=.9,ls='--',label='CRLB 平方根')
    assert all(np.all(line.get_ydata()>0) for line in c.lines)
    c.set_yscale('log');c.set(ylim=(.18,270),yticks=[1,10,100],yticklabels=['1','10','100'],ylabel='双频均方根误差 (Hz)')
    for name,lab,col,m,ls in [('aic','AIC',orange,'s','--'),('mdl','MDL',blue,'o','-')]:
        series(e,x,s[name+'_acc'],lab,col,m,ls,True)
    for ax in (e,b):ax.set(ylim=(-4,105),yticks=[0,25,50,75,100])
    for ax in (b,c,e):ax.set(xlim=(-6,26),xticks=[-5,1,7,13,19,25],xlabel='输入信噪比 (dB)')
    b.set_ylabel('双频分辨成功率 (%)');e.set_ylabel('定阶正确率 (%)')
    for ax in (a,b,c,e):leg(ax)
    export(f,'Fig4_resolution')
def p5():
    q=loadmat(data/'chain.mat',simplify_cells=True)['Q']
    f,(a,b)=panels(76,top=15,bottom=16)
    x=np.arange(3)
    for i,(lab,col,m) in enumerate([('无人机',blue,'o'),('飞鸟',orange,'s')]):
        z=q[:,i,0]; rates(a,x,[sum(z[:,6]==(i==0)),sum(z[:,9]),sum(z[:,10])],(i-.5)*.19,lab,col,m)
    a.set(xlim=(-.48,2.48),xticks=x,xticklabels=['分类正确','定阶正确','全谱恢复'],ylabel='成功率 (%)')
    for i,(lab,col,m) in enumerate([('64 点',slate,'D'),('128 点',blue,'o')]):
        z=q[:,0,i]; rates(b,x,[sum(z[:,11]),sum(z[:,9]),sum(z[:,10])],(i-.5)*.19,lab,col,m)
    b.set(xlim=(-.48,2.48),xticks=x,xticklabels=['已知阶数\n双频分辨','定阶正确','全谱恢复'],ylabel='无人机成功率 (%)')
    for ax in (a,b):
        ax.set(ylim=(-4,105),yticks=[0,25,50,75,100]);leg(ax)
    export(f,'Fig5_recovery')
def p6():
    q=loadmat(data/'chain.mat',simplify_cells=True)['Q'][:,:,0,:]
    f,(l,r)=panels(75,top=14,bottom=14)
    for i,col,label in [(1,teal,'飞鸟'),(4,orange,'弱边带无人机'),(0,blue,'无人机')]:
        # Post-step ECDF includes every trial. Do not smooth across the threshold.
        v=np.sort(q[:,i,7]); assert v.min()>-28; l.step(np.r_[-28,v,0],np.r_[0,np.arange(1,301)/3,100],where='post',color=col,label=label,lw=1.25)
    l.axvline(-9,color=ink,lw=.88,ls='--')
    l.set(xlim=(-28,0),xticks=[-24,-18,-12,-9,-6,0],ylim=(-3,104),yticks=[0,25,50,75,100],
          xlabel='远端峰功率比 (dB)',ylabel='累积比例 (%)')
    x=np.arange(4);groups=[0,4,5,6]
    for i,(idx,lab,col,m) in enumerate([(6,'双阈值',slate,'s'),(8,'远端峰',blue,'o')]):
        rates(r,x,[sum(q[:,g,idx]==(g!=6)) for g in groups],(i-.5)*.21,lab,col,m)
    r.set(xlim=(-.5,3.5),xticks=x,xticklabels=['标称\n无人机','弱边带\n无人机','参数变化\n无人机','参数变化\n飞鸟'],
          ylim=(-3,104),yticks=[0,25,50,75,100],ylabel='分类正确率 (%)')
    l.legend(loc='lower left',ncol=3,bbox_to_anchor=(-.03,1.07),columnspacing=.8,handlelength=1.15);leg(r);export(f,'Fig6_stress')
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=data)
    parser.add_argument('--out',type=Path,default=dest)
    args=parser.parse_args()
    data=args.data.resolve();dest=args.out.resolve()
    dest.mkdir(exist_ok=True,parents=True)
    for draw in (p1,p2,p3,p4,p5,p6):draw()
