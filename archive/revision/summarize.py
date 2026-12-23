"""Source data, independent checks of the decisions, and uncertainty estimates."""
from pathlib import Path
import csv
import numpy as np
from scipy.io import loadmat
from scipy.stats import norm, t
root=Path(__file__).resolve().parent
data=root/'data'
def old(i,base=root.parent/'matlab_sim/results'):
    return loadmat(next(base.glob(f'exp{i}_*.mat')),simplify_cells=True)['res']

def wilson(k,n):
    z=norm.ppf(.975); p=np.asarray(k)/n; den=1+z*z/n
    mid=(p+z*z/(2*n))/den; r=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return 100*mid-100*r,100*mid+100*r

def ci(x):
    h=t.ppf(.975,len(x)-1)*x.std(0,ddof=1)/np.sqrt(len(x))
    return x.mean(0),h

def csvout(filename,head,rows):
    with (data/filename).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f); w.writerow(head); w.writerows(rows)

def check():
    a,b,c,d,e=[old(i) for i in range(1,6)]
    assert abs(a['metrics']['meas_freq_shift_hz']+12)<.001
    for x,n in [(a['u_bb_main'],'raw'),(b['e2e']['e_mwf_full'],'mwf')]:
        s=a['s_bb_true'][-512:]
        assert abs(20*np.log10(np.linalg.norm(s)/np.linalg.norm(x[-512:]-s))-b['e2e']['sinr_'+n+'_db'])<1e-8
    assert c['frame_idx'].tolist()==[641,704] and c['M_sub_space']==24
    assert d['N_trials']==300 and d['M_eff_N_list'].tolist()==[10,16,16,16,16]
    for s in ['15','6']:
        assert e['overall_acc_'+s]==np.mean([e[k+'_snr'+s]['cls_acc_pct'] for k in ('bird','uav')])
    hold=loadmat(data/'holdout.mat',simplify_cells=True)
    v=hold['score']
    assert v.shape==(300,8,4) and np.isfinite(v).all()
    H=[]
    for j,n in enumerate(hold['ns']):
        for name,arr in zip(['min_norm','loaded','D3','D4','D3_minus_min','D4_minus_loaded','loaded_minus_min'],[*v[:,j].T,v[:,j,2]-v[:,j,0],v[:,j,3]-v[:,j,1],v[:,j,1]-v[:,j,0]]):
            m,r=ci(arr); H.append([n,name,len(arr),m,m-r,m+r])
    csvout('training.csv',['training_points','method','trials','mean_dB','lo95','hi95'],H)
    z=loadmat(data/'chain.mat',simplify_cells=True)
    cols=list(z['cols']); Q=z['Q']; f=z['params']
    assert Q.shape==(300,7,2,len(cols))
    assert np.array_equal(Q[:,:,:,6],(Q[:,:,:,4]>80)&(Q[:,:,:,5]>-3))
    assert np.array_equal(Q[:,:,:,8],Q[:,:,:,7]>-9)
    group=['uav','bird','uav_6','bird_6','uav_half','uav_var','bird_var']
    counts=[]; trials=[]
    for g,name in enumerate(group):
        K=4 if name.startswith('uav') else 3
        delta=np.minimum(5.5,np.min(np.diff(np.sort(f[:,g,:K],axis=1)),axis=1)/2)
        for j,n in enumerate(z['Ns'].astype(int)):
            q=Q[:,g,j]; a=q[:,17:17+K]; k=q[:,2]
            assert np.all((k==K)==q[:,9])
            assert np.all(((k==K)&(a.max(1)<delta))==q[:,10])
            np.testing.assert_allclose(np.sqrt(np.mean(a**2,1)),q[:,14])
            np.testing.assert_allclose(100*np.mean(abs(q[:,21:21+K]/f[:,g,4:4+K]-1),axis=1),q[:,13])
            x=z['examples'][:n,g,1]; spec=abs(np.fft.fft(x*np.hamming(n),4096))**2
            dist=abs((np.arange(4096)-spec.argmax()+2048)%4096-2048)*1000/4096
            np.testing.assert_allclose(q[0,7],10*np.log10(spec[dist>80].max()/spec.max()))
            for i,row in enumerate(q):
                trials.append([name,n,i+1,*f[i,g],*row])
            for metric,vv in {'dual_correct':q[:,6]==(K==4),'remote_correct':q[:,8]==(K==4),
              'MDL':k==K,'MDL_under':k<K,'MDL_over':k>K,'AIC':q[:,3]==K,'raw_MDL':q[:,1]==K,
              'full':q[:,10],'k_le_one':k<=1,'full_given_K':a.max(1)<delta,
              **({'pair_given_K':q[:,11]} if K==4 else {})}.items():
                cnt=int(vv.sum())
                counts.append([name,n,metric,cnt,len(q),100*cnt/len(q),*wilson(cnt,len(q))])
            print(name,n,'dual,remote,k,all,pair=',q[:,[6,8,9,10,11]].sum(0),'ape=',q[:,12:14].mean(0).round(2),'SINR=',q[:,0].mean().round(2),'full_given_K=',sum(a.max(1)<delta))
    csvout('rates.csv',['scenario','N','outcome','count','trials','pct','lo95','hi95'],counts)
    csvout('trial_data.csv',['scenario','N','trial','f1','f2','f3','f4','A1','A2','A3','A4']+cols,trials)
    print('Frame and training checks passed.')
def compare_legacy():
    def get(base):
        a,b,c,d,e=[old(i,base) for i in range(1,6)]
        small=b['small_sample'];sw=d['snr_sweep']['rootmusic']
        return dict(ddc_pct=100*a['metrics']['ddc_rel_err'],
          shift_Hz=a['metrics']['meas_freq_shift_hz'],MWF_dB=b['learn']['ss_sinr_db']['mwf'],
          raw_Wiener_20_dB=small['sinr_wiener_db'][0],raw_Wiener_28_dB=small['sinr_wiener_db'][1],
          tiny_load_20_dB=small['sinr_wiener_reg_db'][0], tiny_load_28_dB=small['sinr_wiener_reg_db'][1],
          example_MDL=c['spec_filt']['K_mdl'],
          APES_max_abs_bias_pct=max(abs(c['amp_mc100']['apes_rel_err_pct'])),
          APES_resolved_count=c['amp_mc100']['estfreq_n_resolved'],
          RootMUSIC_resolved16_pct=sw['p_res'][7],RootMUSIC_RMSE16_Hz=sw['rmse_pair_all'][7],
          classified15_pct=e['overall_acc_15'],classified6_pct=e['overall_acc_6'],
          **{g+'_MDL_correct_pct':e[g]['K_mdl_acc_pct'] for g in ['uav_snr15','bird_snr15','uav_snr6','bird_snr6']})
    u=get(root.parent/'matlab_sim/results')
    v=get(data/'legacy_check' if (data/'legacy_check').exists() else root/'data/legacy_check')
    csvout('archive_comparison.csv',['metric','original_mat','legacy_rerun_octave'],
           [[k,u[k],v[k]] for k in u])

def paired(q):
    rows=[]
    for a,b,label in [(q[:,0,1,k],q[:,0,0,k],name+'_128_minus_64') for k,name in
                      [(11,'known_pair'),(9,'order'),(10,'full')]]+[
                       (q[:,g,0,8],q[:,g,0,6],name+'_remote_minus_dual') for g,name in
                       [(4,'weak_UAV'),(5,'variable_UAV'),(2,'lowSNR_UAV')]]:
        d=a-b; m,r=ci(d*100)
        rows.append([label,len(d),sum(d>0),sum(d<0),m,m-r,m+r])
    csvout('paired.csv',['contrast','pairs','gained','lost','difference_pp','lo95_pp','hi95_pp'],rows)

def check_tail():
    import itertools
    z=loadmat(data/'tail.mat',simplify_cells=True)
    f=z['freqs']; ft=z['ft']
    assert len(f)==6000 and z['snr']==16 and z['n']==64 and z['m']==16
    err=z['err']
    best=np.full(len(f),np.inf)
    for perm in itertools.permutations(range(4)):
        best=np.minimum(best, np.sum(((f[:,perm]-ft+500)%1000-500)**2,axis=1))
    np.testing.assert_allclose(best,(err**2).sum(1),atol=1e-8)
    pair=err[:,1:3]; mse=(pair**2).mean(axis=1); ok=(pair<5.5).all(axis=1)
    batches=np.sqrt(mse.reshape(20,300).mean(1))
    csvout('tail_batches.csv',['batch','resolved','trials','rmse_Hz'],
           [[i+1,sum(ok[i*300:(i+1)*300]),300,r] for i,r in enumerate(batches)])
    csvout('tail_trials.csv',['trial','batch','abs_error_40','abs_error_180','abs_error_191',
           'abs_error_minus100','pair_resolved','pair_mse_Hz2'],[
           [i+1,i//300+1,*e,int(ok[i]),mse[i]] for i,e in enumerate(err)])
    print('16 dB:',sum(ok),'/',len(f),'all RMSE',np.sqrt(mse.mean()),'success RMSE',np.sqrt(mse[ok].mean()),
          'worst 1% share',100*np.sort(mse)[-60:].sum()/mse.sum(),'batch range',batches.min(),batches.max())
    return ok,mse

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=data,help='directory with the three new MAT files')
    data=parser.parse_args().data.resolve()
    check()
    paired(loadmat(data/'chain.mat')['Q'])
    compare_legacy()
    check_tail()
    print('All consistency checks passed.')
