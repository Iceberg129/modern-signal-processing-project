function run_revised(T,out)
% Independent training, paired observation lengths and source-count diagnostics.
% From revision/ run run_revised. Use a different output path for a smoke test.
root=fileparts(mfilename('fullpath')); base=fullfile(root,'..','matlab_sim');
addpath(base,fullfile(base,'src'));
if nargin<1, T=300; end
if nargin<2, out=fullfile(root,'rerun'); end
if ~exist(out,'dir'), mkdir(out); end
cfg=config_params(); rng(cfg.seed+101,'twister');
% Experiment A. Fixed complexity, no tuning on the test record.
ns=[20 28 40 64 128 256 512 1024]; m=16; score=zeros(T,numel(ns),4);
for i=1:T
    train=gen_echo_signal(cfg,max(ns),'uav',25,15);
    test=gen_echo_signal(cfg,2000,'uav',25,15);
    B=snaps(test.c_ref,m); s=test.s_bb(m:end); d=test.d_main(m:end);
    for j=1:numel(ns)
        k=ns(j); u=train.c_ref(1:k); z=train.d_main(1:k);
        A=snaps(u,m); q=z(m:end); R=A*A'/size(A,2);
        % Direct rectangular SVD of the design avoids squaring its condition number.
        w0=pinv(A')*q';
        reg=1e-3*real(trace(R))/m;
        wr=(R+reg*eye(m))\(A*q'/size(A,2));
        a=filter_mwf('data',u,z,m,3); b=filter_mwf('data',u,z,m,4);
        W=[w0 wr a.w_equiv b.w_equiv];
        score(i,j,:)=10*log10(sum(abs(s).^2)./sum(abs((d-s)-W'*B).^2,2));
        if i==1
           assert(norm(b.e0(m:end)-(q-b.w_equiv'*A))<1e-7);
           assert(rank(A)==min(size(A)));
        end
    end
end
assert(all(isfinite(score(:))));
save(fullfile(out,'holdout.mat'),'score','ns','T','-v7');
disp('A: minimum norm, ridge, MWF3, MWF4'); disp(squeeze(mean(score,1)));
% Experiment B. Same observation for model order, frequency, amplitude and label.
[~,~,~,h]=digital_ddc(zeros(1,256),4000,1000,4,64,.20,0,0);
m=24; r=zeros(1,m);
for j=0:16, r(j+1)=h(1:end-4*j)*h(1+4*j:end)'; end
[V,E]=eig(toeplitz(r/r(1))); W=V*diag(max(diag(E),1e-4).^(-.5))*V';
SNR=[15 15 6 6 15 15 15]; names={'uav','bird','uav','bird','uav','uav','bird'}; Ns=[64 128];
% Same innovations, phases and nominal SNR for the paired rotor attenuation test.
seeds=cfg.seed+[111 112 113 114 111 121 122];
cols={'sinr','k_raw','k_mdl','k_aic','span','ratio','class_uav','peak_db','peak_uav',...
    'order_ok','all_ok','pair_known','ape_true','ape_est','rmse_known','pair_blind','input',...
    'err1','err2','err3','err4','a1','a2','a3','a4'};
Q=nan(T,7,2,numel(cols)); examples=complex(zeros(128,7,3));
params=nan(T,7,8);
for g=1:7
    c=cfg; if g==5, c.uav.amps(2:4)=c.uav.amps(2:4)*.5; end
    rng(seeds(g),'twister'); name=names{g};
    ft=c.(name).freqs_hz; at=c.(name).amps; K=numel(ft); pm=perms(1:K);
    for i=1:T
        % Additional parameter variation. Hold geometry fixed between train and test,
        % resample phases, clutter and noise independently.
        if g==6
            f0=20+40*rand; gap=60+100*rand; a=.4+.6*rand;
            c.uav.freqs_hz=f0+[0 gap gap+11 -gap];
            c.uav.amps=cfg.uav.amps.*[1 a a a];
        elseif g==7
            f0=20+40*rand; gap=5+10*rand; a=.7+.6*rand;
            c.bird.freqs_hz=f0+[0 gap -gap];
            c.bird.amps=cfg.bird.amps.*[1 a a];
        end
        ft=c.(name).freqs_hz; at=c.(name).amps;
        params(i,g,1:K)=ft; params(i,g,4+(1:K))=at;
        [u,d]=receive(c,name,SNR(g),1024,h);
        fit=filter_mwf('data',u,d,8,4);
        [u,d,s]=receive(c,name,SNR(g),135,h); % 7 samples of filter history
        x=d(8:end)-fit.w_equiv'*snaps(u,8); s=s(8:end); d=d(8:end);
        if i==1, examples(:,g,:)=[d(:) x(:) s(:)]; end
        for j=1:2
            n=Ns(j); y=x(1:n); truth=s(1:n);
            sn=20*log10(norm(truth)/norm(y-truth));
            raw=20*log10(norm(truth)/norm(d(1:n)-truth));
            % The decision path sees only the measured frame and receiver settings.
            X=snaps(y,m); L=size(X,2); R=X*X'/L;
            J=fliplr(eye(m)); R=.5*(R+J*conj(R)*J); R=.5*(R+R');
            plain=est_source_num(R,L); infoc=est_source_num(W*R*W',L);
            kh=infoc.K_mdl;
            if kh>0
                blind=freq_subspace(y,m,kh,c.fs,256,true);
                f=blind.f_rootmusic_hz;
            else
                f=[];
            end
            [span,ratio,pred,peak_db]=classify_frame(y,f,c.fs);
            % This separate diagnostic is allowed to use K after classification.
            % When kh==K the same deterministic estimator gives identical frequencies.
            oracle=freq_subspace(y,m,K,c.fs,256,true);
            if kh==K, assert(max(abs(f-oracle.f_rootmusic_hz))<1e-7); end
            [err,fest]=match_lines(oracle.f_rootmusic_hz,ft,pm,c.fs);
            A=apes(y,[ft fest],c.fs);
            rel=abs(A(K+1:end)./at-1);
            pair=NaN; pairBlind=NaN;
            if K==4
                pair=all(err(2:3)<5.5); pairBlind=(kh==K && pair);
            end
            stats=[sn plain.K_mdl kh infoc.K_aic span ratio pred peak_db peak_db>-9 ...
                   kh==K (kh==K && all(err<min(5.5,min(diff(sort(ft)))/2))) pair 100*mean(abs(A(1:K)./at-1)) ...
                   100*mean(rel) sqrt(mean(err.^2)) pairBlind raw];
            Q(i,g,j,1:17)=stats;
            Q(i,g,j,17+(1:K))=err; Q(i,g,j,21+(1:K))=A(K+1:end);
        end
    end
    fprintf('B: group %d complete\n',g); disp(squeeze(mean(Q(:,g,:,1:17),1)));
end
save(fullfile(out,'chain.mat'),'Q','cols','names','SNR','Ns','seeds','examples','params','T','-v7');
end

function A=snaps(x,m)
A=x((m:-1:1)'+(0:numel(x)-m));
end

function [u,d,s]=receive(c,name,snr,n,h)
% Real IF, independent main thermal noise; interpolated reference includes noise.
N=n+64; a=gen_echo_signal(c,N,name,25,snr); t=0:4*N-1;
b=a.amps*exp(1i*(2*pi*a.freqs_hz(:)*t/4000+a.phases(:)));
z=-32:32; hi=.22*ones(size(z)); id=z~=0;
hi(id)=sin(.22*pi*z(id))./(pi*z(id)); hi=hi.*(.54+.46*cos(pi*z/32)); hi=4*hi/sum(hi);
C=zeros(2,4*N); C(:,1:4:end)=[a.c_ref;a.c_main];
C=conv2(C,hi,'same'); C(2,:)=C(2,:)+b;
IF=real(C.*exp(1i*pi*t/2)); IF(2,:)=IF(2,:)+sqrt(a.sigma2_v/(4*sum(h.^2)))*randn(1,4*N);
ix=33:n+32; u=digital_ddc(IF(1,:),4000,1000,4,64,.2); u=u(ix);
d=digital_ddc(IF(2,:),4000,1000,4,64,.2); d=d(ix); s=a.s_bb(ix);
end

function [span,ratio,pred,peak_db]=classify_frame(y,f,fs)
% No use of truth or true number of lines. Singletons cannot meet both thresholds.
span=0; ratio=-Inf;
if numel(f)>1
    p=apes(y,f,fs).^2; [p0,b]=max(p); p(b)=[];
    span=max(f)-min(f); ratio=10*log10(sum(p)/max(p0,eps));
end
pred=(span>80 && ratio>-3);
% Alternative, deliberately coarse: strongest remote bin relative to global peak.
n=numel(y); w=.54-.46*cos(2*pi*(0:n-1)/(n-1));
p=abs(fft(y.*w,4096)).^2; [p0,k]=max(p);
dist=abs(mod((1:4096)-k+2048,4096)-2048)*fs/4096;
peak_db=10*log10(max(p(dist>80))/p0);
end

function a=apes(y,f,fs)
% Direct APES with one noise covariance per frequency.
m=16; X=snaps(y,m); L=size(X,2); R=X*X'/L;
R=R+1e-10*real(trace(R))/m*eye(m); a=zeros(size(f));
for k=1:numel(f)
    z=-2i*pi*f(k)/fs; v=exp(z*(0:m-1)'); g=X*exp(z*(m-1:numel(y)-1)')/L;
    h=(R-g*g')\v; a(k)=abs((h'*g)/(h'*v));
end
end

function [err,matched]=match_lines(f,ft,pm,fs)
% Labelling after inference, for scoring only.
C=f(pm); D=abs(mod(C-ft+fs/2,fs)-fs/2);
[~,k]=min(sum(D.^2,2)); err=D(k,:); matched=C(k,:);
end
